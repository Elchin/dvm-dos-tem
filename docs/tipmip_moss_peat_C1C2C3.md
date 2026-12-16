# TIPMIP moss offset, first code patch: C1 + C2 + C3 (peat switches, default off)

Branch tipmip-moss-peat, based on 304b47b5 (tipmip-cmt50-thin-org-nanfix: front_order_guard, default off). TEM-dev, 2026-12-16.
Implements the first patch of Calibration-expert's moss offset code-change plan (CODE_CHANGE_PLAN.md, box
/workspace/tipmip_diag/moss_offset_plan/code_change/), approved by Elchin on 2026-12-16 (C1+C2+C3, parameters in
model_settings, code arms on T, peat soil C:N cap 60, C5 deferred). Local commit only, not pushed. No parameter or config
file was edited; no restart field was added.

## Why
W2 showed that the organic layer is short of carbon, not of thickness: the A cells hold 1.5-2 kgC/m2 of organic C against
the 10-15 needed for 30 cm. Moss litter goes into the first fibric layer with the vascular litter and decays at the vascular
rate; any decomposition cut also cuts net N mineralization (getNetmin is proportional to RH) and so GPP.

## The switches (all model_settings, global; FATAL if invalid)

| key | default | range | meaning |
|---|---|---|---|
| peat_moss_decomp | 0 | 0/1 | C1 on |
| peat_moss_kfac | 0.25 | (0, 1] | moss litter k relative to vascular |
| peat_moss_pools | 1 | 1/2 | C1 acts on rawc (1) or rawc + soma (2) |
| peat_nmin_decouple | 0 | 0/1 | C2 on |
| peat_nmin_fdec | 1.0 | [0, 1] | exponent on the peat modifier in rh_N |
| peat_nmin_cnmax | 60 | [10, 200] | layer C:N where extra mineralization stops |
| peat_anoxia | 0 | 0-3 | C3: 1 water table, 2 depth attenuation, 3 both |
| peat_anox_f | 0.3 | (0, 1] | C3 mode 1 factor below the water table |
| peat_anox_layers | 1 | 1/2 | C3 mode 1 in organic layers (1) or every non-moss layer (2) |
| peat_kz | 0.2 m | (0, 1e9] | C3 mode 2 e-folding depth below the organic top |

Code: include/Soil_Bgc.h (block "tipmip-moss-peat", members and pure helpers), src/Soil_Bgc.cpp, src/ModelData.cpp
(parsing), include/ModelData.h, src/Cohort.cpp (copy to Soil_Bgc). No other file.

- **C1** (Soil_Bgc::prepareIntegration, after the litter loop): f_moss = moss death C / litter C of the first fibric layer this
  month (0 if no litter, clamped to [0,1]). In Soil_Bgc::deltac every fibric layer (type 1) uses
  kdrawc (and kdsoma with pools 2) x m_moss, m_moss = 1 - f_moss (1 - kfac). Applied to the local k in deltac, not to
  bgcpar.kdrawc, because bgcpar.kdrawc of the first non-moss layer is also the woody-debris decay constant.
- **C3** (deltac, same multiplier path): mode 1: every pool of the organic layers x (1 - th w_below (1 - anox_f)); w_below =
  fraction of the layer below the monthly mean water table ed->m_sois.watertab; th = 1 for ts >= 0 and 0 for ts < 0 (frozen
  layers keep the rhmoistfrozen rate; with thawfrac_decomp 1, th = thawed fraction). Mode 2: every pool of the humic layers
  (type 2) x exp(-z_org/kz), z_org = layer midpoint below the top of the first organic layer. Mode 3 = both.
  bd rhmoist (output, and the woody-debris moisture factor) is not changed.
- **C2** (deltac stores rh_N, Soil_Bgc::deltan uses it): rh_N = sum over pools of rh_pool / m_pool^fdec, summed in the same
  order as rhsum (so m = 1 gives rh_N == rhsum exactly). The legacy netnmin is computed as before; if
  getNetmin(rh_N) - legacy > 0, that excess is added, times a taper that goes from 1 at C:N 0.9 cnmax to 0 at cnmax. Immobilization
  is never increased. With C1 and C3 off, C2 does nothing.
- Woody debris keeps the legacy kdrawc/rhmoist (so the standing-dead leak fix is unaffected); CH4 kd unchanged (wetland off in
  TIPMIP); the RTS-floor minimum respiration (thermokarst only) does not see the modifiers.

## Tests
Unit (tests/unit/test_moss_peat.cpp, 9 cases; full suite 622/622 cases pass, 8 failing assertions = the known xfail set, same
as 613/613 + 8 at 304b47b5):
- settings defaults off, values read, every invalid value FATAL;
- helpers (moss factor, water-table factor incl. frozen/neutral, depth factor, C:N taper);
- switches off, C2 alone, and every switch on with neutral values (kfac 1, anox_f 1, f_moss 0) are exactly equal (==) to
  legacy for every soil derivative; kz = 1e6 equal to 1e-6 (exp(-z/kz) is not exactly 1);
- C1: fibric rawc (and soma with pools 2) RH x m_moss, humic/mineral/woody debris unchanged; prepareIntegration f_moss;
- C3 mode 1 (both layer sets, frozen layer unchanged), mode 2, mode 3;
- C2: with C1 on, fibric netnmin equals the unlimited value; taper at C:N 57/60/75; immobilization unchanged;
- N guard: kfac 0.05 + pools 2 + C3 mode 3 (anox_f 0.1, kz 0.05) + C2, N-poor litter (C:N 100), 3000 steps: orgn > 0
  always, the extra mineralization is never negative and is exactly 0 whenever layer C:N >= cnmax (5647 layer-steps in the
  taper); the layer C:N still reached 60.6 through the legacy fluxes (N-poor litter), not through C2.

Model runs (calib-elchin-2, ~/tem-dev/moss_code_smoke/, W2 inputs read-only; arm T = moss_w1 params P1_T,
nonvasc_leafc_cap 1; -p 100 -e 2000 -s 200 -t 0, then tr from restart-sp with the W2 esm-up2p0 forcing, as W2; n = 1 each):
- **Bit-identity, switches off:** C05 (MIROC b121, (0,31)) spin and tr are byte-identical to W2 C05-T-rep (W2_068 / W2_068_tr,
  b762bda2 binary): 45 files / 249 variables and 60 files / 185 variables, 0 differ. C06 (UKESM b32, (0,95)) spin and tr are
  byte-identical to W1_024 / W2_015_tr (same counts, 0 differ).
- **Neutral values** (decomp 1 kfac 1, decouple 1, anoxia 1 anox_f 1 all layers) at C05: byte-identical to switches off (spin and tr).
- **Determinism:** C05 P3 repeated: byte-identical (spin and tr).
- **Restart round trip:** eq, then sp from restart-eq, then tr, against the continuous eq+sp run: byte-identical (restart-sp and
  all sp/tr outputs), both switches off and P3.
- **Closure** (moss_w2 tools/closure_w2.py, tr): C05 exit 0 for every arm (C max annual residual <= 0.004 gC/m2/yr, N mean
  ~1e-5 gN). C06 exit 1 for switches off and P3 alike (C mean residual 11.2 vs 7.7 gC/m2/yr, fire years): the standing-dead
  leak, which the separate leak fix addresses.
- **Compute:** C05 spin, 2 repeats each, 4 at once on an idle VM: switches off 138/138 s, P3 139/139 s (+0.7 %).
- **Integrator:** soil safety-net events C05 eq 4699 -> 4332, sp 318 -> 436, tr 43 -> 56; C06 eq 7090 -> 7048, sp 389 -> 485,
  tr 32 -> 16 (veg give-ups 3 -> 2).

## Smoke result (sanity check only, not W3)
P1 = T + C1 (kfac 0.25), P2 = P1 + C2, P3 = P2 + C3 mode 3 (anox_f 0.3, kz 0.2). Mean of the last 10 years.

| run | end-sp organic cm (fib/hum) | end-sp org C kg/m2 | end-tr organic cm | end-tr org C | vasc GPP sp mean | vasc GPP tr mean | closure tr |
|---|---|---|---|---|---|---|---|
| C05 T (off) | 8.37 (3.10/5.27) | 1.50 | 8.36 | 1.48 | 20.7 | 43.9 | 0 |
| C05 P1 | 8.72 (3.32/5.40) | 1.58 | 8.65 | 1.55 | 22.3 | 51.4 | 0 |
| C05 P2 | 8.72 (3.26/5.46) | 1.58 | 8.64 | 1.55 | 18.7 | 43.1 | 0 |
| C05 P3 | 9.50 (3.33/6.17) | 1.82 | 9.55 | 1.82 | 21.6 | 55.9 | 0 |
| C06 T (off) | 9.72 (3.16/6.56) | 1.91 | 8.47 | 1.99 | 22.1 | 99.0 | 1 (leak) |
| C06 P3 | 9.98 (3.26/6.73) | 1.99 | 8.54 | 2.03 | 14.5 | 70.7 | 1 (leak) |

(vascular GPP gC/m2/yr, PFTs 0-2; the moss PFT 3 is excluded; sp mean over 200 years, tr over 99/94 years.)

![organic thickness and C](figures/tipmip_moss_peat/organic_thickness_C_sp_tr.png)
![vascular GPP](figures/tipmip_moss_peat/vascular_gpp_sp_tr.png)
![end of sp](figures/tipmip_moss_peat/end_of_sp_bars.png)

Reading:
- The switches work in the intended direction but the effect is small: P3 adds +1.1 cm and +22 % organic C at C05 and +0.3 cm
  / +4 % at C06, far from the plan's estimate (C1 +2-4 cm, C3 +2-6 cm). 30 cm is not in reach with these defaults.
- C2 does not keep vascular GPP: P2 is below P1 at C05 (sp 18.7 vs 22.3), and P3 is -34 % at C06. getNetmin scales with
  (N/C)^2 x RH, and in a closed soil N cycle the long-run mineralization is bounded by the litter N input: C2 gives a
  one-off N release while the layer C:N rises, after which the legacy mineralization of the now N-poorer layer is lower.
  (In TIPMIP baseline mode the column C:N forcing to nmincnsoil is booked as a budget estimate only and is not applied to the
  pools, so it is not an N source.) W3's P1/P2 pair will measure it at more cells.
- Fibric C:N is above 60 already with the switches off (75 at the end of sp at C05), so the plan's T7 wording "layer C:N <=
  cnmax always" cannot hold. What holds is that C2 adds no mineralization at or above cnmax (unit test). The extreme-kfac
  run (kfac 0.05) kept orgn > 0 (min 5.9 gN/m2 in organic layers) with fibric C:N up to 88.

## Where the plan did not match the code
- Line numbers (plan d776b0e0 -> here): prepareIntegration 276-300 -> 1664 (litter loop ~1705-1738, f_moss 1740); deltac
  784-850 -> 2280; deltan 876-910 -> 2415; getRhmoist 1366 -> 2926; getNetmin 1403 -> 2969; updateKdyrly4all 1424 -> 2990.
- C1 was planned in updateKdyrly4all (bgcpar.kdrawc); it is applied in deltac instead, because bgcpar.kdrawc of the first
  non-moss layer is the woody-debris decay constant (the plan asks to keep woody debris unchanged).
- C3 mode 1 was written as a change of rhmoist; rhmoist is also the woody-debris moisture factor and an output, so it is a
  separate k multiplier. The monthly water table averages in 0 for days when the column is frozen (getWaterTable returns 0),
  which makes it too shallow in shoulder months; frozen layers are excluded, but partly thawed months are still biased.
- C2's single per-layer m does not fit when C1 acts only on rawc; it is done per pool. Only a positive excess is added, and
  the cap is a linear taper over the last 10 % below cnmax rather than a hard stop.
- C3 neutral kz = 1e6 is equal to 1e-6, not byte-identical.
- T6/T7 as noted above; the T base exists only at CMT01/69 cells, so C13/C15 (A) and the sites (K) keep the plan's bases.

## W3 draft
calib-elchin ~/tem-dev/moss_code/w3_draft/ (draft for review, nothing launched): w3_member_specs.csv (72 members, leak fix as
the placeholder key LEAK_FIX_SWITCH, esm-up2p0 = the W2 phase-B forcing, full eq+sp+tr, no restart reuse), the generator
build_w3_draft.py, w3_peat_settings_by_arm.json, w3_draft_notes.txt (K parameter mapping at C09/C13/C15 to confirm).
