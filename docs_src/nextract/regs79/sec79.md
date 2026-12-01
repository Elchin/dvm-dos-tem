## §79 C tolerance 0.015, ALDGAP isolation runs, INITA and B6 gates (as written), R2a cause (local only, nothing adopted; X3 fl0.03 stays the record)

Approved by Elchin, widget t295s2453; calibration-expert points (a)-(e) folded in (no new runs, no new caps). Ledger (core-h = sum WALL/3600, binR78 reused, **compile 0**): **ALDGAP 0.0242 / 0.05; GATES 0.5314 / 0.50 (model runs 0.4411; analysis CPU 0.0903 counted; over the cap by 0.031 through analysis only, see Slips)**.

### 1. C closure tolerance 0.015 gC m-2 yr-1 (float32-aware)
Gate definition changed from 0.01 to **0.015** (REGPLAN_s77 R3 row; amendment appended to `REGPLAN_s77.md`; the §79 scorers use it as `CTOL`). Basis: the C budget is a difference of two float32 soil-C stocks of 1.2e5 gC (ulp 0.0078), so a per-year residual of 0.01-0.013 is output precision; X3 itself shows 0.0119 / 0.0111. The harness default (`closure.py --ctol 0.5`) is unchanged. §78 rescored (max per-year |resid|, final year excluded):

| arm (F1, §78) | eq | sp | 0.015 |
|---|---|---|---|
| A off | 0.01081 | 0.01305 | pass |
| B mode 1 | 0.01037 | 0.01310 | pass |

The §78 verdict "C closure FAIL" is withdrawn; with the N rows unchanged the F1 closure set passes (N per-year pass, see section 3 for the N quantum at INITA). The §78 note "F1 ALD eq +1.8 cm" is +1.70 cm at full precision (pass).

### 2. ALDGAP isolation (sp40, F1 restart-eq copy md5 d6f2e4fd…, binR78, one change per run; 14 runs, 83 s = 0.0231 core-h; baseline reproduces §76)
**Correction to §78: `org_tc_scheme` is implemented by the record binaries** (the string is in binP71/binM1RND/binROOTTF), so it was never a "legacy vs new" key; the keys the record binaries ignore are **six**, plus `deep_carbon` and `energy_diag` (neither of which changes the thermal state, see AL6D). The requested "all seven legacy" run (AL) removed `org_tc_scheme` too and is therefore not the record-equivalent: ALD 0.206 m, T5 3.58 C (org_tc_scheme alone off: 0.167 m, 2.03 C). The record-equivalent runs (AL6, AL6D) were added (2 x 4 s).

| run (all other keys as written) | ALD y21-40 (m) | JJA T5 (C) | DJF T5 (C) | dALD vs as-written (cm) | dJJA T5 (K) |
|---|---|---|---|---|---|
| AB as written (§76 U0: 0.609 / 4.68) | 0.609 | 4.68 | -7.12 | 0 | 0 |
| moss_water_scheme back to legacy (AW) | 0.767 | 5.36 | -5.15 | **+15.8** | **+0.68** |
| moss_tc_scheme back (AC) | 0.673 | 5.29 | -7.23 | +6.4 | +0.61 |
| snowmelt_heat_cap back (AS) | 0.607 | 4.68 | -7.16 | -0.2 | 0.00 |
| richards_ksat_harmonic back (AK) | 0.609 | 4.67 | -7.13 | +0.1 | -0.01 |
| richards_lowsat_deriv_fix back (AD) | 0.624 | 4.74 | -7.25 | +1.5 | +0.06 |
| thermal_solver back (AT2 = solver + snowmelt_heat_cap + moss_water_scheme off; solver 0 is FATAL with moss_water 1 or snowmelt_heat_cap 1) | 0.783 | 5.76 | -6.26 | +17.5 | +1.08 |
| AT2 + moss_tc (AT2C) | 0.800 | 6.14 | -6.36 | +19.2 | +1.46 |
| AT2 + ksat + lowsat (AT2K) | 0.777 | 5.74 | -6.27 | +16.8 | +1.06 |
| **AL6: the six record-ignored keys legacy** | **0.799** | **6.13** | -6.37 | +19.0 | +1.45 |
| **AL6D: six + deep_carbon legacy** | **0.794** | **6.13** | -6.39 | +18.5 | +1.45 |
| AL: all seven incl. org_tc_scheme (not record-equivalent) | 0.206 | 3.58 | -9.59 | -40.3 | -1.10 |
| org_tc_scheme alone off (AO) | 0.167 | 2.03 | -9.84 | -44.2 | -2.65 |

**Result:** the union build with the six keys legacy gives **0.794 m / 6.13 C = the record binary exactly**, so the ALD gap (0.609 vs 0.794) and the JJA T5 gap (-1.45 K) are fully explained by `moss_water_scheme 1` (+15.8 cm and +0.68 K when switched back alone: 83 % of the ALD gap, 47 % of the T5 gap), then `moss_tc_scheme 2` (+6.4 cm / +0.61 K alone; +1.7 cm / +0.38 K once solver and moss_water are legacy), then `thermal_solver 1` (+1.6 cm / +0.40 K once moss_water is legacy, AW to AT2). `snowmelt_heat_cap`, `richards_ksat_harmonic` (0.0), `richards_lowsat_deriv_fix` (+1.5 cm, 0.06 K) and `deep_carbon` (-0.5 cm) are negligible. Effects are not additive (single switch-backs sum to more than the all-legacy shift). fig151. This also shows the union lineage thermal code reproduces the record thermal state when the keys are legacy.

### 3. Gates, mode 1 off (A) vs on (B), config as written, binR78 (INITA pr100+eq1000+sp200; B6 pr100+eq700; F1 = §78 for reference). Windows: last 100 eq years (final year excluded).
**thawfrac_decomp = 1 in every arm (A and B, all three starts); `nimmob_thawshare` absent (A) / 1 (B); not changed.** B6 template also has `diag_layer_nstate 1` (output only; DIAG_LN_Y0/Y1 = 600-699). Health: all 8 exit 0, `run_status` 100; give-up/safety-net events A 5-6 vs B 0-5 (B no worse). Runtime: INITA 495 vs 500 s (B/A 1.010), B6 295 vs 298 s (1.010): pass (<= 1.05).

| item (tolerance) | F1 A / B | INITA A / B | B6 A / B | verdict |
|---|---|---|---|---|
| NETNMIN organic L1-5 Aug-Aug (gN m-2 yr-1; band 0.3-0.9, toward 0.42) | 0.117 / 0.079 (-32 %) | 0.224 / 0.136 (-39 %) | 0.081 / 0.058 (-28 %) | **FAIL all**: A outside the band, B moves away from 0.42 |
| NPP (+-5 % flag, +-10 % fail) | 123.6 / 122.9 (-0.5 %) | 135.3 / 134.2 (-0.9 %) | 124.6 / 122.4 (-1.8 %) | pass |
| GPP | -0.2 % | -2.2 % | -1.5 % | pass |
| VEGC (+-5/10 %) | 407.1 / 407.8 (+0.2 %) | 430.3 / 434.7 (+1.0 %) | 404.8 / 401.8 (-0.7 %) | pass |
| soil C (+-2/5 %) | -0.02 % | -0.30 % | -0.12 % | pass |
| ORGN | 2313 / 2323 (+0.4 %) | 7689 / 7695 (+0.1 %) | 2219 / 2220 (+0.05 %) | pass |
| ORGN slope last 200 yr (gN yr-1, B no worse than A) | 0.1175 / 0.1310 (+11 %) | 0.0967 / 0.1021 (+6 %) | 0.0230 / 0.0238 (+4 %) | marginal miss in all three |
| AVLN total (g N m-2) | 0.377 / 0.326 (-14 %) | 0.794 / 0.398 (-50 %) | 0.220 / 0.172 (-22 %) | info |
| organic share (0.82 +- 0.07) | 0.885 / 0.896 | 0.850 / 0.891 | 0.945 / 0.957 | F1 B and INITA B 0.001-0.006 over 0.89; B6 both 0.945/0.957 far over (flag; start-specific) |
| N per-year max (<= 1e-3) eq | 3.3e-4 / 2.8e-4 | **1.20e-3 / 1.05e-3** | 3.2e-4 / 3.4e-4 | INITA marginal FAIL (both arms): ORGN 7,690 g, float32 ulp 4.9e-4, a year-to-year difference of two stocks reaches about 1e-3; the F1 and B6 arms pass |
| N cumulative eq (g N per 1000 yr; <= 2e-2) | -4.9e-3 / +3.6e-3 | +4.8e-3 / +5e-5 | +3.9e-3 / -1.8e-3 | pass |
| C per-year max eq (<= 0.015) | 0.0108 / 0.0104 | 0.0117 / 0.0135 | 0.0128 / 0.0097 | pass (sp: INITA 0.0132 / 0.0133, pass) |
| water max %P (<= 0.1) | 2.4e-4 / 2.9e-4 | 2.8e-4 / 2.6e-4 | 2.5e-4 / 2.3e-4 | pass |
| energy max abs res (<= 1e-2), unattr, fallbacks | 1.3e-3, 0, 0 | 1.3e-3, 0, 0 | 1.1e-3, 0, 0 | pass |
| layer gate: layer-count switches (19 <-> 21) in last 100 eq yr, 0 required | 0 / 0 | **8 / 2** (132 / 76 over 1000 yr) | **5 / 0** (76 / 44 over 700 yr) | F1 pass; INITA both arms FAIL; B6 A FAIL, B pass. Mode 1 has fewer switches, not more |
| ALD, eq B-A (pass <= 2 cm, REVIEW 2-5, fail > 5) | +1.7 cm | **-2.35 cm REVIEW** | -0.66 cm | see REVIEW |
| T5 JJA / DJF / ann / 50 cm / 100 cm, eq B-A (pass <= 0.1 K) | +0.02 / +0.05 / +0.02 / +0.02 / +0.02 | -0.05 / -0.06 / -0.04 / -0.03 / -0.03 | -0.02 / -0.02 / -0.01 / -0.01 / -0.01 | pass |
| sp y21-40: dALD; T5 JJA, DJF | +1.3 cm; +0.01, +0.01 | +0.9 cm; +0.02, -0.10 | (no sp) | pass |
| sp last 20 yr: dALD; T5 JJA, DJF | -0.3 cm; -0.02, **-0.138 REVIEW** | -0.06 cm; -0.01, +0.05 | | F1 DJF REVIEW (not a failure, per the expert) |
| runtime B/A | 1.008 | 1.010 | 1.010 | pass |

NETNMIN reference values from the record lineage under legacy thermal (eq y900-999, column total; mode 0): F1 0.200 (mode 1: 0.256), **INITA_P1 0.427 (the "0.42" target is a legacy-thermal number)**, GRID_B6 0.135. So the as-written A baselines (0.08-0.23) are already below the 0.3-0.9 band: the band and the target need re-deriving on the as-written thermal state before a net-min gate means anything. fig152.

**(d) Does the thaw-front stranded AVLN pool form under the as-written physics? Essentially no (fig153).** Largest AVLN layer below 0.5 m (layer 8-10, top 0.66 m), g N m-2, eq y50...y999: F1 A 0.02-0.03, B 0.003-0.006; INITA A 0.13 -> 0.27 (slow growth, 32 % of total AVLN 0.84 at y999 against 3.45 of 4.32 g (80 %) in the legacy record POOLTRACE), INITA B 0.013-0.024; B6 A 0.02-0.04, B 0.003-0.005 (legacy record 0.85 g by y400). Total AVLN in A 0.22-0.79 g against 4.08 g for INITA_P1 (record). The one remaining hint is INITA A, a slow drift in the deep layer; mode 1 removes it. The stranded-pool mechanism of §71-§72 is a legacy-thermal feature (thaw front at 0.7-0.9 m and layers 14 <-> 15); the as-written column keeps the thaw front shallower (ALD 0.66-0.68 m).

**(e) Can the existing outputs give a bag-equivalent pre-uptake net min for L1-5, Aug-Aug? No for F1/INITA/the §78 runs; partly for B6 only.** Available in every arm: layered monthly `NETNMIN` (net of immobilisation, before plant uptake; used above) and layered yearly `AVLN`, `ORGN`, SOM pools; column-total monthly `RHSOM` and `NIMMOB` (NIMMOB is a dimensionless integrator fraction, not a flux), per-PFT `NUPTAKEORG/ST/LAB` (no layer). Missing per layer: gross mineralisation, immobilisation flux, NORG uptake. In B6 (BA, BB; `diag_layer_nstate.csv`, 7.2 MB each, eq y600-699 only) the per-layer columns `rh_raw/soma/sompr/somcr`, `rawc/soma/sompr/somcr`, `orgn`, `avln`, `netnmin`, `nimmob`, `term1_orgn_over_c`, `term2_micb_nimmob_decay`, `decay`, `micbnup`, `nmincnsoil`, `nextract`, `nextract_org`, `thawshare` exist: gross min and immobilisation terms could be rebuilt offline for B6 only (as §71 DP1_R). No diagnostic was built.

**Stage-1 verdict, as-written primary (all three starts):** closure (C at 0.015, water, energy), runtime, NPP, VEGC, soil C and T5/ALD pass; **fail: NETNMIN gate (all starts), layer gate (INITA both arms, B6 A), N per-year at the INITA float32 quantum;** flags: ORGN slope, organic share, ALD REVIEW (INITA -2.3 cm), F1 DJF REVIEW. Mode 1 under the as-written thermal state lowers net min by 28-39 % in every start while leaving thermal state, NPP (within 2 %) and closure intact, and removes most of the AVLN (stranded) pool. Not adopted.

### 4. R2a cause (0 core-h, existing output and source only): why the union build is not bit-identical to binP71 on TVC
* **Spin-up stage is bit-identical** for every variable except the new Hg tracer outputs (12 HG* files and `MEHGPROD/MEHGSOIL`: NaN in binR78 against 0 in binP71, outputs that binP71 does not have). All physics, C and N variables, and the spin-up restart, are identical.
* **Main stage differs from its first year**, on 62 variables. First differing record is year 0: `NINPUT` **0.0000 (binP71) vs 0.01079 g N m-2 (binR78)**, then `AVLN` (1.3e-3 relative), `ORGN`, `SOM*`, `VEGC`, `VEGN*`, `ALD` (3e-5), then GPP/NPP/NETNMIN from month 6 (0.2-1 %). Years 1-5 of NINPUT agree to 0.2 %.
* **Cause: BNF memory is carried across the restart in wt HEAD and not in p71.** `bnf_scheme 2` uses the previous year's NPP/ET (`bnfmem.prev_npp/prev_et/prev_pft_npp/have_prev`). wt writes and reads them (`Soil_Bgc::bnf_memory_to_restart/from_restart`, restart variables `bnf_prev_npp`, `bnf_prev_et`, `bnf_prev_pft_npp`, `bnf_have_prev`, "restart-state-carry" in `Bnf.h`); p71 has no such state (its restart-sc.nc has no bnf variable), so the first restarted year has no BNF (`have_prev` false -> 0). The change is not gated by a config key (the restart carries it whenever `bnf_scheme > 0`), which is why every restarted stage differs and the single-stage spin-up does not. The 0.0108 g N year-0 input then propagates (vegetation N, LAI, a thermal change of 3e-5 in ALD).
* **(a) Keys the old binary ignored that now take a non-legacy default: none live.** Static scan of `.get(key, default)` in the two trees: 76 keys read by p71, 134 by wt, 58 new in wt, 0 shared keys with a different default. Every new key defaults to 0/false/empty; the only non-zero defaults are `thermal_sfcc 1`, `thermal_substeps`, `richards_mass_tol_mm 1.0` and `snow_class_wind -1`, each inert unless its parent switch (`thermal_solver 1`, `richards_mass_guard`, snow class) is on, and none is in the TVC config. Other, unconditional source differences between p71 and wt exist (about 35 source files differ) but the data above place the first divergence on the BNF input.
* Not proven by a run. Confirmation would need one binR78 main-stage rerun on a copy of the spin-up restart with the four `bnf_*` variables removed (or `bnf_scheme 0`), about 35 s = 0.01 core-h, expected to restore bit identity with binP71 (non-Hg). Not run (R2a was 0 core-h).
* Consequence for the record: the legacy-key union build is not a bit-identical copy of the record lineage after a restart; with the six thermal keys legacy it does reproduce the record thermal state (ALD 0.794, T5 6.13, section 2).

### 5. Proposal only (unchanged from §78) and open decisions
Warn on unknown/unimplemented `model_settings` keys (fatal with `strict_config`). Decisions for Elchin: (1) a net-min band/target on the as-written thermal state (current 0.3-0.9 / 0.42 are legacy-thermal); (2) whether the layer-gate (0 count switches in the last 100 eq yr) is meaningful for the 19 <-> 21 switches of the as-written column or must be re-defined; (3) the N per-year tolerance for ORGN > 4,096 g (float32 ulp 4.9e-4); (4) whether to run the one BNF-restart confirmation run (0.01 core-h).

### 6. Slips
(1) An analysis script (`an79g.py`) re-read a NetCDF file inside a loop, ran about 245 s before I killed it (replaced by `an79g2.py`); its CPU is counted (conservatively as wall), which together with the other scorers (325 s total) pushed GATES to 0.5314 against the 0.50 cap: **the cap was exceeded by 0.031 core-h by analysis CPU, not by model runs (0.4411)**. (2) The requested "all seven" run removed `org_tc_scheme`, which the record binaries do implement; §78's "seven keys" is corrected to six (section 2). (3) `thermal_solver` cannot be switched alone (FATAL: moss_water_scheme 1 and snowmelt_heat_cap 1 need solver 1), so AT failed in 0 s and AT2 carries the two dependent keys. (4) INITA and B6 were launched in two scripts because the guard in the first (left >= 0.24) skipped B6; B6 was relaunched with a tighter guard and per-run timeout (runR79c.sh). (5) B6 diag output restricted to y600-699 via env (output only). (6) No rm; all files new.

### Ledger (core-h)
ALDGAP: 14 sp40 runs 83 s + analysis 4 s = 0.0242 / 0.05. GATES: INITA 495 + 500 s, B6 295 + 298 s = 0.4411; analysis 325 s = 0.0903; total 0.5314 / 0.50. Compile 0 (binR78 reused). Left in ALDGAP 0.0258; GATES 0 (over).

### Files (§79)
`docs_src/nextract/regs79/`: `sec79.md`, `src/` (`ledgerR79.py`, `prepR79.py`, `runR79a/a2/a3/b/c.sh`, `an79a.py`, `an79a2.py`, `an79g.py` (slow, superseded), `an79g2.py`, `r2a79.py`, `r2b79.py`, `tab79.py`, `figR79.py`), `data/` (`an79a2.json`, `g_F1/INITA/B6.json` and `.out`, `r2b.json`, `r2a_keys.json`); figures `hg_t2_fig151_r79_aldgap_keys.png`, `fig152_r79_gates_netmin_npp`, `fig153_r79_stranded_pool`. VM: `~/tem-dev/hg_t2/sites2/N2_T_R79_*`, `out/N2_T_R79_*.time`, `dataN79/`.
