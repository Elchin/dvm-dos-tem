# TIPMIP W3: peat fixes C1-C3, cap 2, and the W3 pre-launch checks

TEM-dev, 2026-12-16 (ET). Branch `tipmip-w3` (local only; nothing was pushed). Follows docs/tipmip_moss_peat_C1C2C3.md (020ec070),
Calibration-expert's W3 review, and Elchin's decisions of 2026-12-16.

## Branch content
| commit | content |
|---|---|
| 304b47b5 | front_order_guard (base) |
| d8414511 | cherry-pick of 8d0ee942: standing_dead_leak_fix (default off) |
| fea65c1a | cherry-pick of 020ec070: peat C1 / C2 / C3 switches (default off) |
| c8798900 | W3 fixes to C1 / C2 / C3 (this note) |
| f4daf77f | cherry-pick of 39c99da0: nonvasc_leafc_cap = 2 (fixed all-leaf PFT ceiling) |
| 9e9d36b6 | cap hook comment only |
| (this commit) | docs and figures |

The new settings are default-off. With them off, or unset, the model is bit-identical to before. The unit tests and the C05-A0 W3 member check below confirm this.

## The fixes (c8798900)
**C1: moss share of the raw-litter stock** (src/Soil_Bgc.cpp:3429 `peatMossFactor`)
- 020ec070 weighted the fibric rawc rate by the moss share of the litter flux, f. In steady state, the slow moss litter makes up a much larger share of the stock than of the flux.
- W3 uses the stock share s = (f/kfac) / (f/kfac + 1 - f), and then m = 1 - s(1 - kfac) = 1 / (f/kfac + 1 - f). This is exactly the steady state of a separate moss pool.
- No new pool is needed, so there is no restart field and no restart change (Elchin: use the stock share if a pool would need a restart field).
- kfac = 1 or f = 0 gives m = 1 exactly.

**C2: cap relative to the base C:N** (src/Soil_Bgc.cpp:2448-2462 in deltan; helpers 3451 `peatCnCeiling`, 3455 `peatCnTaper`, 3463 `peatCnBase`)
- ceiling = max(peat_nmin_cnmax (still 60), base C:N).
- The extra mineralization fades linearly from min(base, 0.9 ceiling) to the ceiling, and is zero at or above the ceiling.
- It is also capped at room = orgn - C/ceiling, so it can never take a layer below the ceiling C:N (it never drains soil N).
- base = `peat_nmin_cnbase_fib` (fibric layers) or `peat_nmin_cnbase_hum` (humic layers). 0 = unset, which falls back to the old 0.9-1.0 cnmax taper.
- The base is set per horizon, not per layer. There is no stateless per-layer base in the model: at steady state the legacy layer C:N does not depend on m, so any in-model estimate would be circular.
- The W3 specs take the base from the horizon C:N of the case's base member restart-sp.nc (moss_w3/tools/cnbase.py).

**C3: floor on the depth factor** (src/Soil_Bgc.cpp:3447 `peatDepthFactor`, used at 3495)
- factor = max(peat_kz_floor, exp(-z/kz)), with `peat_kz_floor` default 0.1, range [0, 1].

**Settings**
- Parsed in src/ModelData.cpp:307-310 (FATAL when out of range); defaults at :973.
- Declared in include/ModelData.h:279-282 and include/Soil_Bgc.h:333-335; helper prototypes at include/Soil_Bgc.h:346-349.
- Copied into Soil_Bgc at src/Cohort.cpp:474-475.

**Cap 2** (f4daf77f = 39c99da0, see docs/tipmip_nonvasc_cap2.md). The cap check in src/ModelData.cpp:263-270 accepts 0, 1 or 2.

![fix curves](figures/tipmip_w3_peat_fixes/w3_fix_curves.png)

## Tests
- tests/unit/test_moss_peat.cpp covers:
  - new keys: parse, default and FATAL;
  - stock-share factor values;
  - the depth floor, in the helper and in a mode-2 column at kz 0.04;
  - relative taper values (base 75 / 30 / 58).
- New case "C2 relative cap":
  - fibric C:N 65 with base 75 is active (020ec070 was off there);
  - humic gets 2/3 of the excess;
  - nothing at C:N 80;
  - a 3000-step run never exceeds room.
- Full suite on 9e9d36b6's code: 635/635 cases pass. The 8 failed assertions are the known set, the same before and after these commits.

## Pre-launch checks (calib-elchin-2, ~/tem-dev/w3_prelaunch; binary 9e9d36b6, md5 21a38cda22c6d205d24c2d9853edcf96)
**C05-A0 with everything off is identical to W2.**
- Test: the exact W3 C05-A0 member config, built by w3.py, against W1_013 + W2_007_tr. 45 files / 249 variables (sp) and 60 / 185 (tr).
- Only ORGN and AVLN differ, because the W3 spec writes them per layer. Their layer sums equal the W2 totals (max abs diff 0 and 2.8e-17).
- The restart files differ only in header bytes; every variable is equal.
- The same result holds on c8798900.

**Keys are read.**
- config_record.js echoes nonvasc_leafc_cap 2, standing_dead_leak_fix 1 and front_order_guard 1.
- FATAL (rc 1) for standing_dead_leak_fix 2, front_order_guard 2, peat_kz_floor 2 and peat_nmin_cnbase_fib -1.

**C06 closes with the leak fix on** (leak fix + front guard + cap 2; closure_w2.py, tr, non-fire years):
- closure_pass true;
- C max annual residual 0.0023, mean -0.0001 gC/m2/yr;
- N mean residual -0.21.

Before the leak fix, the C06 C mean residual was 11.2.

**C05 smoke** (cnbase from C05_T_C2: fibric 75.07, humic 63.13; kfac 0.1, pools 2, anoxia 3, floor 0.1)
- All values are means of the last 10 years. GPP is in gC/m2/yr; "vasc" = vascular GPP.
- "trend" is the organic C trend over the last 100 sp years.
- The C:N columns are horizon C:N, last 10 sp years.

| run | sp org cm (fib/hum) | sp org C kg/m2 | sp vasc / total GPP | trend %/century | tr org cm | tr org C | tr vasc / total GPP | fib C:N | hum C:N |
|---|---|---|---|---|---|---|---|---|---|
| T | 8.36 (3.09/5.27) | 1.494 | 18.8 / 48.3 | -2.3 | 8.36 | 1.480 | 64.4 / 102.0 | 71.2 | 62.9 |
| P3k08 | 11.82 (4.33/7.49) | 2.452 | 27.0 / 58.8 | -0.8 | 11.80 | 2.452 | 207.2 / 244.8 | 143.9 | 65.5 |
| P3k04 | 12.32 (4.24/8.08) | 2.661 | 34.0 / 65.8 | -0.8 | 12.11 | 2.616 | 187.5 / 225.1 | 134.9 | 69.6 |
| T + layer_n_remap_fix | 9.14 (3.23/5.91) | 1.719 | 28.0 / 59.2 | -1.2 | 9.24 | 1.719 | 117.8 / 155.4 | 65.5 | 60.6 |
| P3k04 + layer_n_remap_fix | 12.35 (4.23/8.12) | 2.676 | 35.9 / 67.8 | +0.4 | 12.12 | 2.620 | 233.2 / 270.8 | 73.6 | 75.2 |

- No runaway: the trends are within ±2.5 %/century, and P3k04 org C goes from 2.54 at eq end to 2.66 at sp end.
- P3k04 step 1 takes 15 % longer than T (160 s vs 139 s).
- Closure passes in all runs.
- The floor barely matters at C05: the humic sublayers are thin, so exp(-z/kz) stays at or above 0.22. With no floor (cap 1 run), P3k04 gives 12.49 cm.
- Cap 2 vs cap 1 at C05 is small. For T, sp org is 8.36 vs 8.37 cm and tr total GPP is 102.0 vs 104.5.

![C05 smoke](figures/tipmip_w3_peat_fixes/w3_C05_smoke_timeseries.png)

**Finding: layer-combine N bug.**
- layer_n_remap_fix is an existing switch, off in W2 and W3. With it off, when humic sublayers combine, orgn stays at the old layer index.
- The merged layer is left almost without N: horizon C:N 10^3-10^4 until the next split.
- Thicker peat arms split and combine more often. This inflates the fibric C:N in P3k04/P3k08 (135-144, which fails the moss-aware gate of base + 15 = 90).
- With layer_n_remap_fix 1:
  - the P3k04 fibric C:N is 73.6, which passes;
  - the humic C:N is 75.2 vs the limit max(60, base) + 1 = 61.5, which still fails CN1h;
  - the base T itself shifts: sp org is 9.14 vs 8.36 cm.
- Using it in W3 is a decision for Elchin. w3.py launch accepts --extra '{"layer_n_remap_fix": 1}', applied to all members except A0.

![humic C:N spikes](figures/tipmip_w3_peat_fixes/w3_humic_cn_layer_remap.png)

## Does part of the C2 release leach? (P1 vs P2 at C05)
- No. NLOST = 0 and NINPUT = 0 in every eq, sp and tr year for OFF, P1, P2 and P3: the TIPMIP setup has no N loss pathway.
- Ecosystem N is constant from eq end to tr end in every run (P1 1681.1, P2 1664.8 gN/m2).
- The P1/P2 difference forms in eq as a shift between pools, not a loss:
  - at eq end, P2 plant structural N is 2.99 vs 4.43 gN/m2 and AVLN is 0.005 vs 0.013;
  - about 16 gN/m2 more sits outside the active soil column (deep carbon pool) in P2.
- Side finding: AVLN builds up to 220-234 gN/m2 by the end of tr in all arms, including OFF.

## W3 specs (calib-elchin-2 ~/tem-dev/moss_w3; copy at calib-elchin ~/tem-dev/w3_build/w3_specs)
- 72 members (revised arm set): 41 in phase 1 and 31 in phase 2. Phase-2 members are the C2 members; they start after their base member and take its horizon C:N.
- Every member except C05-A0 sets standing_dead_leak_fix 1 and front_order_guard 1. C05-A0 keeps everything off so it stays identical to W2.
- Every arm that was "cap on" uses nonvasc_leafc_cap 2 (49 members). Cap-off arms and A0 use 0.
- C09-Kcap = reburn params + cap. The P1_K diff vs reburn shows a single line: cmt_calparbgc.txt line 47, CMT01 moss cfall(0).
- Every C3 depth arm sets peat_kz_floor 0.1. The kz 0.04 arms are kept.
- Output spec: the W2 spec plus per-layer ORGN and AVLN (SOC per layer and LAYERTYPE were already in it).
- The gate is in w3_criteria.csv: CN1f, fibric <= base + 15 (Elchin).
- Launch only after approval:
  `cd ~/tem-dev/moss_w3 && nohup setsid python3 tools/w3.py launch --binary ~/tem-dev/moss_w3/bins/dvmdostem_9e9d36b6 --approved > logs/w3_launch.out 2>&1 &`
