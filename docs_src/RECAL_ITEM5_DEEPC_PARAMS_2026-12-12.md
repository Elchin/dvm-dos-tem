# Per-CMT deep_carbon_v2 parameters and configurable receiver thickness / seed depth (recal item 5), 2026-12-12

Branch feat/recal-fixes (local only, not pushed). Requested by Elchin Jafarov via the scorer/parent thread (steering A, item 5). Base: f4f66d4b / 416b8d27. Code that was already in the tree and unused: `cmt_calparbgc.txt` s2df_*/d2mf_* are read (src/CohortLookup.cpp:236-263) and copied (src/Soil_Bgc.cpp calpar.s2df_*/d2mf_*) but the burial scheme used the hard-coded {0.5,1,1,1} (include/Soil_Bgc.h deepc_s2df/deepc_d2mf), receiver thickness 5.2 m (deepc_xtopmlthick) and mineral seed depth 5.0 m (deepc_minec_maxdepth).

## 1. What was added (all default off, bit-identical when off)

| key (model_settings) | default | meaning |
|---|---|---|
| deep_carbon_v2_params | 0 | 1 = use the cohort's s2df_rawc, s2df_soma, s2df_sompr, s2df_somcr and d2mf_* from cmt_calparbgc.txt in Soil_Bgc::deepCarbonTransfer; 0 = the hard-coded {0.5, 1, 1, 1} for both |
| deep_carbon_xtopmlthick | 5.2 | m, receiving mineral thickness of the humic->mineral transfer, (0, 60] |
| deep_carbon_minec_maxdepth | 5.0 | m, depth to which initMslayerCarbon seeds mineral SOM, (0, 60] |

- All three need deep_carbon 1; setting a non-default value (or deep_carbon_v2_params 1) with deep_carbon 0 is FATAL (otherwise a silent no-op). deep_carbon_v2_params must be integer 0/1; the thicknesses must be numbers in (0, 60].
- CMTs without those rows in cmt_calparbgc.txt: CohortLookup keeps its defaults (s2df_rawc = d2mf_rawc = 0.5, the others 1.0; src/CohortLookup.cpp:224-230, files with fewer than 35/41 lines return early), so those CMTs get exactly the hard-coded values even with the switch on. CMTs in the file with only the rawc rows (calpar_nlines 35: CMT00-05, 07, 12, 20, 44, 50-52, 56, 57, 60, 65-67, 69, 70, 74 and CMT71's four) have **s2df_rawc = d2mf_rawc = 1.0, not the hard-coded 0.5**, so switching on changes them too; CMT06, 55 (and 32, 61) have all eight values.
- Soil_Bgc::setDeepCarbonFractions(s2df[4], d2mf[4]) (src/Soil_Bgc.cpp, before deepCarbonTransfer) validates (finite, in [0,1]) and sets the arrays; src/Cohort.cpp (after soilbgc.initializeParameter()) calls it when deep_carbon 1 and deep_carbon_v2_params 1 and copies the two thicknesses always (defaults = the old constants). A bad value in the CMT file is FATAL with the CMT code in the message. The fractions used are logged at info level.
- Order of the fraction arrays: rawc, soma, sompr, somcr (as deepc_s2df/deepc_d2mf).

## 2. Tests

- Unit tests (tests/unit/test_deepc.cpp, 5 new cases): defaults off, validation (including FATAL combinations), setter validation, setter with the hard-coded values reproduces the default transfer exactly (all pools/layers, N), non-default fractions conserve column C and N, receiver thickness 0.3 m puts C only into the top three mineral layers with exactly twice the per-layer share, C/N conserved. make unittest: 601/601 test cases pass (the same 8 known failed assertions in climate svp, Richards, seb, stefan_water as before; none new).
- System tests, 5 batch_13 cells (x0 and x41 CMT71, x34 CMT20, x78 CMT65, x79 CMT3), -p 10 -e 30 -s 10 -t 20 -n 0 = 70 yr, repo config (deep_carbon 1), repo parameters copy, binary built from this tree vs the f4f66d4b campaign binary: **bit-identical** (110 NetCDF files, 417 variables, 0 differences) for (a) keys absent, (b) the three keys set to their defaults, and (c) deep_carbon 0 (G0/G1/G2/G3/G4 in tests/runs5/).
- Closure (yearly, all cells, eq+sp+tr): C residual d(SOC+VEGC+DEADC+DWDC)+(RECO-GPP) max 3.0e-3 g C/m2/yr, N residual max 2.6e-4 g N/m2/yr (float round-off, same size as before; switch on included).

## 3. Switch-on demonstration

Five-cell test (70 yr), end-of-tr horizon C (g C/m2); params-from-CMT-files (CMT71/20/65/3 have rawc fractions 1.0) vs the hard-coded values:

![SHLWC, DEEPC, MINEC at the end of tr](recal_item5_20261212/fig_item5_horizons.png)

Soil C profile (restart-tr.nc) of the same runs:

![SOC with depth](recal_item5_20261212/fig_item5_profile.png)

- x0/x41 (CMT71): MINEC +20% / +9% and SHLWC -20%: with rawc fractions 1.0 the whole fibric rawc increment is buried instead of half of it.
- Receiver thickness 2.0 m with seed depth 3.0 m (orange vs green/red): less C seeded and buried below 2-3 m; the effect is a few percent to 20% of MINEC on these cells, and extra AVLN accumulates in the rootless layers on x78 (127.9 vs 37.3 g N/m2 at the end of the 70-yr run; the known below-root AVLN accumulation, see n_belowroot_exit).
- CMT55 and CMT06 (all eight values non-default, baseline-site configs, 70 yr, I_CMT55_on/off, I_CMT06_on/off): SHLWC 4010 -> 4023 (CMT55) and 3671 -> 3809 (CMT06); DEEPC 7850 -> 7821 and 7762 -> 7796; MINEC 171116 -> 171077 and 170954 -> 170766 g C/m2 at the end of tr; GPP in the last tr year 99 -> 86 and 170 -> 173 g C/m2/yr. Short runs, only to show the switch is live; no calibration meaning.

## 4. Files

- tests/unit/test_deepc.cpp (new cases), include/ModelData.h, src/ModelData.cpp, include/Soil_Bgc.h, src/Soil_Bgc.cpp, src/Cohort.cpp.
- docs_src/recal_item5_20261212/: figures, mk5.py, ana5.py (setup and analysis of the five-cell tests), mk6.py, a6.py (CMT55/CMT06), results5.json.
- To use: "deep_carbon": 1, "deep_carbon_v2_params": 1 (optionally "deep_carbon_xtopmlthick", "deep_carbon_minec_maxdepth") in model_settings. Production stays unchanged until Elchin Jafarov approves switching it on.
