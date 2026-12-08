# feat/hg-panarctic-ready: parameters adopted, hg_t2 default, tests, production evaluation (2026-12-08)

Elchin's instructions were sent at 16:11 ET (t369u) on Dec 8, 2026:
1. "lets use this copy for production" (duplicate-block fix)
2. "lets use and merge this copy" (reading A)
3. Process fire: "why? can that be fixed?"
4. Restarts: "science is a more important criterion, also, making sure that it passes all regression and unit tests is another important criterion"
5. hg_t2: "let's make it default, but hg is turned off in the default mode"
6. "after all these make a commit and push it. and give me your evaluations on making this a production branch"

This commit is on feat/hg-panarctic-ready. It is pushed only to the fork `Elchin/dvm-dos-tem`. Production v5q-gpp-fleaf2, upstream and the other worktrees were not touched.

## 1. Parameters (repo `parameters/` now = `params_readingA_dedupKEEP2`)
- **cmt_bgcsoil.txt: reading A.** `initsoln` changes as follows; nothing else in the file changes:
  - CMT06 and CMT55: 2206 → **7564** (start C:N 84.22 → **24.56**)
  - CMT31 and CMT61: 4138 → **10209** (56.26 → **22.81**)
  - Each value restores that CMT's own pre-99cb5928 ratio. The deep-C pools of 99cb5928 are kept.
- **cmt_calparbgc.txt and cmt_bgcvegetation.txt: duplicate-block fix.**
  - The first CMT75, CMT92 and CMT93 blocks ("Igarka/Abisko Bog - Bonanza Creek Calibration", "Adventalen imnavait calibration") are deleted.
  - The second blocks are kept. They are line-for-line identical to production 29f26b5d, and their PFT name rows match cmt_dimvegetation.txt.
- **Checks:**
  - `diff -r params_readingA_dedupKEEP2/parameters parameters` is empty.
  - Every parameter file now has each CMT exactly once (39 blocks; envcanopy 38, unchanged).
  - `check_init_soil_cn.py --strict --allow 0` exits 0 on the repo file.
- The diff is 4 lines changed in bgcsoil, 111 lines deleted in bgcvegetation and 132 deleted in calparbgc (`prodready/data/params_vs_7f7fbc18.diff`).
- **Not changed:** `layer_n_remap_fix` and `layer_bookkeep_fix` stay default 0 (legacy remap). See the caveat in §6.1.

## 2. hg_t2 default (include/HgTracer.h)
- New `constexpr int T2_DEFAULT = 1`.
- **hg_tracer stays default 0 (Hg off).**
- **How `parse()` treats an absent `hg_t2`:**
  - with `hg_tracer = 1`, it means `hg_t2 = 1`, including the phase-5 calibrated preset (`hg_t2_preset` default 1)
  - with the tracer off, it is inert (effective 0), so nothing changes for Hg-off runs
- **Explicit settings:**
  - `hg_t2 = 0` gives T1, as before.
  - An explicit `hg_t2 = 1` without the tracer is still an error.
  - The error for T1 names (`hg_r_stem`, `hg_r_root`, `hg_k_meth_proxy`, `hg_k_meth_ch4`) under T2 now says to set `hg_t2 = 0` for T1.
- `config/config.js` has no hg keys, so the defaults live only in the code.
- **What an Hg-on run gets with `hg_t2` left at the new default** (`hg_tracer 1` plus `hg_dep_file` with components) is **T2 with the phase-5d/6c preset** (`t2_preset_`):
  - `hg_t2_diss 1`, `t2_evasion 1`, `t2_foliar 2`, `t2_meltroute 1`, `fire_ash 0.1`, `t2_rts 1`, `wash 0.5`
  - `t2_log_kd_org 3.356`, `t2_kdsplit 1`, `t2_xpath 1`, `f_conn 0.53419`
  - `t2_deeproute 1`, `f_deep 1`, `z_deep 1.5`, `t2_snowsink 1`
  - `v_ground 4.14e-5`, `v_snow 1.30e-4`, `fd 0.0719`, `ev_z 0.30`, `snow_kred 0.090`
  - `t2_r_stem 0.0044`, `t2_r_root 0.0067`, `t2_k_meth_proxy 71`
  - `t2_deepspread 1`, `t2_thawrel 1`
  - MeHg, DOC and T3 stay off.
- **This is not the adopted T3K.** T3K is the B2F overlay (`config/hg_t2_overlay_B2F.json`) plus `hg_t3 1`, `hg_t3_closure 1`, `hg_t2_k_meth_proxy 99.97` and `hg_t2_k_meth_ch4 6324`. It still has to be set explicitly. No T3K overlay and no f_conn change was made a default. The preset's `f_conn 0.53419` was already part of hg_t2 = 1.
- **Behaviour changes for existing Hg-on configs:**
  - a config with `hg_tracer 1` and no `hg_t2` used to run T1, and now runs T2
  - such a config now needs an `hg_dep_file` with deposition components
  - T1-name settings in such a config now give an error
  - for T1, add `"hg_t2": 0`
- **Unit tests:**
  - 18 T1 parse settings in tests/unit/test_hg_tracer.cpp now set `hg_t2 = 0` explicitly. 4 test cases had failed on the new default. The other edits keep "needs hg_t2" and T1 tests testing T1 rather than passing for a different reason.
  - A new test checks the following:
    - default Hg-off parse leaves T2 inert and every preset field at its old value
    - explicit `hg_t2 = 1` without the tracer is still an error
    - with the tracer on, an absent `hg_t2` gives the same values as explicit `hg_t2 = 1` (preset, not T3: `t3 = t3_closure = mehg = 0`)
    - `hg_t2 = 0` gives T1
    - tracer-on without a deposition file is an error
- **Model check** (fresh pr10 + eq30, Toolik CMT06, Hg on with the Toolik GEOS-Chem deposition file):
  - an absent `hg_t2` with this commit is **bit-identical** to an explicit `hg_t2 = 1`
  - `hg_t2 = 0` with this commit is bit-identical to `hg_t2 = 0` with the previous binary (T1 unchanged)
  - with the previous binary, an absent `hg_t2` equals `hg_t2 = 0`, confirming the old default was T1
  - the new default (T2) and T1 differ only in the restart Hg state (`hg_state`, `hg_thaw`)
  - every C, N, water and energy output is identical, as expected for a passive tracer
  - full table: data/prodready_checks.md

## 3. Process fire: why it does not burn, and can it be fixed
**Why.**
- Fireweed commit 45fbc5c (2026-08-10, "Check if there is no fuel present and return without doing full calculations") added an early return in `SpreadCalcsRothermelAlbini_Het` (external/Fireweed/C++/FireweedRAFireSpread.cpp:2119):
  `std::all_of(w_o_ij.begin(), w_o_ij.end(), [](int i) { return i == 0.0; })`
- The lambda takes `int`, so each fuel loading (kg m-2, a `double`) is **truncated toward zero** before the comparison. Any loading below 1 kg m-2 counts as "no fuel".
- Arctic and boreal surface fuel beds sit below that: F1p has 0.644, 0.503 and 0.259 kg m-2. The spread routine therefore returns R = I_R = heat source = 0 and leaves its vectors empty.
- Burnup then has no igniting intensity, and the fire does not ignite. The `-l debug` segfault comes from the same empty vectors.
- Classic fire does not use Fireweed and is unaffected.
- The pre-merge pin 31051b0 did not have this check. That is why the pre-merge binary burns.

**Can it be fixed: yes, by a one-token change, `[](double w) { return w == 0.0; }`.**
- I tested this on a **scratch copy only** (`~/tem-dev/panarctic_ready/scratch_firefix/`, not in this commit), on the F1p case, `-n 17` from the same spin restart:

| binary | surface fire ignited at main yr 15 | igniting intensity |
|---|---|---|
| pre-merge binFC (Fireweed 31051b0) | yes | 980.11 kW m-2 |
| this commit (binHD, Fireweed a3391c0) | **no** (debug run segfaults, exit 139) | – |
| scratch: this commit + double lambda | **yes**, exit 0 | 980.28 kW m-2 |

- The small intensity difference is from the other Fireweed changes since 31051b0.

**What a fix requires.**
- Fireweed is vendored as an untracked clone pinned to a3391c0 by `scripts/get_external.sh`, so the change belongs in Fireweed upstream (Joshua Rady).
- Then this repo would bump the pin, or temporarily carry a patch in get_external.sh.
- It should then be checked with:
  - process-fire runs over full fire cycles (F1p burns at main years 15/30/45/60, compared with pre-merge)
  - the fire-off 8-case identity
  - a WIEMIP process-fire case
- **Not applied here**, as instructed.

## 4. Restart chains
- Restart chains are not bitwise: F1-F3 are not ported (PANREADY §2). Per Elchin, the science behaviour and the unit and regression tests are the criteria.
- Science runs should go **straight through** (fresh pr + eq + sp + tr + sc without restart splits), or accept and record the split differences (25/36 outputs differed at 30+45 and 60+15).
- F4/F5 stay ported and default 0.

## 5. Tests (binHD = this commit's code, md5 c6d84fe1; built with ~/tem-dev/build.sh -j2)
- **Unit tests:** **592/592 test cases pass** (591 + the new hg_t2 default test).
  - doctest reports 8 assertion failures inside cases marked expected-to-fail ("[KNOWN BUG: xfail]" and documented legacy-bug tests).
  - Those same 8 appear at 7f7fbc18 (591/591, 8) and at the merge; none is new.
- **Regression** (`tests/regression/run_regression.sh -j 4`, reference binPR1 = 9efc24d7/7f7fbc18 code, candidate binHD):
  - **prod** case set (8 cases: TVC/HPC × warming × nfeed): **PASS**. A == B bit-identical, determinism B == R, closures OK, run_status OK.
  - **calib8** case set (8 cases): **PASS**, with the same checks.
  - Each set is 24 runs (20-yr spin-up + sc 75).
  - These cases use their own parameter sets. They show that the code change (hg_t2 default) leaves the default Hg-off model bit-identical.
- **Committed-parameter checks** (fresh pr10 + eq65, Hg off, defaults; `data/prodready_checks.md`, fig 1):
  - **CMT75, CMT92 and CMT93 now start and finish on the repo parameter files**, on both the Toolik and bog templates.
    - The parameter line-count FATAL is gone and there are 0 NaNs.
    - Year-0 C:N is 20.26, 21.81 and 29.17.
    - NPP last10 is 110-192 g C m-2 yr-1, with no AVLN spike.
  - **Reading A start C:N is present:** year-0 C:N is 24.56 for CMT06/55 and 22.81 for CMT31/61, uniform over layers.
  - **Bit-identity:** all 14 runs with binHD and the repo parameters are bit-identical to the earlier binPR1 runs on the equivalent parameter copies (212 or 178 output variables each, 0 differing). This covers CMT05/13/50 (unchanged), 06/55/31/61 (reading A) and 75/92/93 (KEEP2).
  - Identity against the *old* repo parameters is not expected for 06/55/31/61 (new start) or 75/92/93 (these did not run before).

## 6. Evaluation: making this a production branch
**Ready:**
- Default Hg-off model is bit-identical to the previous default (both regression sets).
- Unit tests and both regression sets pass.
- Every one of the 39 CMTs except bare ground (CMT00) starts and completes with the committed parameters. 38 were tested earlier as forced-CMT load tests, now including CMT75/92/93.
- Start C:N is restored where the deep-C recalibration broke it.

**Blockers and decisions before calling it production:**
1. **Reading A plus the legacy layer N remap (the main science blocker).**
   - On the deep-carbon Toolik column, CMT06/55 release about **771 g N m-2 in one year** (eq yr 11, at a humic layer combine), leaving **727 g N m-2 unrooted AVLN** (fig 1 here, ALLCMT fig 2).
   - With the defaults, 10 unchanged CMTs also strand 89-520 g N m-2 of organic N on near-zero C. That is a legacy-remap problem that predates reading A.
   - `layer_n_remap_fix 1` + `layer_bookkeep_fix 1` remove both, and CMT06 AVLN ends at 0.41.
   - Recommendation: set them in the science config, or make them the default after Calibration-expert reviews the all-CMT results (not done yet). Changing that default changes the Hg-off regression baseline.
2. **Process fire is broken** by the Fireweed pin (§3). Only classic fire can be used until the upstream fix and pin bump. This includes WIEMIP process-fire runs.
3. **Restart chains are not bitwise** (F1-F3 absent). Production runs should go straight through, or the difference should be documented. 50+50 and mid-season restarts were never tested.
4. **Hg-on default is T2 phase-5d preset, not T3K.**
   - If T3K is meant to be the production Hg configuration, it must be passed explicitly (B2F overlay plus hg_t3 settings), or a separate change must make it the default.
   - Existing Hg-on configs without `hg_t2` change behaviour (§2).
5. **Regression coverage is narrow.** Both sets are TVC/HPC, Hg off, fire off, upland, from restarts. There is no wetland, fire-on, process-fire or Hg-on case in the harness. Adding one bog case and one Hg-on case is advisable.
6. **Spin-up.** 75 fresh years does not build permafrost at Toolik (ALD hits the 5 m column bottom). A production spin-up must be much longer than these test runs. Nothing here was run long enough to judge equilibrium C:N.
7. **Lineage size.** The branch is 1081 commits ahead of production 29f26b5d. It merges upstream develop bc66555a and WIEMIP4 144ed082. Moving production to it is a large jump; tag 29f26b5d first.
8. **Open items:**
   - Calibration-expert review of the reading-A all-CMT results
   - Ben Maglio and Helene Genet on initsoln
   - the first-block (Bonanza Creek / imnavait) CMT75/92/93 calibrations that were dropped
   - rebuild from the pushed SHA (test binaries carry a "-dirty" GIT_SHA)

![fig1](panready_20261208/prodready/figures/prodready_fig1_params_avln.png)
![allcmt AVLN](panready_20261208/allcmt/figures/allcmt_fig2_avln.png)
![fire](panready_20261208/figures/panready_fig6_fire_f1p.png)

VM time for this pass:
- builds: 221 + 219 (scratch) CPU-s
- unit tests: 523 + 234 CPU-s
- regression: 772 + 799 CPU-s
- 19 check runs: see data/time
- 2 fire runs: 37 CPU-s
- Total ≈ 3678 CPU-s ≈ 1.02 core-h, ≤ 4 model processes at once.
