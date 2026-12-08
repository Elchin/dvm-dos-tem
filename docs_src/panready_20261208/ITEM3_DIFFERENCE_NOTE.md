# Item 3: which model the pan-Arctic science run is (final for this commit)

Science branch = **feat/hg-panarctic-ready**, local, at the commit that adds this file (`git log -1 -- docs_src/panready_20261208/ITEM3_DIFFERENCE_NOTE.md`).
It is the merged candidate 85ebb030 plus the F4/F5 restart port, run with the reading-A **parameter copy**.

It is **not** production v5q-gpp-fleaf2 (29f26b5d). A run on it is **not** a reproduction of the October WIEMIP outputs, even with Hg off.

| difference | detail |
|---|---|
| lineage | 85ebb030 is 1081 commits ahead of production 29f26b5d. That is feat/hg-t3 (1015 ahead) + 5 to feat/hg-fconn fedb4c3a + 61 from the two merges. |
| restart carry fix | 66cfec02 (BNF previous-year memory and ponded water across restarts; bug fix, approved) is on this line, **not** on production. |
| start C:N | the repo `parameters/cmt_bgcsoil.txt` is **unchanged** (CMT06/55 84.2, CMT31/61 56.3). The run must use the reading-A copy (CMT06/55 24.56, CMT31/61 22.81). Production starts CMT06 20.8, CMT31 15.0, CMT55 18.4, so the start differs from production and from feat/hg-t3. |
| upstream dvmdostem | 701e1109 merges upstream/develop bc66555a (2026-12-04; PRs #868/#869/#872, pyddt incl. CRS id). |
| fire model | 85ebb030 merges rady/WIEMIP4 144ed082 (Reburn / Fireweed a3391c0 / Burnup cd48660, pinned in scripts/get_external.sh). |
| fire_wiemip_fixes | new switch, default -1 = follow `model_settings.fire`. With fire off, runs are bit-identical to the pre-merge Hg line (merge worker: 8-case PASS, T3K 0 differing variables; re-checked here for binPR0/binPR1). With fire on, the WIEMIP4 litter, root and layer fixes are on. |
| process fire | broken by Fireweed 45fbc5c (int lambda, PANREADY §3). Classic fire works. |
| restart port | **landed**: F4 `restart_bgc_queue`, F5 `restart_growingttime`, both default 0 and bit-identical when off. F1-F3 are **not** on this line, so restart chains with thermal_solver 1 are not bitwise (25/36 outputs differ in 30+45 and 60+15 sp splits). |
| layer N remap | `layer_n_remap_fix` / `layer_bookkeep_fix` exist, default 0 (legacy). With reading A and deep_carbon 1 the legacy remap leaves a large deep N pool (PANREADY §1.4). |
| Hg | code present, off by default (hg_tracer 0, hg_t2 0). T3K is not the default. f_conn is not adopted. |
| not included | RI / org_reinit_cn and the other parked N-cycle switches; F1-F3. The later restart fixes are partly in (F4/F5 only). |

Calibration-expert review of this note: pending.
