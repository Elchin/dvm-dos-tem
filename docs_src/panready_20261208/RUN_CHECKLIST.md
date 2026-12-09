# Pan-Arctic science run checklist (no run launched; Elchin sets up and tests the run himself)

- [ ] **Pin the commit**: feat/hg-panarctic-ready at the commit adding this file (`git -C <wt> log -1 --format=%H -- docs_src/panready_20261208/RUN_CHECKLIST.md`).
      Rebuild from that clean commit with `~/tem-dev/build.sh` so the netCDF Git_SHA attribute has no "-dirty". The test binaries binPR0/binPR1 were built from a dirty tree.
- [ ] **cell_timelimit**: `model_settings.cell_timelimit` 86400 (October retry value) or 0 (no limit). The repo config.js default is 0 (config/config.js:220). Do not use a short limit.
- [ ] **Per-cell timer reset** present: `git grep -n "this->md.cell_stime = time(0)" -- src/Runner.cpp` (line 35 on 85ebb030).
- [ ] **Start C:N on the parameter copy**: `IO.parameter_dir` points to a copy whose cmt_bgcsoil.txt passes
      `python3 check_init_soil_cn.py --file <copy>/cmt_bgcsoil.txt --strict --allow 0` (exit 0). The checker is at docs_src/panready_20261208/src/check_init_soil_cn.py.
      The repo parameters/ file is unchanged and **fails** this check.
- [x] **layer N remap decision** (decided 2026-12-08, Elchin: "proceed with your advice"): set **both** `layer_n_remap_fix 1` and `layer_bookkeep_fix 1` in the science config
      (`config/config_science_carbon.js`); the committed defaults **remain 0**; record both values in the run config (check `config_record.js`). A run that leaves the defaults gets the legacy remap and the CMT06/55 release.
- [ ] **Fresh pr + eq** (restart_from ""). No restart from before the initsoln change: it carries per-layer ORGN.
- [ ] **Restart-switch decision**: if the run is chained through restarts, set `restart_bgc_queue` / `restart_growingttime` (default 0) as decided.
      With thermal_solver 1 the chain is not bitwise without F1-F3 (not on this branch). Run stages straight through, or accept and record the difference. Mid-season restarts are untested.
- [ ] **Process fire**: fixed by `scripts/external_patches/Fireweed/0001-all-zero-fuel-check-double.patch` (the Fireweed 45fbc5c int lambda made fuel beds < 1 kg m-2 never burn, PANREADY §3). Before any `fire_process_wildfire` true run, run `scripts/get_external.sh` and check that it reports `+ local patches` for Fireweed, then rebuild (processfire/PROCESSFIRE_NOTES.md). Classic fire is unchanged.
      `fire_wiemip_fixes` default -1 follows `fire`.
- [x] Hg off for a carbon science run (`hg_tracer 0`, explicit in `config_science_carbon.js`). Do not set hg_t2 alone (that gives the 5d preset, not T3K).
- [ ] Fresh output directories. Never reuse or overwrite restarts or outputs. ≤ the agreed cores.

## Update 2026-12-08 (commit adding docs_src/PRODREADY_2026-12-08.md)
- The repo `parameters/` now carry reading A (CMT06/55 initsoln 7564, CMT31/61 10209) and the CMT75/92/93 duplicate-block fix. A science run can use `IO.parameter_dir` = the repo `parameters/`, and the strict check passes on it.
- `layer_n_remap_fix` / `layer_bookkeep_fix` are still default 0. **Decide** whether to set both to 1 in the science config (PRODREADY §6.1).
- Hg: the default is off (`hg_tracer` 0). With `hg_tracer 1`, an absent `hg_t2` now means T2 with the phase-5 preset, and needs an `hg_dep_file` with components. **T3K is not the default**: pass the B2F overlay and the hg_t3 settings explicitly if T3K is wanted.
- Process fire: fixed by the tracked Fireweed patch that get_external.sh applies. It was checked on one F1p case only (processfire/PROCESSFIRE_NOTES.md) and is not calibrated pan-Arctic.
- Restarts: run straight through.

## Update 2026-12-08 (production-candidate preparation, docs_src/panready_20261208/PRODPREP_NOTES.md)
- **Layer-switch decision recorded:** set both to 1 in the science config (`config/config_science_carbon.js`), defaults remain 0, run straight through, Hg off for carbon science.
- `config/config_science_carbon.js` is accepted by the model and gives both switches = 1: a fresh Toolik CMT06 pr10 + eq65 run is bit-identical to the T06L result (72 variables). It carries the Toolik-template overrides of the L runs (not calibrated for other regions).
- This does **not** make every CMT ready: CMT12/CMT20/CMT14 residuals (check on their own inputs, do not retune from the Toolik template), the CMT32 NPP drop, 75 yr is not equilibrium, humic C:N 25.6 is not evidence of equilibrium 36-79, process fire is fixed but checked on one case only, restart chains not bitwise, column N drift about 38 g N m-2 is the parked item.
