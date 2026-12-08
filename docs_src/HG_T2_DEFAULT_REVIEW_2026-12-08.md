# hg_t2 default-on review (D5), 2026-12-08

Docs-only review material. Written on branch `feat/hg-fconn` (tip `df6d2a0e` when started). Nothing run, no code, no
parameters, no config, no default changed, nothing pushed. **This note does not decide D5. It lays out what the decision is
and what each option would change.** Every number below is quoted from an existing section of
`docs_src/WORK_NOTES_hg_t2.md` (cited as "WN n"), `docs_src/HG_T2_design.md` ("design"), `docs_src/HG_RESUME_2026-12-08.md`
("resume") or read from the source on this branch (`include/HgTracer.h`, `config/*.json`).

## 1. What D5 is, and why it was left to Elchin

- **Wording** (design section 12, "Decisions for Elchin"; repeated in design sections 18 and 19): "D5: whether T2 defaults (hg_t2 = 1) become default with the
  tracer once phase 5 passes." Design section 18 and WN 6 (item 4 of the preset text) say the same thing differently: "The master
  switch hg_t2 stays default 0 (D5 not flipped)."
- **Status**: `hg_t2` has stayed default 0 in every summary since: WN 5 ("the hg_t2 master switch stays at 0 (D5, Elchin's
  decision)"), WN 6, 8, 9, 16.6 ("preset unchanged per D5"), and the resume (sections 1 and 3.4). No note records a default-on
  decision either way. The resume lists it as "Elchin's review and is not started".
- **Why it is his**: it changes what every tracer-on run does, which overlay (R1B, B2F, T3K, with or without the f_conn
  sensitivity) counts as "the" Hg model, and what the parser treats as the baseline. All of those are model-of-record choices, and
  each earlier Hg adoption (R1B in WN 22, B2F in WN 23.x, T3K in WN 25) was his call.
- **Name clash to avoid**: WN 19.6 and the ledger line in WN 19 use "D5" for a *DOC-step warming run*. That is unrelated to this
  decision.

## 2. What the code does today (read from this branch)

| item | default in source | where |
|---|---|---|
| `hg_tracer` | 0. "0 off (default), 1 on". Off means nothing runs. | `HgTracer.h:240`, header comment l.3 |
| `hg_t2` | 0 (T1 unchanged). | `HgTracer.h:287` |
| `hg_t2` needs `hg_tracer` | `hg_t2 = 1` without `hg_tracer = 1` is a parse error. | `HgTracer.h:706` |
| `hg_t2_preset` | 1, acts only when `hg_t2 = 1` (absent keys take the 5d calibrated values). | `HgTracer.h:343`, parse l.577 |
| `hg_mehg`, `hg_t2_mehg_preset` | 0, 0 (MeHg and its preset are separate opt-ins). | `HgTracer.h:272, 385` |
| T2 components (`t2_diss`, `t2_evasion`, `t2_xpath`, `t2_kdsplit`, `t2_snowsink`, `t2_deeproute`, `t2_deepspread`, `t2_thawrel`, `t2_doc`, `t2_ev_light`, `t2_ev_diff`, ...) | all 0 at component level; with `hg_t2 = 1` the preset switches the 5d set on. | `HgTracer.h:287-425` |
| `hg_doc_c_loss`, `hg_t2_doc_hglim`, `hg_doc_kdoc` | 0, 0, 0. | `HgTracer.h:402, 405, 408` |
| `hg_t3`, `hg_t3_closure`, `hg_t3_dlogkd_mehg`, `hg_t3_fred`, `hg_t3_wavail`, `hg_t3_so4` | 0, 0, 0.0, 0.0, 0.0, 0. | `HgTracer.h:427-436` |
| `hg_t2_fconn_trait`, `hg_fconn_b` | 0, 0.0 (b = 0 is bitwise T3K). | `HgTracer.h:440-442` |
| `hg_f_conn` | 1.0 in the struct; the preset replaces it (0.534), and the B2F overlay sets 0.582. | `HgTracer.h:347`, `config/hg_t2_calibrated.json`, `config/hg_t2_overlay_B2F.json` |
| `hg_spinup` | 1, but acts only with `hg_tracer = 1`. | `HgTracer.h:263` |
| Deposition | one CSV per run (`hg_dep_file`) or the constant `hg_dep_soil`; `hg_t2` expects the component columns (hg2_wet / hg2_dry / hg0_soil). | `HgTracer.h:259, 287, 492-532` |
| Hg keys in the global config | none found: `git grep` for `hg_t2`, `hg_t3`, `hg_tracer` in `config/*.js` and `config/*.json` hits only the Hg overlay files and the calibrated JSON. | `git grep` |

Two consequences for the D5 wording:
1. **"Default-on" can only mean "hg_t2 = 1 whenever hg_tracer = 1".** Switching the `hg_t2` default to 1 while `hg_tracer`
   stays 0 would make every tracer-off run fail the `l.706` check.
2. **Flipping `hg_t2` alone does not give T3K.** With `hg_t2 = 1` and nothing else, the parser applies `t2_preset_`, which is
   the 5d set (WN 9), not B2F or T3K. WN 9 scored it 10 of 12 bands on the old count (HPC Ro 0.8 % under, HPC Rm 1.0 % over,
   TVC export 3.995 at the 4.0 edge), with no MeHg-on preset (`hg_t2_mehg_preset`), no DOC step 2, no re-emission fix R, no depth-dependent evasion and
   no T3 closure. Everything that makes T3K score 9/9 and 7/7 sits in an *overlay* (B2F file plus four T3K keys), not in the code
   defaults or the presets. There is no T3K overlay file on this branch: `config/` has `hg_t2_calibrated.json`,
   `hg_t2_overlay_{S5F,R1B,B2F}.json` only (T3K = B2F + `hg_t3` 1, `hg_t3_closure` 1, `hg_t2_k_meth_proxy` 99.97,
   `hg_t2_k_meth_ch4` 6324; WN 25.1).

## 3. Which configuration would become the default

- **Configuration of record: T3K** (WN 25.1, resume 1): B2F overlay (`hg_t2_overlay_B2F.json`: 22 `model_settings` keys incl.
  `hg_tracer`, `hg_mehg`, `hg_t2`, `hg_t2_mehg_preset`, DOC step 1 and 2, R1B light term, depth-dependent evasion option B,
  `hg_fd` 0.215) + `hg_t3` 1 + `hg_t3_closure` 1 + k rescale (99.97 / 6324), with `hg_t3_dlogkd_mehg` 0, `hg_t3_fred` 0, sulfate
  off. Per-site keys (`hg_dep_file`, `hg_sc_year0`) and `dynamic_lai 1` come from the case, not the overlay (B2F `_site_keys`).
- **f_conn is not part of it.** FC1R (`hg_t2_fconn_trait` 1, `hg_fconn_b` 1, f_ref 0.493) is a **labelled sensitivity**. Default
  stays T3K with `hg_fconn_b` 0, which is bitwise T3K (WN 28.3: FCA1/FCA2, 0 diffs in every variable). Elchin's decision of
  2026-12-08 (resume 2, WN 32). Not adopted.
- **Parked N-cycle line: not part of it** (section 8).

## 4. What changes if hg_t2 (as T3K) is on, from existing scored results

### 4.1 Scores (WN 22, 25.1, 30.2; fig 49 below)

| | S5F | R1B (WN 22) | B2F (WN 23) | **T3K (WN 25.1)** | FC1R sensitivity (WN 30.2) |
|---|---|---|---|---|---|
| 9 scored Hg bands | 8/9 | 9/9 | 9/9 | **9/9** | 9/9 |
| MeHg primary | 7/7 | 7/7 | 7/7 | **7/7** | 7/7 (fen export 47.8 of 50) |
| TVC / HPC / fen %MeHg | | 0.75 / 0.093 / 2.21 | 0.751 / 0.093 / 2.223 | 0.747 / 0.0935 / 2.220 | |
| TVC Ro (band 0.29-0.41) | 0.750 (out) | 0.378 | 0.4021 | 0.4025 (margin 0.0075 to the top) | 0.4025 |
| THg export TVC / HPC / Toolik | 1.42 / 1.00 / 0.78 | 0.84 / 0.98 / 0.69 | | 0.875 / 0.983 / 0.713 | 0.761 / 0.851 / 0.709 |
| Hg balance error max | | 2.5e-9 | | 0.4-3.5e-9 ug/m2 | 0.6-3.3e-9 |

- The deep-permafrost check just done (WN 33, 2026-12-08) finds the T3K deep store **consistent** with Schuster 2018 / Azaroff 2026:
  deep Hg:C 1.54 / 1.69 / 1.58 (TVC / HPC / Toolik) against medians 1.59 and 1.35; permafrost-store gain 0.56 / 0.58 / 1.52 ug/m2/yr
  (low end of the dated-core range 0.79-9.31; the 1.8-3.5 figures belong to the superseded 5c / 5d state). Recommendation there:
  keep `f_deep` at 1. Two low-side items remain (no C below about 2.2 m at TVC / HPC; 0.5-1 m mineral Hg:C 1.3-1.8 against 3.2
  in the Toolik pit B horizons). So no new deep-store reason argues against default-on, and none argues for it.
- Warming (WN 26, W6 +8 C, last 20 yr): the T3 closure damps the TVC response 10-12 % (MEHGPROD 26945 -> 23654, THg export
  2.70 -> 2.46); HPC is unaffected; the Toolik fen collapse is hydrology, not Hg (ALD 0.66 -> 4.86 m), and the fen control drifts after 2024.
  Re-emission under +8 C: thaw-layer evasion about 0 at TVC under B2F (R1B 17.1; option A upper sensitivity 5.31 ug/m2/yr; WN 23.x).

### 4.2 It is not diagnostic-only any more (important for D5)
The T1 / T2 tracer reads C, N, water and energy and never writes them (WN 1, 6, 7: C/N/water/energy identical, checked repeatedly,
latest WN 12 "all on (cs/sub_t2j)" PASS). **The T3K overlay includes `hg_doc_c_loss` 1** (inherited from S5F, WN 20), which makes
DOC a real C flux:
- GPP, NPP, SOC, VEGC, N and water stay bit-identical; **RHSOM, RECO and NEP change** by the DOC adjustment (WN 20.3, 20.6, last
  20 yr, g C/m2/yr): TVC RHSOM 225.62 -> 223.65 (NEE 19.98 -> 18.01), HPC 181.54 -> 179.10 (NEE -8.90 -> -11.35),
  Toolik proxy 53.44 -> 52.83. DOCLOST 2.2 / 2.9 / 0.6. Under +8 C NEE shifts by the same constant offset of about -2 (WN 20.7).
- Carbon closure holds with the new DOCLOST and DOCPOOLC terms (residual about 0.0005 / max 0.004; WN 20.3). R1B and B2F keep C / N / water bitwise equal to S5F (WN 22, 23) and T3 is Hg-only, so these offsets are the S5F ones; they were not re-tabulated for T3K.
- Anyone comparing a default-on run with an existing tracer-off carbon baseline would see the RHSOM / NEP
  offset above, so a default-on switch is a change of the C budget outputs of tracer-on runs, not only an addition of Hg outputs.
  (Tracer-off runs are unaffected, see section 5.)

### 4.3 Cost
- **Documented**: the full T2 + T3 + FCONN programme booked a ledger total of 14.8961 core-h (WN 30.6; T1 was 2.0586 of that), and one fresh
  Toolik-cell spin-up (pr 100 + eq 1000) costs about 0.10 core-h (FCONN_design line 316, WN 27 stage A about 359 s wall per cell).
  The Hg spin-up is analytical (`hg_spinup_years` 5000, `hg_spinup_cycle` 10; `HgTracer.h:263-267`), so it adds no model years.
- **Not documented**: a paired Hg-on vs Hg-off wall-clock or memory comparison. None of the notes measure it, and no run was
  made for this review. If the run-time cost matters for the decision, that is a measurement still to take.
- Restart and output footprint: with `hg_t2` on, the restart `hg_state` vector is longer (117 vs 94; WN 9, 12), the optional restart
  variable `hg_thaw` is written when the thaw switches are on (WN 11), and the T2 output set adds files (HG_*, MEHG_*, DOC*; `config/output_spec.csv`).

### 4.4 Caveats that stay open whether or not it is default
- **Toolik report-only metrics** (WN 22, 29.5, 30.2; resume 3.2). Ro 1.058 (band 0.29-0.41), Hg:DOC 0.862 (0.2-0.45), net Hg(0) 5.00
  (5.8-7.2), winter share 0.480 (0.30-0.44), May-Jun share 0.653 (0.35-0.60), DOC export 0.58 (1-5 g C/m2/yr), stream DOC 5.0 (8-20 mg/L).
  They are not scored because the Toolik CMT06 carbon is not recalibrated, and the screen failed (WN 29, 31: the cause is N structure).
  Default-on would make a model with five out-of-band Toolik diagnostics the default.
- **Restart dependence of thaw release** (WN 11, 12 item 4): `zpf` and thaw release depend on run history. A restart without
  `hg_thaw` gives no thaw release until a year up to the reference year (`hg_t2_thaw_ref_year` 2024, calendar years) sets it.
  A default-on switch would meet this in every restart chain of a tracer-on run.
- **Restart incompatibility**: a restart written by a T1-only or Hg-off model is not interchangeable with a T2 run
  (`hg_state` length). Mid-season restarts are not covered by the bitwise restart test of the N branches (resume 3.5).
- **Scope of calibration**: the whole T2 / T3 set was fitted and scored at TVC, HPC and the Toolik proxy / fen cells (1-D site
  runs, per-site deposition CSV). The notes document no multi-cell or gridded Hg run, and `hg_dep_file` is a single CSV per run.
  This review does not assess gridded use.
- **Other open items** (resume 3): f_conn leftovers (LOSO Toolik 51.64, b = 0.5 vs 1), wetness / landscape MeHg contrast not built
  (WN 27 shows drainage class alone gives none), sulfate unfitted, WN 27 sign-off not recorded, shared T1 parameter copies (WN 6).

## 5. Bit-identical behaviour when off

Documented, and re-checked at each stage:
- **`hg_tracer` 0 (the current default)**: nothing runs. Hg-off 8-case production regression PASS on every binary that added code:
  binT2p6c vs binM (WN 12, P6R3); binT3 vs binR (WN 24.2); binFC vs binR (WN 28.3, FCP). Unit tests 589/589 with the same 8 known
  non-Hg xfail assertions (WN 28.2).
- **`hg_t2` 0 with the tracer on (T1)**: every shared variable identical to the T1 final (VF4); the only difference is the
  restart `hg_state` length (117 vs 94) and the T2 output-file set (WN 9, 12).
- **Switch-by-switch**: `hg_t3` 1 at its defaults == B2F (0 diffs, 8 groups; WN 24.2). `hg_t2_fconn_trait` 1 with `hg_fconn_b` 0
  == T3K bitwise (WN 28.3). Each earlier layer is bit-identical when off (WN 6, 8, 11, 20, 23).
- **After a default flip, tracer-off runs are expected to stay bit-identical** (`hg_tracer` 0 means nothing runs, header l.3).
  This is an expectation, not a test: no code change that moves the default was made, so the identity would have to be rerun.

## 6. What Elchin would be deciding (options, not a recommendation)

| | Option | What it means | What it would need (not done) |
|---|---|---|---|
| A | **Keep `hg_t2` default 0** (status quo) | Tracer-on users pick the Hg model through overlays; T1 stays what `hg_tracer 1` alone gives. | Nothing. |
| B | **Flip `hg_t2` to 1 when `hg_tracer` is 1, presets unchanged** | Tracer-on runs get the 5d preset (WN 9, 10 of 12 bands old count), without MeHg, DOC step 2 or T3. Does *not* give T3K. | A code change in the parse; unit tests; the T1-path tests would change T1 would then need an explicit `hg_t2` 0. |
| C | **Flip it and re-point the presets to T3K** | A bare `hg_tracer 1` gives the T3K model (including `hg_doc_c_loss`, so RHSOM / NEP change; section 4.2). | A code change: `t2_preset_` and `t2_mehg_preset_` take the B2F + T3K values, `hg_t3` defaults on. New identity runs against the overlay (bitwise T3K), the Hg-off prod regression, the 8-case suite, the all-on C/N/water/energy check, unit tests. Run cost per WN ledger scale (identity suites were 0.1-0.3 core-h each). |
| D | **Keep default 0, write a T3K overlay file** (`config/hg_t2_overlay_T3K.json`, B2F + the four T3K keys, plus a short README of the per-site keys) | T3K becomes a named, reproducible switch-on; no code or default change. | A config-only commit. A bitwise check that the file reproduces the T3K runs would be a run (small), if wanted. |
| E | **Defer** until the Toolik carbon problem has an owner (so five Toolik metrics can be scored), the f_conn leftovers close, or the C-budget effect of `hg_doc_c_loss` is accepted as default behaviour | The review is revisited then. | Nothing now. |

Sub-choices that ride with any "on" option: which overlay is the default (T3K recorded as adopted); whether `hg_doc_c_loss` (the only
switch in the set that moves C outputs) is part of the default or stays an opt-in; f_conn stays `b` 0 per his 2026-12-08 decision.

## 7. Recommendation to put in front of Elchin (review material, not a decision)

The evidence supports **A + D** as the lowest-risk reading: keep `hg_t2` at 0 for now, and record T3K as a named overlay file so it is
one switch to reproduce. Reasons from the notes: (1) flipping `hg_t2` alone gives the superseded 5d preset, not T3K (section 2);
(2) a T3K default carries `hg_doc_c_loss`, which changes RHSOM / NEP of tracer-on runs, a different kind of change from all earlier
Hg adoptions (section 4.2); (3) five Toolik metrics are still out of band and unscored, and the restart dependence of thaw release is
open (section 4.4); (4) no paired cost measurement exists (section 4.3); (5) the calibration scope is three sites. If Elchin wants T3K
as the bare-tracer default, **C** is the honest implementation, and it should come with the new identity runs listed in section 6.
This is the author's reading of the notes. It is his decision.

## 8. Does anything from the parked N-cycle line come in? No.

- The N-cycle (Toolik, local `feat/n-ri-candidate`, worktree `~/tem-dev/nextract/wt`) is wrapped as **parked, not solved**: items 4, 5, 6 meet
  the wording they were scored against; items 1, 2, 7 are parked and item 3 passes only the pooled test (resume 4). **RI is not adopted.**
  **X3 fl0.03 stays the CMT06 calibration of record.**
- `git merge-base --is-ancestor feat/n-ri-candidate HEAD` is false on this branch, so no N-branch commit is in `feat/hg-fconn`.
  Nothing in sections 2-6 depends on N code. Any T3K or default-on test would run on the current CMT06 calibration.
- The only link is the Toolik N diagnostic of WN 31 (on `feat/hg-toolik-c`), which explains why the Toolik Hg metrics stay report-only.
  A default-on decision does not change that.

![fig49](figures_hg_t2/hg_t2_fig49_t3_score.png)
*Fig. 49 (WN 25): T3K and T3R against B2F, position in band for the 9 scored bands and the 7 MeHg primaries. All inside.*

![fig59](figures_hg_t2/hg_t2_fig59_s33_deep_profiles.png)
*Fig. 59 (WN 33): T3K deep Hg:C and stock profiles against Schuster / Azaroff / Olson.*

Nothing pushed. No PR. No LEDGER append (no runs).
