# S3B1_CMT06: CMT06 step-3 soil C re-tune on the BNF-routing binary (work notes)

Branch bnf-input-rooted-layer. This is a tooling and design commit; no model source changes. Approved by Elchin ("yes, re-do it").

## Why
With soil BNF routed into the rooted layers (bnf_rootzone_frac f, moss_avln_transfer_k k; see bnf_input_rooted_layer.md), the vegetation of S3L6_CMT06_09 is no longer N-starved: GPP is 400-420 instead of 94, PLANTN is 4.4-5.5 and the N ratio is about 1.0. The soil levers were tuned under starvation (s2df/d2mf x10, kdcsompr x3), so soil C now overshoots (right panel): SHLWC +260 to +311 %, DEEPC +38 to +41 %, MINEC +19 to +24 %, ORGN +13 to +18 %. In GEN_f05, about half of shallow C is RAWC (~6.9 kg C m-2); the rest is SOMPR 4.3, SOMCR 1.8 and SOMA 0.3. That makes the decomposition rates the main levers, and s2df/d2mf can come back down.

![design](bnf_input_rooted_layer/fig3_S3B1_design.png)

## Design (21 members, each a copy of S3L6_CMT06_09 plus the edits below; multipliers are on the 09 values)
| member | kdcrawc | kdcsoma | kdcsompr | kdcsomcr | s2df | d2mf | f | k |
|---|---|---|---|---|---|---|---|---|
| 01 core | 4 | 1.5 | 2 | 1.25 | 1 | 1 | 0.5 | 0 |
| 02 core | 4 | 1.5 | 2 | 1.25 | 1 | 1 | 0.3 | 0 |
| 03 core | 4 | 1.5 | 2 | 1.25 | 1 | 1 | 0.5 | 0.15 |
| 04 core | 4 | 1.5 | 2 | 1.25 | 1 | 1 | 0.3 | 0.15 |
| 05 one lever | 4 | 1 | 1 | 1 | 1 | 1 | 0.5 | 0 |
| 06 one lever | 1 | 1 | 3 | 1 | 1 | 1 | 0.5 | 0 |
| 07 one lever | 1 | 1 | 1 | 1.5 | 1 | 1 | 0.5 | 0 |
| 08 aggressive | 8 | 3 | 4 | 2 | 1 | 1 | 0.5 | 0.15 |
| 09 core + transfer | 4 | 1.5 | 2 | 1.25 | 0.5 | 0.5 | 0.5 | 0 |
| 10 core + S3L5_02 N levers (micbnup 4.1195, kn2 0.0042, nmincnsoil 29.73) | 4 | 1.5 | 2 | 1.25 | 1 | 1 | 0.5 | 0 |
| 11 core + S3V1_CMT06_05 veg levers (nfall x0.3) | 4 | 1.5 | 2 | 1.25 | 1 | 1 | 0.5 | 0 |
| 12-21 LHS, seed 4101 | 1.5-8 log | 1-3 log | 1-4 log | 1-2 log | 0.3-1 log | 0.5-1 log | 0.3-0.5 | 0-0.2 |

Per-member values are in design_S3B1_CMT06.json. The design script asserts that every parameter line other than the edited keys is byte-identical to 09 (or to S3V1_05 for member 11), and that each config points only to its own run dir.

## Scoring
finalize_step3_B1_CMT06.py is a copy of finalize_step3_L6_CMT06.py with these changes:
- CONTROL (used for the pass test, dVeg%tgt and veg blocks A/B) is GEN_f05: S3L6_09 params, f 0.5, same binary.
- REFERENCE (block C) is S3L6_CMT06_09 (routing off).
- S3L5_CMT06_00 is re-scored for continuity.
- Lever columns are kdcrw_x kdcsa_x kdcsp_x kdcsc_x s2df_x d2mf_x f k.
- It asserts that the TAG starts with S3B1.

Soil targets are SHLWC 3358, DEEPC 8401, MINEC 44252 and ORGN 2698, each ±25 %. The veg/eco gates and the absolute N-ratio band 1.4-1.6 come from the step-2 analyzer.

## Running
- Binary: bin_S3B1/dvmdostem, a copy of dvmdostem_gen built from 6979203a (sha256 dfbbb2b30c92af66).
- Args: --force-cmt 6 -p 100 -e 2000 -s 250 -t 115 -n 0. Spec: spec_step3B1.csv (AVLN and NETNMIN layer-resolved).
- Feeder: launch_step_B1.sh. It starts a member only when the VM has fewer than 14 dvmdostem processes in total and fewer than CAP of ours. CAP is 2 while any W0 (moss_w0) model process exists or before 17:30 UTC, and 14 after that.
- When every member has exited, the feeder writes ALL_DONE to jobs_S3B1_CMT06.out and runs the finalize, which produces step3_S3B1_CMT06.txt/.json/_veg_full.txt and adds a HYBRID_LOG section.
- Launched 2026-12-16 16:37 UTC.

## Files (copies in docs_src/bnf_input_rooted_layer/S3B1/)
design_step3_B1_CMT06.py, finalize_step3_B1_CMT06.py, launch_step_B1.sh, jobs_S3B1_CMT06.txt, design_S3B1_CMT06.json, plot_b1_design.py.

## Incident
A test call of the new finalize with --runs and TAG S3L6_CMT06 overwrote the campaign files step3_S3L6_CMT06.txt/.json. I regenerated both with the original finalize_step3_L6_CMT06.py (--no-wait --no-log); _veg_full.txt is byte-identical and the header matches the HYBRID_LOG section. The overwritten copies are in hybrid_20261213/_aside/. The B1 finalize now refuses any TAG that does not start with S3B1.
