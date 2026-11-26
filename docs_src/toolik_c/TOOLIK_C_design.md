# Toolik carbon recalibration for the Hg model: design draft (TOOLIK_C)

2026-11-26, TEM-dev. **Design only: no runs, builds, parameter edits or commits were made for this note (0 core-h).** The
numbers come from read-only post-processing of existing outputs (script `~/tem-dev/hg_t2/src/fconn/tc_rh.py`, result
`~/tem-dev/hg_t2/an2/toolik_c/tc_rh.json`; box copy `/workspace/hg/toolik_c/tc_rh.py`), from parameter files, and from
the Calibration-expert's notes in `~/cal-cmt06` (read only).

> **Approval note.** Every option below except C0 changes calibrated carbon parameters of CMT06 (or the way the Hg
> Toolik sites are spun up). That is physics- and production-adjacent: the CMT06 set X3 fl0.03 was chosen by Elchin on
> 2026-11-20 ("Keep X3 fl0.03 as the calibration"). Nothing here may run before Elchin approves a choice set and a core-h
> cap. Repo `parameters/` is never edited; ~/cal-cmt06 stays read-only.

## 1. The problem

The Toolik Hg sites (proxy and fen drivers, CMT06 wet sedge) have far less soil decomposition than TVC and HPC. That
caps Toolik DOC production and DOC export, and it is the root cause behind the Toolik misses that are report-only today.

| T3K run, mean of the last 30 yr | TVC (CMT51) | HPC (CMT01) | Toolik proxy (CMT06) | Toolik fen (CMT06) |
|---|---|---|---|---|
| Organic-layer RH, g C/m²/yr (WORK_NOTES 19.3) | 197 | 180 | **29** | (same setup) |
| RHSOM total | 220 | 178 | **54** | 53 |
| GPP | 513 | 303 | **78** | 79 |
| NPP | 203 | 190 | **38** | 38 |
| VEGC, g C/m² | 296 | 1895 | 47 | 47 |
| SHLWC / DEEPC / MINEC, kg C/m² | 4.5 / 6.0 / 48.7 | 1.3 / 14.6 / 20.3 | 3.5 / 7.5 / **106.1** | 3.4 / 7.5 / 106.0 |
| JJA organic-layer T, °C | 6.1 | 3.1 | 3.4 | 3.3 |
| Months with a thawed organic layer | 5.3 | 5.6 | **3.9** | 3.9 |
| ALD, m | 0.71 | 0.77 | 0.69 | 0.67 |
| DOC export (HG_DOCEXP), g C/m²/yr (band 1–5) | 2.04 | 2.49 | **0.61** | 0.61 |

Scored and report-only Hg items at Toolik under T3K (WORK_NOTES 22–23, 25):
- Report-only: Ro 1.058 (band 0.29–0.41), Hg:DOC 0.86 ng/mg (0.2–0.45), net Hg(0) 5.00 (5.8–7.2), winter share 0.48,
  May–Jun share.
- Scored: Rm (Toolik), dissolved export (Toolik), Toolik uptake, and the fen MeHg primaries in the 7/7 set.

## 2. Why Toolik RH is low: what drives it

### 2.1 Productivity, the main cause
At quasi-steady state, soil RH is close to litter input, which is close to NPP. Toolik RHSOM is 54 against an NPP of 38, so
soil C is falling slowly, by about 16 g C/m²/yr. The low RH is mostly a low-NPP problem:
- **Model.** Toolik NPP is 38 g C/m²/yr against 190–203 at TVC and HPC. GPP is 78. The Calibration-expert's own run
  of the same set gives GPP 88.6 for 1990–2014 (`WORK_NOTES_CMT06_fixAB_recal.md` §9).
- **Target.** The CMT06 targets in `pyddt/src/pyddt/calibration/calibration_targets.py` ("wet sedge tundra") sum to:
  - NPPAll (N-limited) **144.9** g C/m²/yr;
  - GPPAllIgnoringNitrogen 288.7.
- **Calibration-expert plan.** The plan uses a derived N-limited GPP target of 165.1 (`PLAN_joint_thermal_CN.md`).
- **Gap.** So the calibrated state sits at about 26 % of the NPP target and about 54 % of the GPP target.
- **Why it was accepted.** The Calibration-expert's fit was thermal-first: J_T 1.229, with C/N gates "veg_alive" set at
  GPP ≥ 33. The fit hit a sharp local J_T minimum for one-lever C/N steps (R1): every single step raised J_T to 1.35–1.43.
- **Cause.** The low productivity is N lock-up. CMT06 is bistable (vegflip). The final set opened the N cycle:
  - fnloss 0.03;
  - bnf_asym 0.15 g N/m²/yr;
  - micbnup × 0.3.

  But AVLN stays at 0.087 g/m² and the safety net fires about 4,000 times per 1000-yr eq (open questions 1–4 in that note).

### 2.2 Decomposition constants
These are much lower than at the other two sites (run parameter copies; Toolik = X3 fl0.03 values):

| parameter (cmt_calparbgc) | TVC CMT51 | HPC CMT01 | Toolik CMT06 (run copy) | Toolik / TVC |
|---|---|---|---|---|
| kdcrawc | 0.648 | 0.201 | 0.0586 | 0.09 |
| kdcsoma | 0.130 | 0.097 | 0.0181 | 0.14 |
| kdcsompr | 0.029 | 0.0439 | 0.00087 (repo × 10) | 0.03 |
| kdcsomcr | 1e-6 | 7.1e-5 | 1.3e-6 | 1.3 |
| micbnup | 0.751 | 1.168 | 2.99 (repo × 0.3) | 4.0 |

With low k and low litter input, the C sits in the slow pools. MINEC is 106 kg C/m² against the CMT06 target of 44.3.
Raising k alone would not raise RH for long: it would drain SOC until RH fell back to the litter input. At most it would
lift RH transiently, and, through the N it frees, NPP.

### 2.3 Cold and short thaw season (secondary)
- The organic layers are thawed for 3.9 months, against 5.3–5.6 at TVC and HPC.
- JJA organic-layer T is 3.4 °C, against TVC's 6.1 (HPC 3.1).
- The relevant parameters are bgcsoil rhq10 2.0, rhmoistfrozen 0.197 and moistopt 0.8.
- The model ALD (0.69 m) is already deeper than CALM U12A (0.489 ± 0.055 m, 1995–2015, from `~/cal-cmt06/obs_toolik`).
  The Calibration-expert's rule is to tune thermal to near-surface soil T only, never to ALD. The thermal side should
  therefore not be touched here.

### 2.4 Restarts and inputs
- **Restart.** The Hg Toolik sites spin from a copy of `toolik_{proxy,ch4}_k2/restart_in/restart-sp.nc`, which is the
  R0_X3_fl03 state. They run sp 15 and then tr 75. A different C/N parameter set needs a new pr + eq spin-up.
  - Because of the bistability, the start state matters.
  - T3 P3 showed a fresh spin-up of the k2 cell lands close to the k2-restart path (WORK_NOTES 27).
- **Inputs.** The inputs (`~/cal-cmt06/j4/inputs/toolik06`) are the CRU-TS40 / CCSM4 RCP8.5 Toolik demo set, with the
  kit's single-cell run-mask and vegetation (CMT06).
  - The forcing August is about +2.9 °C warmer than the station (HANDOFF caveat).
  - The obs sites are moist acidic tussock, while CMT06 is wet sedge. Wet-sedge LTER data need an EDI login and were
    skipped.
- **No input or production change is proposed.**

### 2.5 Is Toolik RH of 190 even right?
No. TVC and HPC are not a target for a wet sedge fen:
- Wet sedge soils can consume DOC instead of producing it. Judd & Kling 2002 measured −0.4 µg C/g soil/day in wet sedge
  mesocosms without flushing, against 8.3 (tussock) and 32.7 (inter-tussock).
- A realistic goal is NPP near the CMT06 target, and with it an organic RH of roughly 80–130 g C/m²/yr. That figure is
  inferred from the NPP target and the current organic/total RH split; it is not a measured number.

## 3. Observations that constrain Toolik C (all verified; DOIs resolve, checked via Crossref / OpenAlex / publisher pages 2026-11-26)

| source | what it constrains | number used |
|---|---|---|
| Shaver & Chapin 1991, Ecol. Monogr. 61:1–31, https://doi.org/10.2307/1942997 | vascular NPP and biomass at four Toolik vegetation types, wet sedge included | vascular NPP 32–305 g/m²/yr across the four (roots excluded); per-type values are in the full text, not checked here |
| Euskirchen et al. 2012, Ecosphere 3:1–19, https://doi.org/10.1890/ES11-00202.1 | eddy-covariance NEE at Imnavait Creek (heath, tussock, wet sedge; about 10 km from Toolik), Sep 2007–May 2011 | June–August uptake about 51–95 g C/m²; all three were net annual CO2 sources over the record (cold-season loss) |
| Euskirchen et al. 2017 (online 2016), Ecosystems 20:960–974, https://doi.org/10.1007/s10021-016-0085-9 | long-term CO2 loss, wet sedge and heath | wet sedge lost the most CO2 (warm autumns 2013–2015); losses about 4.1 % of active-layer soil C 2008–2015 |
| Michaelson, Ping & Kimble 1996, Arct. Alp. Res. 28:414–424, https://doi.org/10.1080/00040851.1996.12003194 | soil C stocks, Kuparuk basin | foothills average 44 kg C/m³ (to 1 m); stores increase downslope; Cf, Oa and Bg/Oa horizons hold 15 / 13 / 13 kg C/m² on average |
| Mack et al. 2004, Nature 431:440–443, https://doi.org/10.1038/nature02887 | N limitation of Toolik tussock tundra | fertilization doubled aboveground production; net ecosystem loss of almost 2,000 g C/m² over 20 yr |
| Judd & Kling 2002, Biogeochemistry 60:213–234, https://doi.org/10.1023/A:1020371412061 | DOC production by vegetation type | no-flush DOC production 8.3 / 32.7 / −0.4 µg C/g soil/day (tussock / inter-tussock / wet sedge) |
| Michaelson et al. 1998, JGR 103:28939, https://doi.org/10.1029/98JD02650 | DOC concentrations, thaw to stream | 116 (thaw leachate) → 20 (soil water) → 12 (streams) → 10 mg/L (Toolik Lake inlet) |
| McClelland et al. 2007, JGR-B, https://doi.org/10.1029/2006JG000371 | upper Kuparuk DOC export | annual DOC export fell by about half 1991–2001, mostly in May (discharge) |
| Townsend-Small et al. 2010, Biogeochemistry, https://doi.org/10.1007/s10533-010-9451-4 | freshet share | initial snowmelt ≥ 35 % of upper Kuparuk DOC export (as in the DOC design) |
| CMT06 targets (`calibration_targets.py`) | model targets | NPPAll 144.9; GPP (no N limit) 288.7; SHLWC 3358, DEEPC 8401, MINEC 44252 g C/m²; VegC (leaf + stem + root) 276.0 |

Two gaps remain:
- **No wet-sedge soil-respiration number was verified.** The LTER wet-sedge data are behind the EDI login.
- **Imnavait is not Toolik.** The Euskirchen numbers are NEE, not RH.

The C constraints for a recalibration are therefore NPP / GPP (targets and the Shaver & Chapin range), the soil C stocks
(targets and Michaelson 1996), the sign of the annual NEE (Euskirchen), and the DOC bands already used.

## 4. What could be recalibrated without editing parameters/ in place

All changes would live in **new copies**:
- a new parameter dir per set under `~/tem-dev/hg_t2/params_tc/<set>/`, made by a mkparams-style script that copies
  `toolik_ch4_k2/params`, asserts the target does not exist, and records every edit in a JSON record. This is the pattern
  of the Calibration-expert's `mkparams.py`; that script is not touched, only copied;
- model_settings overlays in the Hg site configs (for example `bnf_asym`, `fnloss` is a parameter);
- new spin-up dirs.

The k2 sites, `~/cal-cmt06` and repo `parameters/` are not modified.

| lever | file / key | effect | risk |
|---|---|---|---|
| L1 N supply | model_settings `bnf_asym` (0.15 now), bgcsoil `fnloss` (0.03) | raises AVLN, NPP and litter, hence RH; Mack 2004 supports N limitation | bistability; N drift gate |
| L2 Microbial N demand | calparbgc `micbnup` (2.99) | lower micbnup frees N for plants | Calibration-expert R1: ×0.5 gave J_comb 1.94 (vs 1.883) |
| L3 Plant capacity | calparbgc `cmax` (sedge 250.6), `nmax` | raises GPP if N allows | R1: sedge cmax ×0.8/1.2 barely moved GPP (N-limited) |
| L4 Decomposition | `kdcrawc`, `kdcsoma`, `kdcsompr` | shifts C to the fast pools and frees N; transient RH | MINEC moves strongly (R1: sompr ×3 gave +35 %) |
| L5 Moisture / frozen response | bgcsoil `rhmoistfrozen`, `moistopt`, `rhq10` | raises shoulder-season RH | interacts with the Hg freeze factors (M3) |
| L6 Thermal | not proposed | — | owned by the Calibration-expert's thermal fit |

## 5. Interaction with the Calibration-expert's work (~/cal-cmt06, read-only)

- The CMT06 calibration of record is **X3 fl0.03** (Elchin, 2026-11-20).
  - Run: `j4/runs/R0_X3_fl03`.
  - Binary: `dvmdostem_v4_43c28e8f`.
  - Scoring: kit v4.6, J_comb 1.8834.
  - j4 ledger: 3.1046 of 4.5 core-h used.
  - Last activity in ~/cal-cmt06: 2026-11-21.
  - Its next steps (rmg review, enthalpy-leak fix, the N questions, ndep_const) each need Elchin's approval.
- **An Hg-side C recalibration would fork CMT06.** The Hg Toolik sites would use a C/N set that differs from the
  calibration of record. That is acceptable only as a clearly labelled Hg sensitivity (overlay sets) unless the
  Calibration-expert adopts it.
- **Scoring.** Any candidate should be scored with the kit v4.6 thermal / C / N gates, so that it cannot silently degrade
  the thermal fit. This means a read-only copy of `obs_score_s1` / `r1_report.py` and the obs in `obs_toolik`. R1 showed
  every C/N step costs J_T.
- **Ownership.** The open N-model questions (BNF into the moss layer, the leaching cap keyed to the drainage zone, safety
  net every year, NETNMIN exactly 0) are probably the real reason CMT06 cannot reach its NPP target. Fixing them is model
  code owned by that thread, not Hg work.
- **Recommendation.** Elchin coordinates. Either the Calibration-expert runs the C step under their kit and ledger, or
  TEM-dev runs an Hg-side sensitivity whose candidates are handed to the Calibration-expert for adoption. No message was
  sent. If Elchin wants one, the parent should draft it.

## 6. Expected effects on Toolik Hg scoring

These are directional and inferred from the model structure; nothing was run.
- **DOC export and concentration.** DOC production = hg_doc_fp × layer decomposition C. Organic RH from 29 to about
  80–130 would raise DOC export from 0.61 to roughly 1.7–2.7 g C/m²/yr, inside the 1–5 band. It would also raise the
  stream DOC concentration (6.0 mg/L now, band 8–20). This scales linearly only if the timing and water stay the same.
- **Hg:DOC (0.86).** Falls with more DOC. Under `hg_t2_doc_hglim` the Hg export is capped at the Hg:C of the layer times
  the DOC flux, so more DOC lifts the cap. Hg:DOC would move toward the 0.2–0.45 band, but a 3–4× DOC increase gives
  roughly 0.25–0.35 only if Hg export stays flat.
- **Ro (1.058).** Ro = dissolved Hg:C over solid Hg:C. More decomposition lowers organic-layer C and raises Hg:C turnover;
  the direction depends on the Kd-DOC coupling (beta 0.6, cref −1, which is site-normalised). Expected to fall but not
  quantifiable without a run.
- **Net Hg(0) (5.00, band 5.8–7.2) and winter share.** Re-emission follows decay (fd); more RH means more Hg(0) re-emission,
  so net uptake falls toward or into the band. The winter share depends on shoulder-season RH.
- **Scored items at risk.**
  - Toolik Rm, dissolved export, uptake.
  - The fen MeHg primaries: MeHg production uses decomposition C as substrate, and k_meth_ch4 (6324) and k_meth_proxy
    (99.97) were fitted with the current low-C state.
  - A C change would likely require a Toolik k_meth refit, a separate approved step. TVC and HPC are unaffected: their
    CMTs and parameters do not change.
- **FCONN.** FCONN F-P1..F-P4 should run after this, because the Toolik export share sets how much the flow path matters.

## 7. Choices (Elchin decides; recommendation in bold)

- **C0 Do nothing** (keep Toolik report-only, document as structural). Option.
- **C1 Who runs it.**
  - (a) Calibration-expert under kit v4.6 / j4.
  - **(b) TEM-dev Hg-side sensitivity on copies, scored with a read-only copy of the kit gates; adoption into CMT06 only
    through the Calibration-expert.**
  - (c) TEM-dev adopts directly (not recommended).
- **C2 Target.**
  - **NPP within ±25 % of the CMT06 target (109–181 g C/m²/yr), with soil C stocks moving toward the targets and the
    annual NEE sign kept.** Organic RH is reported, not targeted.
  - The alternative of matching TVC's 190 is not recommended (§2.5).
- **C3 Levers.**
  - **L1 + L2 first (N supply / microbial demand; Mack 2004 supports N limitation), L3 only if N is no longer limiting.**
  - L4 only as a secondary one-step check.
  - L5 and L6 not in scope.
- **C4 Spin-up.**
  - **Fresh pr 100 + eq 1000 per set (like T3D) on a copied run-mask, plus one run from a copy of the k2 restart-sp for
    the final pick (bistability check).**
  - Originals are never reused.
- **C5 Gates.** **Kit v4.6 hard gates (veg_alive, closure, N drift, water) and J_T ≤ 1.30 (vs 1.229) as a veto; report
  J_comb.**
- **C6 Hg re-scoring.**
  - **Re-run the T3K Hg chain (sp 15 + tr 75, proxy + fen) on each surviving candidate and re-score all 9 bands, the MeHg
    7/7 and the Toolik report-only items.**
  - A k_meth refit only by a separate approval.
- **C7 Promote Toolik items to scored.** **Only after a candidate puts them in band and Elchin agrees.**
- **C8 Model-code questions** (BNF layer, leaching cap, safety net, NETNMIN). **Out of scope; flag to the
  Calibration-expert thread.**

## 8. Phased core-h plan (per-cell cost from T3 P3: pr 100 + eq 1000 about 360 s, sp 15 about 5 s, tr 75 about 47 s, i.e. 0.115 core-h per cell set)

| phase | content | runs | core-h |
|---|---|---|---|
| TC-P0 | this design, offline diagnostics | none | 0 (done) |
| TC-P1 | one-lever screen, fresh spin-up, Hg off for A, then T3K sp + tr proxy driver: bnf_asym ×2, ×4; micbnup ×0.5; fnloss 0.01; kdcsompr ×0.3; control (current set, same path) | 6 sets × 1 cell | 0.70 |
| TC-P2 | 2 combined candidates; fresh + k2-copy start; proxy + fen drivers (fen = sp + tr only from the same eq) | 2 × (2 A + 4 sp/tr) | 0.55 |
| TC-P3 | Hg re-score of the pick (T3K ms; 9 bands, MeHg 7/7, Toolik report-only); k_meth refit only if approved | about 4 Toolik sp/tr | 0.05 |
| contingency | reruns / a timed-out eq | | 0.20 |
| **total** | | | **1.50 (proposed cap)** |

Hard rules for these runs:
- n ≤ 75 per run, ≤ 4 cores, builds -j1/-j2;
- the ledger line is "PHASE TOOLIK_C" with S0 = the total at the phase start;
- no restart file is reused or overwritten;
- no parameters/ edits, no input or production changes;
- the CH4 module stays off at TVC/HPC;
- nothing is pushed.

## 9. Open points
- The 78 vs 88.6 GPP difference between the Hg Toolik tr and the Calibration-expert's 1990–2014 window was not
  resolved. It could be the window, or the Hg binary vs `dvmdostem_v4_43c28e8f`. It should be checked in TC-P1's
  control set.
- The organic-only RH (29) is from WORK_NOTES 19.3 (DOC dumps). RH by layer is not an output in the T3K runs.
- No verified wet-sedge soil-respiration or NPP number for Toolik itself (the per-type Shaver & Chapin 1991 values are
  in the full text; wet-sedge LTER data need a login).
