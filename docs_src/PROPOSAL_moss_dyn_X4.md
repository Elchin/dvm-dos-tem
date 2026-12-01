# PROPOSAL: X4-moss, a calibration candidate with a carbon-coupled moss layer (`moss_dyn` 2)

Status: **proposal only. Nothing in this file was run, and no code was written for it.** Written 2026-12-01 (America/New_York) as MOSSPROP of section 75 in `WORK_NOTES_hg_t2.md`. Branch `feat/hg-nextract`, local only. **X3 fl0.03 stays the CMT06 record.** X4-moss would live on its own future branch and is adopted, if ever, only through the Calibration expert and Elchin.

Evidence base: section 75 MOSSTGT (quotes and sources in `docs_src/nextract/moss75/QUOTES_moss75.md`, figure 143), section 75 M1RND (figure 142), sections 72-74.

## 0. What changed since the section 74 scoping

1. **The moss target is now a biomass problem, and by biomass the model may already be in range** (section 75 MOSSTGT). Model moss PFT C is 17-21 gC m-2 at the CMT06 eq end. Harvested live green moss on wet sedge near Toolik is 0-12 g DM m-2 (about 0-5 gC m-2; Shaver et al. 1998, search excerpt, not verified in the original); Sag River wet sedge is 140 g DM m-2 (about 63 gC m-2). Moist acidic tussock harvests are 111-229 g DM m-2 (50-103 gC m-2, Riedel et al. 2005, verified). The thickness records (2.0 +- 1.0 cm at Imnavait WET, 2.5 +- 1.1 cm at Imnavait MAT) need 126-337 gC m-2 at literature live-moss bulk densities (14-30 kg m-3). **Biomass and thickness disagree for wet sedge by about 2x (Sag River) to more than 20x (Toolik Inlet / Outlet).** Which one defines the target is decision D1.
2. **The 112.5 gC m-2 cm-1 conversion is a parameter already.** `model_settings.moss_bulkden` (default 25 kg m-3) and `moss_cfrac` (default 0.45), parsed and range-checked in `include/MossDyn.h` (lines 35-36, 146, 158-159), documented in `docs/moss_dyn_worknotes.md`. **No code change is needed**; the default-off conversion-parameter change in the steering is not required.
3. **M1RND** (section 75): the 3.1e-3 g N mode-1 residual is float32 round-off. The accumulator reproduces it to 99.5 %. So mode 1 can be the base candidate, with its cost stated in section 1.

## 1. Code freeze (prerequisites), with status

Candidate code = the X3 record commit plus the items below. Suggested base: commit `4721b0be` (section 73, the last commit before any ROOTTF code; confirm with a `src/` diff at freeze).

| item | status now | action at freeze |
|---|---|---|
| `layer_n_remap_fix` | in the code and used by every arm since section 62 (config `layer_n_remap_fix 1`) | record as part of the frozen config; no code change |
| mode 1 (`nimmob_thawshare` 1) | **pending M1RND -> now confirmed as round-off (99.5 %)**; INITM eq 1000 yr: observed residual +3.125e-3 g N, -sum(err) +3.110e-3, leftover 1.5e-5 g | base candidate. **Cost (Calibration expert's figure, not re-derived here):** L1-5 net min 0.204 with mode 1 vs 0.42-0.43 (annual Aug-Aug buried-bag O-horizon, Shaver 2014 Tab 5.2). The remaining gap is structural: (1) the buried-bag quantity definition, (2) the phi_max x labile uptake partition, (3) moss uptake. Not fixable by moss calibration alone. |
| `RoundDiag` (M1RND diagnostic) | default-off, bit-identical when off (27 files / 175 variables), 5 unit cases | optional; carry as a diagnostic, it adds no state. Patched into wt source in section 75 (syntax-checked only, not built or run there) |
| ROOTTF (`roottf_access`) | **insensitive** (section 74): gate open in 12 of 240 months at the pool layer, pool 1.98 -> 1.17 g not cleared, net min +2 %, thermal drift <= 0.031 K | **archived on its section 74 commit `b698f43c` as a documented null result; not carried into the candidate.** It could pair with a future vertical AVLN transport item (a different proposal) |

## 2. Identity and regression checks (before any fit)

- **I1**: with `moss_dyn` 0, the freeze binary against the record binary: all variables bit-identical in 4 stage folders (pr / eq / sp / tr, the section 74 ROOTTF method, `ident.py` / `cmpnc3.py`).
- **I2**: `moss_dyn` 2 at the present CMT06 parameters: C closure at float round-off (the moss work notes gave max |r| 7.3e-4 gC m-2 month-1; gate 1e-3) and N budget residual over the eq at most 0.01 g N m-2 per 1000 yr (about 3x the M1RND leftover scale, which is 0.003 g).
- **I3**: wt unit suite unchanged (659 cases, the known 8 failed assertions, same list).
- **I4**: vascular parameter files md5-identical to X3 (the vascular freeze below).
Cost: about 0.05-0.1 core-h of runs (one short pr/eq/sp/tr per check) plus a compile of about 0.04 core-h (full rebuild of 45 objects) not counted by the ledger convention. Confidence: medium.

## 3. Stage A0: moss fit to the verified targets (vascular frozen)

**Principle (Calibration expert):** build standing moss biomass through **longer residence time, not higher productivity.** Moss already takes about 73 % of inorganic uptake (0.242 of 0.333 g N m-2 yr-1; lichen + feather moss + Sphagnum, section 63) and the `moss_x2` gate fails (7.2 / 3.6 / 8.5, lichen / feather / Sphagnum, INITA). Moss GPP / NPP stays near current.

**Targets (decision D1 chooses the primary):**
- Biomass (primary, per steering). Live green moss only (Riedel 2005 clipped "at the base of the green layer"; Bret-Harte 2008 "green portions only"; Hobbie and Chapin 1998 "green moss or moss with structural integrity"). Wet sedge range 5-63 gC m-2 (Toolik Inlet to Sag River); MAT 50-103 gC m-2. **Model 17-21 gC m-2 is already inside the wet sedge range.**
- Turnover (new, from Hobbie and Chapin 1998 via Shaver 2014): production:biomass 0.17 yr-1 (control), 0.10 (warmed) for *Hylocomium*, a residence time of about 6-10 yr. Model: Sphagnum C 2.9-6.9 over NPP 2.6-3.2 (target 3.0) gives about 1-2.7 yr (feather moss and lichen NPP are not in the existing outputs: a per-PFT NPP output or a short diagnostic run is needed first).
- Thickness (second check only): 2.0 +- 1.0 cm (Imnavait WET, a *Sphagnum* tundra), 2.5 +- 1.1 cm (Imnavait MAT). Whether it is live-only is **not** verified. At the default conversion, 20 gC m-2 gives 0.18 cm; 2 cm would need 225 gC m-2.

**Parameters (in this order, each only if the previous leaves a mismatch):**
1. moss PFT `cfall(0)` (leaf carbon fall, `cmt_calparbgc.txt` CMT06 block, line 239; moss PFTs use only index 0): lichen 0.2028, feather moss 0.0392, Sphagnum 0.0854. Lowering it lengthens residence -> more standing C at the same NPP. (Whether the unit is per year or per month, and how it maps to the realised C / NPP, is to be confirmed at freeze; **the numbers do not reconcile at face value**: Sphagnum 0.085 yr-1 would be a 12-yr residence, but 2.9-6.9 gC over NPP 2.6-3.2 gives 1-2.7 yr. This is why decision D6, a per-PFT moss NPP and turnover diagnostic, comes first.)
2. moss `kra` (-8.06e-5, shared) and `krb(0)` (lichen -0.394, feather -0.943, Sphagnum -0.161; lines 245-246), the respiration terms, to keep NPP near current while the pool grows;
3. `cmax` (lichen 16, feather 124, Sphagnum 132; line 237) only if needed (it moves productivity, the thing the steering wants to avoid).
Bounds (starting values; confirm at freeze): each parameter within 0.5x-2x of the CMT06 value, all moss PFTs (lichen, feather moss, Sphagnum) varied separately and the effect on moss NPP checked to stay within +-10 %. Vascular PFT parameters: frozen (md5, I4).

**Conversion:** keep `moss_bulkden` 25 kg m-3 and `moss_cfrac` 0.45 unless A0 shows a mismatch between the biomass and thickness targets that residence time cannot close. Then the **config-only** choice is `moss_bulkden` (live feather moss 14 +- 0.2 kg m-3, Wilmore 2001; Sphagnum surface 18-30 kg m-3, McCarter and Price 2014). **Warning:** matching 2 cm with 20 gC m-2 needs about 2 kg m-3, below any measured live-moss value; do not use the conversion to hide a mass mismatch.

**A0 gates:**
- G-A0-1 moss C in the chosen biomass band at the end of eq and its 100-yr drift <= 1 %;
- G-A0-2 moss NPP within +-10 % of the X3 value (per PFT), moss share of inorganic uptake not above 73 %, moss tissue C:N not worse than X3 (the `moss_x2` ratios must not rise above 7.2 / 3.6 / 8.5);
- G-A0-3 moss thickness drift: |d(eq end) - d(eq - 100 yr)| <= 0.1 cm;
- G-A0-4 moss turnover (C / NPP) in 4-10 yr (field 6-10 yr from 0.17 / 0.10 yr-1; band is mine, decision D1 also covers it);
- G-A0-5 vascular parameters unchanged (I4); C closure (I2) re-checked on the final arm.

**Cost:** 0.15-0.35 core-h. Moss C equilibrates in decades, so arms are a short pr + eq (300 yr, about 0.02 core-h each), 8-15 arms plus one confirming full arm (about 0.05). Confidence: low-medium. If decision D1 picks biomass and the model is already in band, A0 shrinks to the turnover check (about 0.1).

## 4. Stage A: full thermal (not before A0 is accepted)

Order is fixed: **(1) n-factors to the T5 target (summer and winter), never to thaw depth;** (2) thaw depth and deep T; (3) moisture; (4) recheck the about 12 cm deep thaw bias (model usual thaw front about 12 cm deeper than observed wet sedge; pulse years 0.72-0.88 m against observed 0.56 +- 0.06 m, section 70). Needs tr 1901+ per arm.

**Direction risk (low confidence):** moss thickness under mode 2 at the present moss C is 0.15-0.19 cm against the fixed 1 cm today. Less insulation points to a deeper thaw, the same sign as the 12 cm bias. This is untested; test it first on one arm (I2 run, thermal outputs) before spending Stage A.

**Gates:** T5 (summer / winter) and thaw depth inside the Stage A uncertainty band, or within about 5 cm of the X3 record for thaw depth (decision D5); no normal-year thaw below 0.66 m; deep T not worse than X3.

**Cost:** 1.5-2.5 core-h (low confidence; tr runs dominate, ledger unit 0.049-0.052 per full arm, 8-arm grid 0.517, TOOLIK_C 0.766; the original X3 effort is not in this ledger).

## 5. Stage B: C/N rescore (at most one iteration)

Full C and N rescore as in sections 72-74: NPP, VEGC, net min (with the mode 1 cost of section 1), ORGN slope, C:N and the layer gate (no soil layer-count switch in the last 100 eq yr), `moss_x2`. New gates: **moss-thickness drift** (A0 -> after A -> after B within 0.1 cm), and the **thermal tolerance gate** (T5 and thaw depth within the Stage A band or about 5 cm of the A result). If a gate fails, one A0-A-B iteration, then stop and report.

**Cost:** 0.5-1.0 core-h one pass (+50 % for the iteration). Confidence: low.

## 6. Cost summary and staging

| stage | core-h | confidence |
|---|---|---|
| freeze + identity (section 2) | 0.05-0.1 | medium |
| A0 | 0.15-0.35 | low-medium |
| **freeze + A0** | **about 0.3-0.5 (the number to approve first)** | |
| A | 1.5-2.5 | low |
| B | 0.5-1.0 (+50 % iteration) | low |
| total | about 2.5-4, up to 5-6 with the iteration | low |

**Staging:** approve only freeze + A0 (about 0.3-0.5 core-h) after the target is verified, and decide A and B after A0.

## 7. Risks

- R1 targets conflict (biomass vs thickness), and the two best biomass records (Arctic LTER EDI packages, plant-biomass harvest) are behind a login; the Shaver 1998 wet sedge numbers are an excerpt, not verified.
- R2 harvest methods differ (Walker 2002 excluded the Toolik moss harvest for "major discrepancies"; green-only vs structural-integrity definitions).
- R3 mode 1 costs net min (0.204 vs 0.42-0.43); a moss calibration cannot repair it.
- R4 moss at 73 % of inorganic uptake: any moss change moves the N budget and `moss_x2`.
- R5 thinner moss than today under mode 2 (thermal direction, untested).
- R6 the moss turnover target rests on one species (*Hylocomium*) at a tussock site.
- R7 a thickness-driven fit would push `moss_bulkden` out of the measured range.

## 8. Decisions for Elchin

- **D1** Primary moss target: biomass (live green, which source and band: Toolik wet sedge 5-63 gC m-2, or the MAT 50-103) or thickness (2 cm, *Sphagnum*, live-only unverified)? And is the turnover band 4-10 yr acceptable?
- **D2** Approve freeze + A0 only (about 0.3-0.5 core-h), and defer A and B to after A0?
- **D3** Mode 1 as the base candidate, accepting the net min cost of section 1?
- **D4** Keep `moss_bulkden` 25 / `moss_cfrac` 0.45 (config keys, no code), or allow `moss_bulkden` 14-30 only if A0 shows a mismatch?
- **D5** Thermal tolerance: Stage A uncertainty band or 5 cm?
- **D6** Allow a short per-PFT moss NPP diagnostic (about 0.02 core-h) before A0?
- **D7** Can someone with a login download the Arctic LTER harvest packages (knb-lter-arc.1381 wet sedge 1994, .1390 MAT 2000, and the MAT81 summaries)? They are the proper biomass target source.
- **D8** Branch name and base commit for X4-moss (suggested `4721b0be`).

Nothing is adopted. X3 fl0.03 remains the record.
