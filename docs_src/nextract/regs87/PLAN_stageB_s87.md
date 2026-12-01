# PLAN_stageB_s87: Stage B calibration plan for the N cycle (section 87 item 4). Plan only: 0 core-h, no runs, no code

Requested by Elchin (widget t309s2554); Calibration-expert guidance relayed by the parent at 3:27 PM ET is folded in (marked **[CE]**). Built on §86 (locked scoring rule, mode-1 F1 rebuild, A0 results), the §86 literature review, and the earlier N-cycle notes (WORK_NOTES §33, §71-§84; `nloss/sec73.md`). Where a number below was not re-read this session it is marked **(not re-read)** and must be read from its source before the pre-registration is frozen. Nothing here is run, adopted or pushed.

## 0. What the data in hand say (all from this session's output)

| fact | value | source |
|---|---|---|
| F1 mode-1 eq (BNF 0.6, as written), eq y901-1000 | net min L1-5 **0.116** (net_raw 0.056) vs 0.42; gain/NINPUT 0.20; soil C drift -2.02, soil N +0.514 %/100 yr; NPP 124.2; AVLN 0.381 | §86 item 3 |
| the 0.116 vs 0.056 | the whole +0.060 is the per-layer AVLN limiter of immobilisation: 195 layer-months with raw < 0 (raw sum -0.057 -> output +0.003), 101 of them flip to positive; layer 3 (raw -0.019 -> +0.041) and month index 6 (July, raw -0.034 -> +0.026); layer-months with raw > 0 change by +0.00006. Not a budget rescale | §87 extra (fig 171) |
| existing DON loss (A0), 300 yr from the F1 restart | DON 0.043 (sol 0.020) / 0.096 (sol 0.048); AVLN leaching unchanged 0.47-0.48; soil N drift +0.37 / +0.16 (gate passes); soil C unchanged; NPP 124.6 / 122.2; scored net min output 0.100 / 0.092 (no no-DON control run, confounded) | §87 item 1 |
| the net-min target | 0.42 g N m-2 yr-1 = annual (Aug-Aug) buried-bag net N mineralisation of the organic soil, roots excluded, net of immobilisation (tussock 0.42, wet sedge 0.43; field net immobilisation dominates the growing season, net mineralisation mostly winter); depth not given in the open sources | `sec73.md` section 1 (Shaver 2014 Table 5.2, read there) |
| observed N export | Kuparuk River annual export TDN 52, DON 48, PN 4.1 kg km-2 (= 0.052 / 0.048 / 0.004 g N m-2 yr-1), DON/TDN 0.92; interior-Alaska watersheds total N net output 0.04-0.14 g N m-2 yr-1 (DON 0.026-0.033) | §87 addendum (abstract / table excerpts, `LITREV_verify_s87.md`) |
| model loss | NLOST 0.48-0.57 (AVLN leaching 0.47-0.48 + DON), about 10 times the observed export, and inorganic, not organic | §86, §87 |
| convergence | soil C drift needs about 1900-2000 eq yr to reach <= 0.5 (legacy F1SPIN: 0.497 at yr 1711-1810, WORK_NOTES §84; SPINCONV tau 576-681 yr, §81-§82 notes; mode-1 F1 at eq y901-1000 -2.02, then -1.71, -1.43, -1.22 over the three 100-yr windows of the A0 continuations: a ratio of 0.60 per 300 yr, tau about 590 yr) | §84, §86, §87 |
| speed | 0.21 s per eq year (1 core): pr100 + eq1000 = 230.65 s = 0.064 core-h; pr100 + eq2000 about 0.123 core-h | §86 |

## 1. Pre-registered targets (fixed before any Stage B run; changing one needs Elchin)

Scoring rule unchanged (locked in §86): `n_rescale_mode` 1 runs score the model output with net_raw beside it; legacy runs net_raw with post beside; L1-5, annual, last 100 yr of a run whose gate passes L1.

| # | target | pass band | status |
|---|---|---|---|
| T1 | net N mineralisation L1-5, annual | **0.42**; pass 0.38-0.46 (the §73 score threshold >= 0.38 and the field values 0.42/0.43); acceptable band 0.3-0.9 (§73) | fixed |
| T2 | total N input (BNF + deposition) | **0.10-0.20 g N m-2 yr-1** [CE]; the observed TDN export 0.04-0.14 supports the range | fixed [CE] |
| T3 | N export | **DON-dominated, DON/TDN >= 0.9** (Kuparuk 0.92, abstract); total export <= input within the drift band; "once verified": verified at abstract level only, full text not read | fixed [CE], verification partial |
| T4 | NPP and GPP | unchanged from the X3 calibration targets [CE]: NPP target 144.9 (band 109-181), GPP target 165.1 (WORK_NOTES §29.3 / §33; the GPP band is **not re-read**, take it from the record before the first run); "unchanged" is read as: no worse than the F1 reference (NPP 124.2) and inside the NPP band | fixed, GPP band pending |
| T5 | AVLN at matched depth | **Define first (decision D-B1):** proposal = AVLN summed over the same O-horizon layers as T1 (il < 5), in g N m-2 and per m3 of soil, compared with KCl-extractable NH4 + NO3 of the O horizon at Toolik. **No verified field value is in hand yet**; F1 reference 0.381 g N m-2 (whole column) | definition pending |
| T6 | soil C and N | soil N drift <= 0.5 %/100 yr and soil C drift <= 0.5 %/100 yr **on converged runs only** (see section 5); pools against the §29.3 targets SHLWC 3358, DEEPC 8401, MINEC 44252 g C m-2 (reported, not a pass / fail gate); layer-mean C:N bands [CE]: deep / mineral 20-35 (centre 24.6), shallow organic 30-50, fibric higher | fixed [CE] |
| T7 | winter CO2 (RECO) | only when `winter_nmin` is on (B5): within the observed winter-flux bracket (§82: rhmoistfrozen 0.02-0.45 from the Natali / ABCFlux data, Pedron-based 0.16-0.24) **(not re-read; read before use)** | fixed when B5 starts |

Hard gates [CE] (a failing run is not ranked): closure (|mean res| <= 1e-4, max |res| <= 1e-3 g N m-2 yr-1, gate85 definition), N residual (restart N = yearly N), L1 layer count, soil C drift <= 0.5 on converged runs only, and **no T5 / ALD change beyond the REVIEW band** (bands from the §80 R6 table, WORK_NOTES line 6744: pass <= 0.1 K and 2 cm, REVIEW 0.1-0.5 K and 2-5 cm, fail beyond; X3 reference JJA T5 4.35 C, ALD 0.560 m; the N levers do not change the thermal solver, so this gate is a check that nothing else moved).

Ranking rule (written now so the answer cannot steer it): among runs that pass the hard gates, rank by |T1 - 0.42|; ties and near-ties (within 0.03) by the number of T2-T7 constraints met; no run is chosen on the sum of several metrics.

## 2. Levers, ranges and the structure of the search

All changes are on copies (params / norg / config copies; no in-place edits). Each lever is a default-as-written value times a factor or a stated absolute range. "Verified" means the range comes from a source opened in this or an earlier recorded session.

| block | levers | range | key / file | note |
|---|---|---|---|---|
| **B1** | total N input and the AVLN leaching factor | `bnf_asym` **0.10-0.25** [CE] (written 0.6) paired with a factor **0.1-1, log-uniform** on `fnloss` [CE] (written 0.01, so 0.001-0.01) | model_settings `bnf_asym`, `fnloss` | mass-balance ridge (arithmetic): with gain ~ 0, leaching = input, and leaching = 0.48 x factor x (AVLN / 0.38); holding AVLN at the reference needs factor about input / 0.48 = 0.2-0.5. A plain log-uniform LHS spends many samples far from that ridge; proposal (D-B2): sample (input, factor) with the second coordinate = factor / (input / 0.48) in [0.3, 3] |
| **B2** | substrate C:N and initial soil N | deep / mineral C:N 20-35 (centre 24.6), shallow organic 30-50, fibric higher [CE]; start C:N via `initsoln` (INITA: 2206 -> 7600 gave start C:N 24.3, net min 0.19 -> 0.40 O horizon (sec73 values), ORGN slope 0.130 -> 0.071, a stranded unrooted AVLN pool 3.5 g) and `nmincnsoil` (§33 tested 40) | cmt_bgcsoil `initsoln`, `nmincnsoil` | `initsoln` is an **initial condition**: a continuation screen cannot test it; see section 3 |
| **B3** | microbial immobilisation | `micbnup` x **0.5-2** and `kn2` x **0.5-2**, log-uniform [CE] | cmt_calparbgc `micbnup`; `kn2` (0.0042, equal to `knuptake`, recovered in §73) | WORK_NOTES §33 (Toolik proxy tr, BNF 0.15): micbnup x0.7 raised NETNMIN 0.028 -> 0.037 (+32 %) but NPP only +4.3 % (39.1 -> 40.8); the largest lever effect was +35 % on net min, +0.01 g N m-2 yr-1 absolute. **Caution:** the §29.3 P1 screen put micbnup x0.5 in a non-steady state after eq1000 (AVLN 77 g N m-2, N drift -24 %/c), so the low end of the range needs an AVLN blow-up guard (reject a screen sample whose AVLN exceeds 3 x the control). §87 breakdown: the limiter hot spot (layer 3, July) is where B3 acts |
| **B4** | organic-N uptake share | **range from verified studies only**: none opened yet, so **unset**; step 0 (0 core-h) = literature check before the block (candidates not yet opened: tundra amino-acid uptake studies) | norg file `cmt_norg.txt`, `n_org_uptake` 1 | scored on NPP and AVLN [CE] |
| **B5** | frozen-season rate and winter N | `rhmoistfrozen` **0.10-0.25** [CE] (written 0.197) with `winter_nmin` 2 and `rh_frozen_mode` 1 [CE] (requires `thawfrac_decomp` 1), possibly jointly with B3 | model_settings `winter_nmin`, `rh_frozen_mode`, `rhmoistfrozen_override`; param `rhmoistfrozen` | §83: v1 winter net about +0.004 per Jan-Apr in the smoke (illustration +0.04 to +0.10 not reproduced); needs full eq rebuilds; scored only after one |

Mode 1 (`n_rescale_mode` 1) is on in all blocks (the locked rule scores its output). **Mode 1 and `winter_nmin` pairing:** the §87 breakdown shows mode 1 changes only layer-months that are net immobilising (195 per 100 yr, one hot spot). `winter_nmin` 2 adds frozen-season gross mineralisation above the permafrost table (`rh_frozen_mode` 1 restricts the C rate to the same layers), i.e. in months where mode 1 has no immobilisation to cut, so the two act on different months; the open question is the frozen immobilisation fraction (§82 key uncertainty). Pair them only in B5 and keep the mode-1-only control of the previous block for comparison.

DON: the A0 result (existing `n_don_leach`, sol 0.020-0.048 gives DON 0.04-0.10) shows an ORGN sink that passes the soil-N gate. [CE]: the loss problem is inflated DIN leaching together with BNF, not missing DON. B1 therefore starts with `n_don_leach` 0; DON enters only as a follow-up arm of the winning B1 point to meet T3 (DON/TDN >= 0.9) (decision D-B3). DOC counterpart: not coded (see §87 section 1).

## 3. Search design per block [CE]

1. **Block order, each block starting from the previous block's best confirmed restart**: B1 -> B2 -> B3 -> B4 -> B5.
2. **Screen:** Latin hypercube of **20-30** points per block (25 costed), each a continuation from a **common restart** (a copy of the previous block's best end-of-eq restart; `TEM_EQ_FROM_RESTART`), 60 yr, scored on **deltas** of fast metrics against a no-change control continuation of the same length (net min L1-5 with the limiter breakdown, AVLN, NPP, NINPUT, NLOST, DON share, layer-count and closure). 60 yr is long enough for AVLN, net min and NPP; **it is not long enough for ORGN or soil C**, so the screen ranks and discards but never passes the soil C gate.
3. **Confirm:** the top **3** per block get a full eq run of **2000+ yr** (pr100 + eq2000, from scratch with the new settings, or the Newton hybrid if Elchin approves it: not costed, the method is not defined here) and are scored under the locked rule with the full gate block.
4. **B2 caveat:** `initsoln` cannot be screened by continuation. Proposal (D-B4): screen B2's C:N by editing the ORGN of a **copy** of the common restart per layer type to the sampled C:N (this adds or removes N from nowhere, so the screen is only a fast-response ranking), validate with one fresh build for the centre point, and confirm the top 3 as fresh builds with `initsoln` set. Per-layer-type C:N is not a direct input of the current code (a single `initsoln` distributes N by C); getting different C:N per type needs either `nmincnsoil`-type parameters or a code change (D-B5).
5. Each screen sample writes its parameters and metrics to a JSON line; the LHS seed and the control are recorded before the run; no sample is dropped after seeing its result.

## 4. Cost (measured speed 0.21 s per eq year, 1 core; prep + analysis about 2 s per run)

| block | screen (25 x 60 yr) | confirm (3 x pr100 + eq2000) | extra | block total |
|---|---|---|---|---|
| B1 | 0.101 | 0.375 | one no-change control 0.004 | **0.48** |
| B2 | 0.101 | 0.375 | one fresh-build validation 0.125 | **0.60** |
| B3 | 0.101 | 0.375 | control 0.004 | **0.48** |
| B4 | 0.101 | 0.375 | literature step 0 (0 core-h) | **0.48** |
| B5 | 0.101 (5-D joint with B3: 30 x 60 yr = 0.121) | 0.375 | control 0.004 | **0.48-0.50** |
| total | 0.505 | 1.875 | 0.14 | **about 2.5 core-h** |

Per-run figures: screen sample 60 yr x 0.21 + 2 s = 14.6 s = 0.0041 core-h; confirm run pr100 + eq2000 = 441 s = 0.123 + 0.002 = 0.125 core-h. Wall clock with 4 cores: the confirm triplets run in parallel (about 7.5 min each), the screens in 4 lanes (about 1.5 min per block). The A0 DON arms are not part of this budget. If the Newton hybrid is approved the confirm cost would fall; if each block's confirm used only 1 run instead of 3 the total would be about 1.1 core-h.

## 5. Soil C gate handling [CE: only on converged runs]

1. Screens never claim the soil C gate. They report the 60-yr slope as a diagnostic only.
2. A confirm run is declared converged when the last two 100-yr windows both have |soil C drift| <= 0.5 and |soil N drift| <= 0.5 and gain/NINPUT <= 0.05. At the measured tau (576-681 yr, §81) and the starting drift of about -2 at eq 1000, that needs about 860 more years, so **2000 yr is the minimum**, 2500 yr if the new settings start further from equilibrium (B2 initial conditions do).
3. A run that passes everything except C because it is not yet converged is reported as "unconverged" with its exponential-fit extrapolation (drift per window, tau, predicted year of passing), never as a pass; the extrapolation is labelled an estimate.
4. Soil C drift is not a ranking metric; it is a hard gate for the final selection only.

## 6. Order of work if Elchin approves, and decisions

0. 0 core-h before any run: freeze the numbers marked (not re-read) (GPP band, winter RECO bracket), define T5 (D-B1), choose the LHS seed and write the screen scripts.
1. B1 first (it changes the equilibrium level the others depend on); then B2; B3 and B5 can be run jointly if the screens show them acting on different months (section 2).
2. Stop after each block and report: pass table, ranked screen, the 3 confirms, core-h, and whether the block moved T1 toward 0.42. No block is adopted; nothing is pushed.

Decisions for Elchin: **D-B1** the AVLN definition and its field source; **D-B2** the B1 sampling (plain log-uniform vs ridge-aware); **D-B3** DON as a follow-up arm; **D-B4** restart-edit screen for B2 (and its validation build, 0.125); **D-B5** a code change for per-layer-type start C:N; **D-B6** the Newton hybrid; **D-B7** convergence length (2000 vs 2500 yr); **D-B8** whether a no-DON control continuation of A0 (0.018 core-h) should be run to separate the DON effect on net min from the time trend.
