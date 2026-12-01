# §89: moss-layer AVLN diagnosis, gaseous-N-loss literature plan, 2000-yr no-change B1 control

Status: everything below is PROVISIONAL for Elchin. Local only, not adopted, not pushed. No physics, input, parameter or production change; `parameters/` untouched; nothing in `src/` or `include/` changed. B2 stays on hold.
Calibration-expert guidance on §88 (relayed) is folded in: candidate causes tested in the order (i) (ii) (iii), AVLN target on organic layers only, denitrification default-off and flux-constrained, sources verified.
Core-h: item 3 run + its scoring **0.1334** (cap 0.14; run 477.45 s = 0.1326, prep/scoring 0.0008). Items 1 and 2: **0 core-h** of runs; analysis CPU of existing output **0.0091 core-h** (33 s single core, includes two mistaken attempts, see Slips). Total **0.1425 core-h** of which 0.0091 is read-only analysis.
Figures: `hg_t2_fig175` .. `fig178` (docs_src/figures_hg_t2/ and /workspace/hg/nloss/figs/). Best: **fig178** (control vs confirms, NPP split).

## 1. Why AVLN sits in the 1-cm moss layer, and why layer 3 starves in July

Method: code reading (Soil_Bgc.cpp `deltan`/`deltastate`/`leachLayers`/`limitImmobilisation`, Vegetation_Bgc.cpp `deltanfeed`/`afterIntegration`, Cohort.cpp shared-cap block), the per-layer `bageq_layer.csv` (gross, immobilisation, net_raw, net_post, by layer and month), yearly per-layer AVLN/ORGN/LAYERDZ/LAYERTYPE, and `water_daily.csv` (qover, qdrain, L*_liq). Windows: F1 eq y900-999 (BNF 0.6, no DON), control CK y1900-1999, S11/S12/S21 y1900-1999. Scripts `diag89b.py`, `wd89b.py`, `wd89m.py`; data `dataN89_diag1/2.json`, `dataN89_wd1/2.json`. Month index `m` in bageq is 0-based (m=6 is July).

### 1.1 The three candidate causes, in the requested order

**(i) Does fnloss also scale inter-layer AVLN percolation? NO: there is no inter-layer AVLN flux to scale.**
- The code says so in the layer balance: "the internal N transport not estimated" (Soil_Bgc.cpp, `deltastate`, above `ndrain`). The only vertical transfer of N in the soil is the SOM d2m/transfer (organic N with C), not AVLN. The layer AVLN balance is `d AVLN_l = input_l + netmin_l - ndrain_l - extraction_l` (lines 2937-2944); no L(l-1) -> L(l) term exists. So the L0->1->2->3 fluxes are zero by construction and cannot "drop by the same factor as the export".
- What fnloss does scale (`deltan`, lines 2488-2545): `lost = fnloss x ( dzAVLN/totdzliq x qdrain  +  AVLN0/liq0 x qover )`, capped at the available supply, then split per layer by `leachLayers`: the drainage part goes to layers in proportion to their AVLN, **the overland part goes to layer 0 only**.
- Daily water output shows the overland term is the channel: qover 220 mm/yr, qdrain 15 mm/yr; coefficient sum(qover/L0_liq) Ko = 460 yr-1 (L0 holds 0.5-1.7 mm of liquid water) against sum(qdrain/sum liq) Kd = 0.20 yr-1. Predicted loss (fnloss x K x window-mean AVLN): overland 1.37 vs drainage 0.0008 g N m-2 yr-1 for F1; the overland term is 99.9% in every run (fig176b). The absolute predicted level is 1.6-3x the booked DIN because of the monthly cap and the use of annual-mean AVLN; the 1700:1 channel ratio is robust to that.
- Regime of fnloss (fig176a): Ko by month is 246 (May), 28 (Jun), 77 (Jul), 110 (Aug). With fnloss 0.01 (F1, K, CK) the product fnloss x Ko_month is 2.5 / 0.28 / 0.77 / 1.1: the pool of layer 0 is flushed (cap-bound) in May and mostly in Jul-Aug, so leaching is "what is left after moss uptake", not a rate. With the B1 values (7.6e-5, 4.7e-4, 2.3e-4) it is 0.002-0.12 per month: rate-limited, no flush. So B1's fnloss factor (0.005-1 on 0.01) crosses the flush threshold at about factor 0.4 (May), 0.9-1.3 (Jul-Aug); the three confirms sit at factors 0.008-0.047, far below it, which is why DIN leaching in S11 is 0.0026 against 0.46 in the control.
- Conclusion for the proposed option "apply fnloss only to water leaving the column": as stated it changes nothing, because both terms already leave the column (the overland term from layer 0, the drainage term from the drainage zone). The default-off options that would matter are in 1.3. **Any option that adds vertical AVLN transport or changes where leaching comes from changes the AVLN balance of every layer, so B1 would need re-screening** (BNF x fnloss was scored under the legacy structure). A split of fnloss into fnloss_over and fnloss_drain with equal defaults (no behaviour change) would not need it.

**(ii) Is BNF injected entirely into layer 0? YES.** `avlninput` (BNF) goes to `tk_ninput_layer`, default 0 (Soil_Bgc.cpp 1818-1820, 2905-2908); Cohort.cpp 1785-1790 moves it to the first rooted layer only after a thermokarst regrow. There is no separate deposition input in these runs (§75: free-living BNF is 100% of external input): NINPUT is the booked BNF (0.600 F1/K/CK; 0.110, 0.116, 0.101 in S11/S12/S21). 100% of NINPUT enters layer 0 in every run here (checked: NINPUT = bnf_asym in all records).

**(iii) What root fraction and uptake does layer 0 have?**
- Vascular PFTs: root fraction 0 in layer 0 (never rooted; `getSoilFineRootFrac_Monthly`, §33 table in WORK_NOTES, `rtlfalfrac[0]` = 0); with `n_rootless_fix` 2 the layer still gets the AVLN balance (mineralised N to AVLN, no roots) so nothing uses it for vascular uptake.
- Non-vascular PFTs (lichen, feather moss, Sphagnum): `n_nonvasc_extract` 1 (on in all these runs, `config_record.js`) takes their inorganic uptake from the type<=1 layers (L0 moss, L1-L2 fibric) weighted by AVLN x liquid water (Vegetation_Bgc.cpp 1081-1092). With `n_uptake_shared_cap` 3 the per-layer sum over PFTs is capped at 0.95 x AVLN. So layer 0 is not "unused": the moss PFTs are its only consumers. §75 measured the F1 split: inorganic uptake 0.333, of which non-vascular 0.242 (73%) and vascular 0.091; vascular organic uptake is ~90% of its total.
- Layer 0 has **no decomposition at all**: gross, immobilisation and net mineralisation are exactly 0 in every month (bageq, type 0). It therefore has no mineralisation source and no immobilisation sink, and the per-layer limiter (`limitImmobilisation`) never acts on it.
- Layer-0 balance from the output (fig175c): implied moss uptake = NINPUT - DIN (leaching is ~100% overland from layer 0, steady AVLN): F1 0.120 of 0.600 (20%), CK 0.138 of 0.600 (23%), S11 0.108 of 0.110 (98%), S12 0.102 of 0.116 (88%), S21 0.095 of 0.101 (94%). In the control the moss takes about a quarter and the overland flush removes the rest; in the confirms the moss takes almost everything because leaching is switched off, which also sets the pool size (AVLN0 0.12/0.11/0.09, residence ~1 yr).

### 1.2 Where the AVLN is, and ranked causes of the concentration

Layer table (means; `dataN89_diag*.json`; µg N/g uses the model CMT06 layer bulk density):

| run | L0 AVLN g/m2 | L0 share of L0-4 | organic L1-3 AVLN g/m2 | organic L1-3 µg N/g (L1 / L2 / L3) | L0 µg N/g |
|---|---|---|---|---|---|
| F1 y900-999 | 0.297 | 87% | 0.042 | 1.17 (7.3 / 2.3 / 0.65) | 1481 |
| CK y1900-1999 | 0.292 | 92% | 0.026 | 0.73 (5.1 / 1.6 / 0.35) | 1457 |
| S11 | 0.122 | 85% | 0.022 | 0.63 (4.1 / 1.3 / 0.31) | 611 |
| S12 | 0.109 | 84% | 0.020 | 0.60 (3.7 / 1.3 / 0.30) | 544 |
| S21 | 0.091 | 83% | 0.019 | 0.56 (3.4 / 1.2 / 0.28) | 453 |

(L0-4 share 83-92%; of L0-11 it is 62-80%. The 89% quoted earlier was L0 over L1-5 incl. L0 in a different window; same picture.) Compared with the PREREG §88 field reference (extractable NH4+NO3 2-24 µg N/g in Toolik tussock, abstract level, K2SO4 vs KCl caveat), the organic-layer model values are 0.3-7 µg N/g: L1 sits at the low end of the range, L2-L3 below it. PROVISIONAL; wide band and a flag, not a gate (as instructed). The L0 value in µg/g (450-1480) is a thin-layer artefact: 1 cm of low-bulk-density moss; the g N m-2 share is the meaningful number.

Ranked causes (share of the effect is my judgement, not a fit):
1. **Structural dead end (dominant).** All inorganic N input enters layer 0; layer 0 has no roots, no mineralisation, no immobilisation; the model has no vertical AVLN transport; the only sinks are moss uptake and the overland flush. Whatever the moss does not take stays there until the next melt.
2. **fnloss regime.** At 0.01 the flush is cap-bound in May, so layer 0 is emptied each spring and holds 0.3; at the B1 values nothing flushes and the pool is set by input minus moss capacity. fnloss never moves N between layers.
3. **Moss uptake sets the pool.** The moss PFTs' monthly cap (0.95 x AVLN) and demand fix a residence of about a year.
4. **Thin-layer concentration (display only).** 1-cm moss layer: µg/g is 200-2000x the organic layers at a 83-92% mass share.

Not a cause: the rescale. Mode 1 never touches layer 0 (no net mineralisation to scale).

### 1.3 Why layer 3 starves in July

- Layer 3 (humic, L3 = il 3, 0.14 m, bulk C:N 175-254 per the earlier layer-C:N diagnosis, WORK_NOTES) in July (m=6): gross mineralisation 0.119 vs immobilisation demand 0.176 g N m-2 (F1), 1.48x; CK 0.079 / 0.110 (1.4x); S11 0.069 / 0.090 (1.31x). Raw net min is negative in July in 100/100 years (F1), 99/100 (CK), 89-91/100 (S11/S12), 84/100 (S21), and is +0.004 to +0.012 in the other growing-season months (fig177a).
- It is not fed: its own AVLN (0.0195 F1, 0.0088 S11) covers only 34-43% of the July deficit (0.057 F1, 0.0215 S11), no flux brings N from layer 0, and layers 1-2 mineralise more than they immobilise (July surplus +0.0143 S11, +0.0222 F1: 66% / 39% of the layer-3 deficit) but have no route to layer 3 either.
- Under `n_rescale_mode` 1 the per-layer limiter caps layer 3's immobilisation at its own AVLN (net_post +0.002 against raw -0.021 to -0.057). Over a year layer 3's limiter forgives 0.060 g N m-2 (F1) / 0.032 (CK) / 0.023 (S11): this is the gap behind the §86 observation that the mode-1 score (0.116) is about 2x net_raw (0.056). Mode 0 used the drainage-zone AVLN total (which includes layer 0's pool) as its yardstick and rescaled all layers together (RescaleMode.h), so layer 3's immobilisation was not cut while layer 0 held N, at the price of per-layer inconsistency; mode 1 cuts it at the layer's own AVLN, and with no transport layer 3 cannot reach the 0.09-0.30 g N m-2 in layer 0 (5-10x the July deficit, fig177c). This is my reading of the two code paths, not a mode-0 re-run.
- The July timing is the intersection of peak microbial demand on a high-C:N substrate with a tiny layer-local pool; it is the same mechanism in every run, scaled by input.

### 1.4 Fix options (all default-off, none implemented; each needs a decision)

| id | option | what it does | cost / risk | B1 re-screen |
|---|---|---|---|---|
| T1 | `n_avln_percolate`: mass-conserving advection of AVLN with the infiltration/drainage flux from layer l to l+1 (daily/monthly water already in `water_daily` as qinfl, rich_infil) | gives rooted layers and layer 3 access to the layer-0 pool | moderate code; new parameter (transfer fraction per mm) needs a source; changes every layer balance | **yes** |
| T2 | pooled limiter (`n_rescale_mode` 2): immobilising layers draw on the AVLN of the whole organic horizon (L1-3), not their own | covers ~40-70% of the layer-3 July deficit without touching layer 0 | small code; layers 1-2 stay net-positive | yes for score, B1 inputs unaffected structurally |
| T3 | send BNF to the first rooted/organic layer (the `tk_ninput_layer` hook exists, today set only by thermokarst regrow) | removes the dead end for the input | physically questionable (free-living BNF is in the moss layer); removes the moss's main N supply | yes |
| T4 | split fnloss into `fnloss_over` and `fnloss_drain`, equal by default | no behaviour change; documents that B1's "fnloss factor" is a factor on the overland flush of layer 0 | trivial | no (equal defaults) |

Recommended order for a decision: T2 (smallest, directly the July deficit) and T1 (the physical fix), prototype in a copy, then re-screen B1. T4 can go with either. I do not recommend T3.

### 1.5 Do the eq2000 net-min decline and the NPP drop fit "N stuck in the moss layer while the rooting zone runs out"? Partly. The control separates it.

Data (fig178; `dataN89_diag1/2.json`, 100-yr means):
- Control CK (no B1 change): layer-0 AVLN is flat (0.297 y1-100, 0.298 y901-1000, 0.292 y1901-2000) while rooting-zone AVLN L1-7 falls 0.055 -> 0.032 (-42%), VEGNTOT 7.45 -> 6.42 (-14%), NPP 129.6 -> 112.2 (-13.4%), ORGN 2208 -> 2358 (+150 g N m-2). That is exactly "pool in the moss layer unchanged, rooting zone running out".
- But the mechanism is not the moss layer holding N back from a fixed supply; it is that N is moving into ORGN: the retained gain of CK is 0.099 g N m-2 yr-1 (soil N drift +0.42 %/century, soil C -0.38 %/century): C:N of the soil is still falling toward its attractor and mineralisation (and so the rooted AVLN) falls with it. Net min (L1-5 output): F1 y900-999 0.116 (BNF 0.6, no DON), CK y1900-1999 0.078, S11 0.069, S12 0.067, S21 0.064 (bageq exists for y1900-1999 only for the 2000-yr runs, so the net-min trend within one run cannot be shown without a re-run; the L1-7 AVLN decline is the proxy).
- In the confirms the moss pool also falls (0.17 -> 0.12, -27 to -34%) because input is 5-6x lower: there it is input-limited, not stuck.
- So the 14-17% NPP drop (F1 y901-1000 124.2 -> S y1901-2000 106.3 / 104.7 / 103.7) splits as (percent of F1):

| arm | DON switched on (K vs F1, y901-1000) | time trend of the control (y901-1000 -> y1901-2000) | B1 effect at y1901-2000 (S vs CK) | total |
|---|---|---|---|---|
| S11 | -2.1 | -7.5 | -4.8 | -14.4 |
| S12 | -2.1 | -7.5 | -6.0 | -15.7 |
| S21 | -2.1 | -7.5 | -6.9 | -16.5 |

  About half (46-52%) is time trend that is present with no B1 change, 13-15% is DON, and 29-42% is B1 (its cost grows with time: at y901-1000 S vs K is -1.5 / -2.7 / -3.7%, at y1901-2000 -5.3 / -6.7 / -7.6%). **The earlier attribution of the 14-17% drop to lower N input / B1 is not supported as the main cause; most of it is the unconverged spin-up that the control shows with no B1 change.**

### 1.6 DON shortfall (0.035 vs 0.046): recheck after a transport fix

DON leaching (`donLayers`) uses ORGN in the drainage zone and qdrain (15 mm/yr); the overland term acts on layer-0 ORGN, which is 0. It does not depend on AVLN or AVLN transport. Evidence: DON is 0.034-0.039 across inputs of 0.10-0.60 and AVLN of 0.15-0.36 (CK 0.0390, S11 0.0358, S12 0.0351, S21 0.0341). A T1/T2 fix is expected to move DON only through ORGN and NPP (a few percent); the 0.035 vs 0.046 gap would need `n_don_sol` or drainage, as in §88. To be rechecked after any fix as instructed. The 0.048 target is still the unverified basin-scale Kuparuk value; the Toolik chapter (Shaver et al. 2014) gives total N stream export of 50-100 mg N m-2 yr-1, to which the model's 0.038-0.049 is at or below the low end.

## 2. Gaseous N loss (denitrification / N2O): literature and plan (no code)

Full text in `LITREV_gasN_s89.md`. Summary:
- **There is no direct Toolik measurement of denitrification.** Shaver et al. (2014; doi:10.1093/acprof:osobl/9780199860401.003.0005; verified Crossref): gross N input by fixation + deposition 0.1-0.2 g N m-2 yr-1 (Imnavait Creek fixation 80-131 mg N m-2 yr-1, summer deposition ~14 mg); stream export 50-100 mg N m-2 yr-1 (Peterson et al. 1992 doi:10.1007/BF00013452; McNamara et al. 2008 doi:10.1002/hyp.6920); denitrification "not measured directly", one unpublished-thesis estimate (Alexander-Ozinskas 2007, MS thesis, Brown University, no DOI, second-hand) of potential 1-2 g N m-2 yr-1 under optimum conditions in wet/moist tundra, near zero in dry heath, "unlikely under field conditions". That is an upper bound on potential, not a flux.
- Arctic N2O fluxes (chamber/airborne): vegetated permafrost soils ~30 µg N2O-N m-2 d-1 (about 0.01 g N m-2 yr-1 if year-round), barren/sparsely vegetated ~455 µg (about 0.17 g N m-2 yr-1 year-round) (Voigt et al. 2020, doi:10.1038/s43017-020-0063-9); bare peat circles 0.9-1.4 g N2O m-2 June-October (Repo et al. 2009, doi:10.1038/ngeo434; hot spots, small area); North Slope airborne eddy covariance, August 2013, 3.8 (2.2-4.7) mg N2O m-2 d-1 over 310 km2 with many areas near zero (Wilkerson et al. 2019, doi:10.5194/acp-19-4257-2019; abstract level). N2O is only part of denitrified N (N2 not measured).
- Formulations: (A) DayCent-type (Parton et al. 1996 doi:10.1029/96GB01455; Del Grosso et al. 2000 doi:10.1029/1999GB001225; Parton et al. 2001 doi:10.1029/2001JD900101): minimum of NO3 and labile-C (heterotrophic respiration) functions, reduced by O2 availability from WFPS and gas diffusivity, with an N2:N2O ratio function; (B) hole-in-the-pipe (Davidson et al. 2000, doi:10.1641/0006-3568(2000)050[0667:TACMOS]2.0.CO;2): gas loss = fraction x N turnover x WFPS function; (C) pool-times-scalars on the existing AVLN (the form fnloss already has): k x AVLN_l x f(T) x f(WFPS_l) x AVLN_l/(AVLN_l+Ks).
- Recommended default-off design: per layer, monthly, option C with the DayCent f(WFPS) and a Q10 temperature scalar, an NO3 half-saturation, applied to organic and mineral layers but not to layer 0 until its anoxia is argued (a 1-cm moss layer is oxic); mass-conserving move AVLN -> atmosphere; new booked output NGAS; all numbers read from the papers, none recalled.
- Interaction with the retained gain: confirms keep 0.061-0.072 g N m-2 yr-1 (58-65% of input) against export 0.034-0.049 (S11 gain 0.0717, export 0.0384). The control keeps 0.099 of 0.600 (17%) with export 0.50, and its soil is the only one that has passed the soil C gate in two consecutive windows. Gain is nearly independent of input (0.06-0.10 for inputs of 0.10-0.60): it looks like the still-relaxing soil N pool, not an input-driven imbalance. Upper bounds for a gas term, none of them a target: "≤ stream export" (observed 0.05-0.1; model 0.04-0.05) and "≤ the gain" (0.06-0.07). A gas loss equal to the model export would cut the confirm gains to 0.033, 0.018 and 0.021 (30%, 16%, 21% of input). It must not be sized to remove the gain.
- Constraints available: the N2O chamber and airborne fluxes above (N2O only); the plant/soil natural-abundance 15N at Toolik (soil organic matter +1-2‰, ectomycorrhizal/ericoid plants about -5‰, ectomycorrhizal fungi about +7‰; Hobbie and Hobbie 2006, doi:10.1890/0012-9658(2006)87[816:NISFAP]2.0.CO;2, as quoted in Shaver et al. 2014; a bounded isotope budget needs the denitrification fractionation and the BNF delta, neither sourced yet).
- Test plan after the transport question is settled: T0 default-off byte-identical + unit tests (mass, non-negativity, off = identical); T1 a 20-yr diagnostic that writes per-layer monthly AVLN/WFPS/T/rh and evaluates the term offline (about 0.01 core-h), checking sign, layer distribution, and ≤ both bounds; T2 60-yr continuations from a common restart over a literature range (about 12 arms x 14 s = 0.05 core-h); T3 two 2000-yr confirms (about 0.27 core-h). Accept/reject only against measured N2O/N+gas ranges and the two bounds, pre-registered; no tuning to close the budget. Sizing is not started.

## 3. 2000-yr no-change B1 control

Run: `N2_T_R89_C_K`, `bins/binR85` (md5 5c0273ef...), fresh pr100 + eq2000 from the F1 eq restart, `bnf_asym` 0.6, fnloss 0.01 (factor 1), `n_don_leach` 1, `n_don_sol` 0.022, `n_rescale_mode` 1; started 4:18 PM ET (21:18 UTC), 477.45 s wall, exit 0, closure closed (residual mean 1.7e-7).
**Same config and binary as the B arms (needed for K to stand in for X3):** the CK `config.js` differs from S11's only in the three output/parameter path lines and `bnf_asym` (0.6 vs 0.1101); `params/` differ only in the CMT06 `fnloss` line (0.01 vs 7.63e-05); `norg/` identical; same binary. Verified by diff.

| | CK (control) | S11 | S12 | S21 |
|---|---|---|---|---|
| NINPUT (g N m-2 yr-1) | 0.600 | 0.110 | 0.116 | 0.101 |
| NLOST total | 0.5007 | 0.0384 | 0.0493 | 0.0400 |
| DON | 0.0390 | 0.0358 | 0.0351 | 0.0341 |
| DIN | 0.4617 | 0.0026 | 0.0141 | 0.0058 |
| gain (input - loss) | 0.0993 | 0.0717 | 0.0670 | 0.0607 |
| gain / input | 0.166 | 0.651 | 0.576 | 0.603 |
| AVLN column | 0.363 | 0.189 | 0.176 | 0.155 |
| ORGN | 2358 | 2326 | 2312 | 2301 |
| VEGNTOT | 6.42 | 6.01 | 5.93 | 5.80 |
| NPP / GPP | 112.2 / 255 | 106.3 / 239 | 104.7 / 236 | 103.7 / 231 |
| LAI / ALD | 1.057 / 0.704 | 0.966 / 0.684 | 0.956 / 0.697 | 0.915 / 0.701 |
| soil C drift (%/century, last 100 yr) | -0.38 | -0.46 | -0.45 | -0.46 |
| soil N drift (%/century) | +0.42 | +0.32 | +0.29 | +0.27 |
| net min L1-5 (output / net_raw) | 0.078 / 0.046 | 0.069 / 0.046 | 0.067 / 0.044 | 0.064 / 0.044 |
| layer-3 July raw (n neg/100) | -0.030 (99) | -0.021 (89) | -0.021 (91) | -0.019 (84) |
| soil C gate (<=0.5) | pass y1801-1900 AND y1901-2000 | pass y1901-2000 only | pass y1901-2000 only | pass y1901-2000 only |

Reading: the locked-rule net min target 0.42 is not approached by any run (0.064-0.078). The control passes the soil C gate in two consecutive windows, the B1 confirms in the last window only; N turnover is "not converged" in all four (gain/input 0.17 vs 0.58-0.65). NPP trend of the control: 129.6 (y1-100) -> 121.6 (y901-1000) -> 112.2 (y1901-2000), i.e. -6.2% then -13.4% from the start; confirms -7.4% (S11) at y901-1000 and -17.9 / -19.1 / -19.2% at y1901-2000 from their own y1-100. See 1.5 for the split of the 14-17%.

## 4. PREREG notes recorded as proposals (PROVISIONAL, for Elchin)
1. AVLN target: organic layers only, excluding layer-0 live moss, in µg N/g from layer bulk density, as a wide band and a flag (not a gate). Current model 0.56-1.2 µg N/g (organic L1-3) against the unverified field reference of 2-24 µg N/g (extractable, method differs).
2. B4's 0.2 lower bound (organic uptake share) has no source yet: kept as unverified until one is found.
3. The K control is valid as the X3 stand-in only if it uses the same config and binary as the B arms: CK does (see 3). The 60-yr K of §88 used `n_don_leach` off and is not the stand-in for the DON-on confirms.
4. Winter RHSOM 0.16-0.24 recorded as the Calibration-expert's range, said to be consistent with §81; not re-derived here.
5. Score B1 (and later blocks) as deltas against a control at the same stage; the time trend alone is 7.5% of NPP over 1000 years.

## 5. Decisions for Elchin
1. Which structural option to prototype first (T2 pooled limiter, T1 percolation; T4 fnloss split is free). Any of T1-T3 requires re-screening B1.
2. Treat the 14-17% NPP drop as mostly spin-up (46-52%) plus DON (13-15%), B1 29-42%: confirm, and make the CK-type control the permanent stage reference.
3. Whether the confirms' soil should be run longer or restarted before more NPP conclusions are drawn (all four are still not converged in N).
4. Approve the T0/T1 start of the gaseous-N-loss plan (about 0.01 core-h for the diagnostic) after the transport decision; no sizing before.
5. Approve the PROVISIONAL AVLN band and PREREG notes; B2 remains on hold.

## 6. Slips
- `diag89.py` (first version) failed on Python 3.8 (dict union), booked 2.5 s; first `wd89.py` selected zero rows (the daily file's year column is 0; fixed by day//365), booked 8.9 s; both are in the 0.0091. First `diag89.py` was left in place (remote refuses overwrite); `diag89b.py`/`wd89b.py` are the ones used.
- The July table first read month "7" (August) because bageq months are 0-based; corrected to m=6 before any number was used.
