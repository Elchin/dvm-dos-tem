# §89 item 2: default-off gaseous N loss (denitrification / N2O), literature and plan

PROVISIONAL, no code, 0 core-h. Every DOI below was resolved against Crossref on 2026-12-01 (title, first author, year, journal, volume, pages matched). Numbers marked "abstract" were read from the abstract or the Shaver chapter text, not from the full paper. The Calibration-expert's remembered numbers were not used.

## 1. Verified sources

| # | reference | DOI | used for |
|---|---|---|---|
| 1 | Shaver, G.R. et al. 2014. Terrestrial Ecosystems at Toolik Lake, Alaska. In: Alaska's Changing Arctic, pp 90-142 (chapter text read, PDF at data.fs.usda.gov) | 10.1093/acprof:osobl/9780199860401.003.0005 | Toolik N inputs, stream export, status of denitrification |
| 2 | Peterson, B. et al. 1992. N and P concentrations and export for the upper Kuparuk River. Hydrobiologia 240:61-69 | 10.1007/BF00013452 | stream export (cited by 1; not opened) |
| 3 | McNamara, J.P. et al. 2008. Hydrologic and biogeochemical controls on N and P in the Kuparuk River. Hydrol. Process. 22:3294-3309 | 10.1002/hyp.6920 | stream export (cited by 1; not opened) |
| 4 | Voigt, C. et al. 2020. Nitrous oxide emissions from permafrost-affected soils. Nat. Rev. Earth Environ. 1:420-434 | 10.1038/s43017-020-0063-9 | Arctic N2O flux magnitudes (abstract); dataset PANGAEA 10.1594/PANGAEA.919217 (resolves; not opened) |
| 5 | Voigt, C. et al. 2017. Increased N2O emissions from Arctic peatlands after permafrost thaw. PNAS 114:6238-6243 | 10.1073/pnas.1702902114 | moisture and vegetation control of N2O (abstract) |
| 6 | Repo, M.E. et al. 2009. Large N2O emissions from cryoturbated peat soil in tundra. Nat. Geosci. 2:189-192 | 10.1038/ngeo434 | hot-spot magnitude (abstract) |
| 7 | Wilkerson, J. et al. 2019. Permafrost N2O emissions observed on a landscape scale using airborne eddy covariance. Atmos. Chem. Phys. 19:4257-4268 | 10.5194/acp-19-4257-2019 | North Slope landscape-scale N2O (abstract) |
| 8 | Marushchak, M.E. et al. 2011. Hot spots for N2O emissions in different types of permafrost peatlands. Glob. Change Biol. 17:2601-2614 | 10.1111/j.1365-2486.2011.02442.x | context; numbers not read |
| 9 | Elberling, B. et al. 2010. High nitrous oxide production from thawing permafrost. Nat. Geosci. 3:332-335 | 10.1038/ngeo803 | context; numbers not read |
| 10 | Palmer, K., Biasi, C., Horn, M.A. 2012. Contrasting denitrifier communities relate to contrasting N2O emission patterns from acidic peat soils in arctic tundra. ISME J 6:1058-1077 | 10.1038/ismej.2011.172 | denitrifier control; numbers not read |
| 11 | Hobbie, E.A., Hobbie, J.E. 2006. 15N in symbiotic fungi and plants estimates N and C flux rates in Arctic tundra. Ecology 87:816-822 | 10.1890/0012-9658(2006)87[816:NISFAP]2.0.CO;2 | Toolik natural-abundance 15N (values via 1) |
| 12 | Parton, W.J. et al. 1996. Generalized model for N2 and N2O production from nitrification and denitrification. GBC 10:401-412 | 10.1029/96GB01455 | DayCent formulation |
| 13 | Del Grosso, S.J. et al. 2000. General model for N2O and N2 gas emissions from soils due to denitrification. GBC 14:1045-1060 | 10.1029/1999GB001225 | DayCent denitrification (abstract read) |
| 14 | Parton, W.J. et al. 2001. Generalized model for NOx and N2O emissions from soils. JGR 106:17403-17419 | 10.1029/2001JD900101 | DayCent |
| 15 | Davidson, E.A. et al. 2000. Testing a conceptual model of soil emissions of nitrous and nitric oxides. BioScience 50:667-680 | 10.1641/0006-3568(2000)050[0667:TACMOS]2.0.CO;2 | hole-in-the-pipe |
| 16 | Xu-Ri, Prentice, I.C. 2008. Terrestrial nitrogen cycle simulation with a dynamic global vegetation model. GCB 14:1745-1764 | 10.1111/j.1365-2486.2008.01625.x | DGVM N-loss structure (not read in detail) |
| 17 | Zaehle, S., Friend, A.D. 2010. C and N cycle dynamics in the O-CN land surface model: 1. GBC 24, GB1005 | 10.1029/2009GB003521 | land-model N-loss structure (not read in detail) |
| 18 | Klemedtsson, L. et al. 2005. Soil CN ratio as a scalar parameter to predict nitrous oxide emissions. GCB 11:1142-1147 | 10.1111/j.1365-2486.2005.00973.x | C:N as predictor (not read) |
| 19 | Thornton, P.E. et al. 2007 (already in code) | 10.1029/2006GB002868 | CLM-CN N cycle |
| 20 | McGuire, A.D. et al. 1992 (already in code) | 10.1029/92GB00219 | TEM N cycle |

Checked and dropped: 10.2307/2265665 (cited from memory for Schimel and Chapin 1996) resolves to an unrelated fish-ecology paper; not used. Alexander-Ozinskas, M.O. 2007 (MS thesis, Brown University) has no DOI and is only known second-hand through Shaver et al. (2014), so its number is flagged.

## 2. What is known about magnitudes (Toolik first, then Arctic)

Toolik (source 1, chapter text read):
- External input by fixation + deposition 0.1-0.2 g N m-2 yr-1; Imnavait Creek fixation 80-131 mg N m-2 yr-1; summer deposition ~14 mg, winter similar and very variable (0 to >50 mg).
- Stream export 50-100 mg N m-2 yr-1, "about the same magnitude and perhaps smaller than" the inputs.
- Denitrification: "still uncertain and have not been measured directly"; the only study (Alexander-Ozinskas 2007) suggests up to 1-2 g N m-2 yr-1 under optimum conditions in wet and moist tundra, near zero in dry well-aerated heath, "unlikely to occur under field conditions". In the 20-yr fertilised plots the missing N is attributed in part to denitrification (not applicable to unfertilised tundra).
- Toolik Lake sediments (acetylene block + 15N, a 1981 MS thesis, Klingensmith, UAF scholarworks): denitrification ~44 ng N cm-3 d-1; lake sediment, not tundra soil; no DOI; not used for sizing.

Arctic N2O (abstract level; N2O only, N2 not measured):
- Vegetated permafrost soils ~30 µg N2O-N m-2 d-1 growing season (0.011 g N m-2 yr-1 if year-round), barren or sparse ~455 µg N2O-N m-2 d-1 (0.166 g N m-2 yr-1 if year-round) (source 4).
- Bare peat circles 0.9-1.4 g N2O m-2 June-October = 0.57-0.89 g N m-2 (source 6); hot spots covering a small area.
- North Slope airborne eddy covariance, late August 2013: daily mean 3.8 (2.2-4.7) mg N2O m-2 d-1 (2.4 mg N) over ~310 km2, many areas near zero (source 7). The abstract's monthly total (0.04-0.09 g m-2) is not 31 x the daily mean; I did not reconcile it. One month, one year.
- Control by moisture and vegetation: vegetation cuts emissions by ~90% (source 5); waterlogged conditions suppress them (source 5); N limitation and plant-microbe competition keep most vegetated soils small sources (source 4).

Take-away: measured N2O from vegetated tundra is 0.003-0.01 g N m-2 yr-1; denitrified N2 is unmeasured; the only quantitative potential (1-2 g N m-2 yr-1) is a thesis value from second-hand text that the source itself calls unlikely in the field.

## 3. Formulation options

- **A. DayCent-type** (12-14): denitrification potential is the minimum of an NO3 function and a labile-C function (heterotrophic respiration as proxy), multiplied by an O2/moisture function (WFPS and a gas diffusivity coefficient), plus an N2:N2O ratio function of NO3:CO2. Needs per-layer NO3 (the model has one inorganic pool, AVLN: needs an NO3 fraction), rh per layer (available), WFPS per layer (liq / porosity, available from the water module), soil T (available).
- **B. Hole-in-the-pipe** (15): gas loss = fraction of N turnover (net or gross mineralisation / nitrification) with a WFPS function. Cheapest; one fraction to constrain, no NO3.
- **C. Scaled pool on the existing AVLN (recommended)**: `Ngas_l = k_gas x AVLN_l x f_T(T_l) x f_W(WFPS_l) x AVLN_l / (AVLN_l + Ks)`, per layer, monthly, default k_gas 0, mass-conserving AVLN -> atmosphere, booked as new NGAS output and in the N budget. Moisture-, temperature- and NO3-limited as requested; same pool-times-scalars structure as `fnloss`, so no new state variable. f_W from the DayCent moisture function (13), f_T a Q10 form; Ks and the WFPS thresholds to be read from (13), not recalled. Not applied to layer 0 until its anoxia is argued (1-cm moss, ~0.5-1.7 mm liquid water): otherwise the 80-90% of AVLN that sits there would be the main gas source by construction.
- Rejected for now: DNDC-type anaerobic-balloon and microbial-growth schemes (too many unsourced parameters for the data available).

## 4. Parameters and data needed

| item | need | status |
|---|---|---|
| f_W shape and thresholds | DayCent moisture function | read from (13), then check against the model's WFPS range in organic layers |
| f_T / Q10 | Arctic denitrification Q10 | not sourced; do not assume |
| Ks (NO3 half-saturation) | | not sourced |
| NO3 fraction of AVLN | | not sourced (acidic tundra soils are often NH4-dominated, but no source was read) |
| k_gas | the only fitted-in-principle parameter | **not tuned to the budget**; set from the measured flux range, then tested |
| N2:N2O ratio | for comparing with N2O chamber data | DayCent ratio function (13); Arctic ratio not sourced |
| constraints | N2O fluxes: sources 4, 6, 7; 15N: Toolik natural abundance (11, via 1); isotope budget needs fractionation (denitrification) and BNF delta | both missing; flagged |

## 5. Interaction with the retained gain (numbers from §89 item 3)

- Retained gain: S11 0.0717, S12 0.0670, S21 0.0607 g N m-2 yr-1 (58-65% of input 0.10-0.12); CK 0.0993 of 0.600 (17%).
- Gain is nearly independent of input (0.06-0.10 for inputs 0.10-0.60) and soil N is still rising (+0.27 to +0.42 %/century) while soil C falls (-0.38 to -0.46): the gain looks like soil C:N relaxation, which a gas loss would only partly address and should not be used to hide.
- Bounds (not targets): "gas ≈ stream export" as an upper bound (observed export 0.05-0.1; model 0.034-0.049) and "gas ≤ gain". A loss equal to the model export would leave gains of 0.033, 0.018, 0.021 (30%, 16%, 21% of input). Measured N2O of vegetated tundra (0.003-0.01) would change the gain by 5-15% only; closing the gain needs N2, which is unmeasured: that is the unresolved science, and the plan does not assume it.
- Sizing only after the transport question is settled, because a fix of layer 0 / layer 3 changes AVLN by layer and therefore any AVLN-proportional term.

## 6. Test plan (all default-off; no run was made)

1. T0 (0.01 core-h): default-off byte-identical outputs (config key absent and k_gas 0); unit tests: mass conservation (AVLN decrease = NGAS), non-negativity at AVLN -> 0, f_W/f_T bounds, restart round-trip.
2. T1 (about 0.01 core-h): a 20-yr diagnostic from the F1 restart that writes per-layer monthly AVLN, WFPS, T, rh and evaluates the term offline without feedback; checks layer distribution (expect little in layer 0), month distribution (expect thaw-season/melt), and that the result lies below both bounds for the literature range of k_gas.
3. T2 (about 0.05 core-h): 12 arms x 60-yr continuations from a common restart over the literature range, scored as deltas against a same-stage control.
4. T3 (about 0.27 core-h): two 2000-yr confirms (one 2000-yr run = 0.133 core-h).
5. Pre-registered accept/reject: flux within the measured N2O range scaled by an N2:N2O ratio from (13) with its stated uncertainty, below both bounds, no change to the N gate or soil C drift beyond the review band. A result that closes the budget is not an acceptance criterion.
