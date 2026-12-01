# LITREV_verify_s87: verification of the DON export figure (0.048) and corrections to LITREV_structuralN_s86.md

Requested by the Calibration-expert relay (3:27 PM ET): flag that 0.048 is a basin-scale Kuparuk value from a search excerpt and verify it from the paper. 0 core-h, box only. Marks as in the §86 review: [F] full text read, [A] abstract text read, [S] search-excerpt only.

## 1. Result

**0.048 g N m-2 yr-1 is verified at abstract level, for the Kuparuk River near its mouth, not for a soil column or a hillslope.**
- Source: "Hydrologic and biogeochemical controls on the spatial and temporal patterns of nitrogen and phosphorus in the Kuparuk River, arctic Alaska", Hydrological Processes, doi:10.1002/hyp.6920, https://onlinelibrary.wiley.com/doi/10.1002/hyp.6920 (Copyright 2008). **[A]**: the abstract text came back verbatim in a search result (the page fetch had timed out earlier; the full text was not read).
- Abstract statements used: 3-year study, routine samples near the mouth at the Arctic Ocean plus synoptic surveys plus storm sampling in three headwater basins; "Organic forms constituted on average 90 % of the N exported to the Arctic Ocean"; mean DON : TDN concentration ratio 0.92; "Annual export of TDN, DON, and particulate N averaged **52 kg km-2, 48 kg km-2, and 4.1 kg km-2** respectively" (= 0.052, 0.048, 0.0041 g N m-2 yr-1); snowmelt gives the highest loads of the year, summer storms can add substantially.
- Not verified: the area normalisation (whole Kuparuk basin as the denominator, the abstract does not say), the year-to-year range, any hillslope or Toolik soil-column value. The authors of the paper are not read from the page (Townsend-Small et al. 2010 cite a "McNamara et al. 2008" for a Kuparuk study; matching it to this DOI is my inference).

## 2. Corrections to LITREV_structuralN_s86.md (a mix-up of two Kuparuk papers; slip)

1. In §86 I attributed the 0.048 export and the DOC:DON concentrations to "Biogeochemistry, doi:10.1007/s10533-010-9451-4 (Hyp.6920 record)". They are **two different papers**:
   - **doi:10.1002/hyp.6920** (Hydrol. Process.): the annual export 52 / 48 / 4.1 kg km-2 and DON/TDN 0.92 (section 1).
   - **doi:10.1007/s10533-010-9451-4** = Townsend-Small, McClelland, Holmes, Peterson 2010, "Seasonal and hydrologic drivers of dissolved organic matter and nutrients in the upper Kuparuk River, Alaskan Arctic", Biogeochemistry (open access, https://link.springer.com/article/10.1007/s10533-010-9451-4), **[F]** text and Table 2 read this session. It has **no areal annual yield** (flux calculations only May 15-July 26, 2006, no catchment area in the text I read).
2. What the Townsend-Small paper does give (verified in the text): DOC and DON reach their annual maxima with the initial snowmelt peak, **1316 uM and 41.5 uM** (so the molar DOC:DON of about 32 I quoted in §86 is the **peak-concentration** ratio, not a flux-weighted one); DON about 90 % of TDN on average over the study; the initial snowmelt period accounted for upwards of 35 % of the total DOC and DON export of the study period.
   - **Flux-weighted DOC:DON from Table 2** (May 15-July 26 2006, upper Kuparuk): Q 1.7e7 m3; DOC 114.0 t; DON 4.5 t (table: "tons/int", I assume DON as N). DOC:DON = 114.0/4.5 = **25 by mass** (about 30 molar, my division). So the arctic DOM C:N I can verify is **about 25 by mass**, below the 40 the Calibration expert uses and the 50-57 molar of the Imnavait soil-water excerpt ([S]).
3. The earlier statement that the Kuparuk basin value came from "the search-returned abstract of 10.1007/s10533-010-9451-4" was wrong in attribution (the abstract of that paper has no such number).

## 3. New numbers found (context, with marks)

- Petrone et al. 2006, JGR 111, G02020, doi:10.1029/2005JG000055 (interior Alaska, discontinuous permafrost; **not Toolik or tundra**): the search result contained the text of Table 4: DON export 0.26 / 0.33 / 0.33 kg ha-1 yr-1 for the high-, medium-, low-permafrost watersheds (= **26 / 33 / 33 kg km-2 yr-1 = 0.026-0.033 g N m-2 yr-1**); total N net output 0.38 / 1.43 / 0.92 kg ha-1 yr-1 (= 0.038-0.143 g N m-2 yr-1); NO3-N 0.29 / 1.25 / 0.76; DOC 8.34 / 5.32 / 4.34 kg ha-1 yr-1. **[S]** (text returned by the search; the paper itself not opened). The search tool's own synthesis converted these to "2.6-3.3 kg N km-2 yr-1", which is a factor of 10 too low (1 kg ha-1 = 100 kg km-2); I used the table numbers.
- McClelland et al. 2007 (JGR 112, G04S60): upper Kuparuk annual nitrate export rose about 5-fold and DOC export fell by about a half from 1991 to 2001. **[S]** abstract excerpt.
- Imnavait EDI stream-chemistry data (knb-lter-arc.10531.12): the PASTA data service answered "not authorized" for public access, so there is no Imnavait DON yield; I did not look for another route.

## 4. What this changes in the model comparison

- Kuparuk TDN export 0.052 vs model NLOST 0.48-0.57 (A0 arms): the gap is a factor of 9-11, as before, and now rests on an abstract-verified number.
- DON/TDN 0.92 (abstract-verified) vs the model's inorganic-only loss before DON: the structural mismatch stands.
- Interior-Alaska total N export 0.04-0.14 [S] overlaps the Calibration expert's input prior 0.10-0.20 only at its upper end; both are far below the as-written 0.6.
