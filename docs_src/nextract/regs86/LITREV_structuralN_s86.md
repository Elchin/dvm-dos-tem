# LITREV_structuralN_s86: literature review for the structural N plan (section 86, item 2)

Requested by Elchin (t308u, 2026-12-01 2:51 PM ET). 0 core-h, box only (WebSearch / WebFetch, no logins, nothing downloaded to the VM).
Rules kept: only sources I actually opened are cited, each with a "how opened" mark; numbers come only from text I read; anything else is marked UNVERIFIED.

How-opened marks:
- **[F]** full text or PDF fetched and read (the relevant passages grepped or read).
- **[A]** abstract / landing page fetched and read; the body was not read.
- **[S]** search-result excerpt or synthesis only. The page itself was NOT opened (fetch timed out, was blocked, or I did not try). Treat these numbers as unverified leads.
- A source I could not open is listed under "Not found / not opened" and not used.

## 1. Code check: does dvmdostem (this worktree, feat/hg-nextract) already have a DOC or DON flux?

Checked in `~/tem-dev/nextract/wt` (read-only) on 2026-12-01.

1. **DON loss: yes, already coded**, `model_settings.n_don_leach` (0/1, default 0) and `n_don_sol` (>= 0, default 0), commit `e79d188d` (WORK_NOTES section 32.3), `Soil_Bgc::donLayers`:
   `DON_drain = sol * (sum_l ORGN_l fdz_l) / (sum_l liq_l fdz_l) * qdrain`, split over the drainage-zone layers by ORGN*fdz, plus the overland term `sol * ORGN_0 / liq_0 * qover`.
   It is subtracted from the ORGN layers only (`del_sois.orgn[il] -= don_nd[il]`), is booked in `soi2l.orgnlost` and the output DONLOST, is added to NLOST, and does not touch AVLN, the AVLN leaching or its cap. `n_don_sol` has no published value (calibration).
   **This is exactly the form the Calibration expert proposes** (`f_sol * ORGN * q_out / water`). It needs calibration, not new code.
2. **DOC flux: yes, but only inside the Hg tracer and default off.** `hg_t2_doc` (DOC step 1, diagnostic pools; needs `hg_t2 = 1`, `hg_t2_diss = 1`, `hg_transport = 1`) and `hg_doc_c_loss = 1` (DOC step 2, design E1 "partition"): DOC production = `hg_doc_fp` (0.3) x the layer CO2 decomposition (CH4 excluded); the part that is exported or retained leaves as `soi2l.doclost` (output DOCLOST); `RHSOM` and NEP are adjusted by -(production - mineralised - sunk) so C closes. **The SOM pools are not touched.** `hg_doc_c_sink` and `hg_doc_n_loss` accept only 0 ("C only, DON implicitly mineralised") (include/HgTracer.h lines 162-176, src/Cohort.cpp lines ~830-845).
   Consequence: a DOC flux exists, but it removes C from the decomposition stream, not from the SOM pools, it is tied to three Hg switches, and it has no N counterpart. I did not read a DOCLOST magnitude from an existing output in this session (UNVERIFIED).
3. **No SOM-C DOC loss in the plain C budget and no microbial biomass pool of any kind.** The model has `micbnup` (CohortLookup.h, "parameter related to N immobilization by soil microbial") and the layer formula `net_l = (a - b) rh s`, a = ORGN/C, b = micbnup * nimmob * decay (include/BagEq.h header). The `bageq::split` diagnostic already returns the per-layer gross mineralisation and gross immobilisation (GROSS_PLAIN / IMMOB_PLAIN / GROSS_EFF / IMMOB_EFF), which is the natural feed for a biomass-N pool. I did NOT re-read where the immobilised N is booked (which SOM pool receives it); this must be located before the MBN design is coded (see the plan, phase 0).
4. Earlier design note on file, not re-read now: `NCYCLE` design (faster internal N cycling at Toolik), and WORK_NOTES 32.6, which concludes "no loss term alone can give BNF up, NPP up, no drift ... a lasting NPP gain needs faster internal N cycling (SOM C:N, net mineralisation, microbial immobilisation (micbnup)), not a larger throughput".

## 2. (a) DON / DOC loss: how other models represent it

| model | what is lost | source | mark |
|---|---|---|---|
| JULES-CN (v5.1) | inorganic N only: `N_leach = alpha * (N_in / theta) * Q_sub`, alpha = 0.1 "combined sorption of all inorganic N species"; JULES-CN layer moves inorganic N with the soil-water flux; leaching 7 Tg N yr-1, low vs "as high as 25-55 % of N inputs" in some estimates; gaseous loss dominant (111 Tg N yr-1) | Wiltshire et al. 2021, GMD 14, 2161, https://gmd.copernicus.org/articles/14/2161/2021/ (text lines on Eqs. 51-55 and the leaching sections read) | [F] |
| JULES-DOCN (separate development, DOC and N leaching) | search result says DON leaching is in a later JULES-DOCN model and not in JULES-CN 2021 | EGU2019-12925 abstract | [S] (the PDF returned HTTP 500; not read) |
| CLM5.0 | `sminn_leached` = leached mineral N (NH4/NO3), plant uptake and immobilisation take mineral N first, leaching acts on the remainder; CESM river-N paper says CLM exports only DIN (no DON, no PON) | CLM5.0 tech note, External Nitrogen Cycle (the exact tech-note URL I used earlier returned 404 this time); statement about DIN-only is from a search synthesis citing https://hero.epa.gov/reference/3250653/ ("Denitrification, leaching, and river nitrogen export in CESM") | [S] |
| LPJ-GUESS (Smith et al. 2014) | I fetched the PDF and did not confirm any organic-N leaching term. I cannot say what it does for DON | Smith et al. 2014, Biogeosciences 11, 2027, doi:10.5194/bg-11-2027-2014 | [F] for the PDF read; claim "organic-N leaching" NOT confirmed |
| ORCHIDEE (LSM_Nlateral_Off, offline N transport) | **DON leaching = simulated DOC flux / a fixed DOM C:N of 12** ("measurements ... report C:N ratios in soil and rivers between 8 and 25, with an average value of around 12", citing Kirkby 2011, Lutz 2011, Tipping 2016, Maranger 2018, Rodriguez-Cardona 2021; I did not open those). PON from POC with SOM-pool C:N 12 / 25 / 8 (active / slow / passive). DIN from ORCHIDEE-CNP | Ma et al. 2025, ESD 16, 841, https://esd.copernicus.org/articles/16/841/2025/ | [F] |
| MIMICS-CN v1.0 | no DON at all; microbial N spills as DIN, then a fixed 20 % of DIN leaves per time step (hydrologic + gas, implicit) | Kyker-Snowman et al. 2020, GMD 13, 4413, https://gmd.copernicus.org/articles/13/4413/2020/ | [F] |
| Schimel & Weintraub 2003 | DOC and DON are the substrate pools of the microbes (enzyme-driven); no leaching term in the model description I read | Soil Biol. Biochem. (2003), text from the NREL PDF | [F] |
| CENTURY / DayCent, TEM variants, Moorhead / Sinsabaugh | **not found / not opened in this session. I make no claim** (I know from memory that CENTURY has a leached organic fraction of the "leached" flow, but that is not a sourced statement here) | | UNVERIFIED |

Take-away for (a):
- Two of the models I could read (JULES-CN, MIMICS-CN) and CLM (via search excerpt) lose only inorganic N. The dvmdostem structure (AVLN leaching + a default-off ORGN DON term) is already more complete than those.
- The one model that does what the Calibration expert proposes ("derive DON from DOC") is ORCHIDEE's offline module, with C:N 12.

## 3. (a) Measured DON export, DON:DIN, DOM C:N in arctic tundra (Imnavait / Kuparuk / Toolik)

Strong constraints are scarce. What I have:

| quantity | value | source | mark |
|---|---|---|---|
| Kuparuk River basin (Toolik region), annual DON export | about 48 kg N km-2 yr-1 = **0.048 g N m-2 yr-1** (basin-scale; the abstract text) | Biogeochemistry, doi:10.1007/s10533-010-9451-4 (Hyp.6920 record) | [S] (WebFetch of the page timed out; the number is from the search-returned abstract) |
| Kuparuk snowmelt DOC : DON | DOC 1316 uM, DON 41.5 uM => molar C:N about **32** (my division) | same | [S] |
| Imnavait Creek watershed (2.2 km2), soil-water DON | DON is the dominant dissolved N form; soil-water DON about 24-26 uM, DOC about 1.36-1.41 mM => molar C:N about **50-57** (my division) | ecological paper doi:10.1890/08-0773.1 (15N retention) and Biogeosciences 12, 6669 (2015) as listed by the search | [S] (fetch of 10.1890/08-0773.1 timed out) |
| Imnavait EDI stream chemistry package knb-lter-arc.10531.12 | the metadata page was returned by the search; the data entities are **not authorised for public access via PASTA (HTTP "not authorized")** so I did not obtain any data and **did not pursue other routes** (rule: skip anything behind an access wall) | https://portal.edirepository.org/nis/metadataviewer?packageid=knb-lter-arc.10531.12 | not used |
| Low-Arctic mesic birch-hummock tundra (Daring Lake, NWT), soil solution | Table 1 (9 dates, mean of n = 5): DON 25 / 33 / 31 / 13 / 6.9 / 5.1 / 7.0 / 4.7 / 16 and DOC 1.1 / 2.9 / 4.3 / 1.1 / 0.57 / 0.30 / 0.49 / 0.34 / 0.56 (table header: "mg" per g dry soil; the DON column cannot be in mg when DOC is in mg, so I assume DON is in ug; UNVERIFIED unit) => DOC:DON by mass about 44 (winter) to about 59 (summer) under that assumption | Buckeridge et al. 2013, SBB 65, 338-347 (PDF at queensu.ca, the author copy) | [F] for the table; the unit assumption is mine |
| Whole-ecosystem: DON dominates over DIN in the soil solution and downslope waters | Imnavait 15N paper (statement from the search synthesis) | doi:10.1890/08-0773.1 | [S] |

What I could NOT find: a measured **DON : DIN ratio** for Toolik / Imnavait streams, or an Arctic LTER annual DON yield for Imnavait. The EDI route was closed. I make no number for these.

Take-aways (labelled as my interpretation):
1. **The model's AVLN leaching (NLOST about 0.48 g N m-2 yr-1 in the F1SPIN baseline and in the section 86 mode-1 rebuild) is about ten times the only measured basin export I could find (0.048).** Stream export is basin-integrated (hillslope losses can be re-retained downslope: the Imnavait 15N study is about that), and gaseous losses are not in the export, but the order-of-magnitude gap is large. The observations also say that the exported N is mostly organic, whereas the model loses only inorganic N (AVLN).
2. **DOM C:N in arctic water is high (about 32-57 molar, [S] / my table), far from the 12 used by ORCHIDEE.** A DON loss derived from a DOC flux therefore carries far more C per N than the usual global default: at C:N 30 a DON loss of 0.115 g N m-2 yr-1 is about 3.5 g C m-2 yr-1.
3. **A DON loss large enough to close the model's N budget (0.115 = the ORGN gain in the F1SPIN baseline and the mode-1 rebuild, section 86 item 3) is 2.4 times the Kuparuk basin value; the section 32.5 Toolik test needed DONLOST 0.17-0.24 (sol 0.015-0.025), 3.5-5 times the observed export, and NPP fell.**

## 4. (b) Microbial biomass N in models

| model | MBN formulation | source | mark |
|---|---|---|---|
| Schimel & Weintraub 2003 | microbial C and N pools; N uptake (UN) of DON-N, enzyme N production (EPN), **"HN: N lost to unavailable forms due to microbial death"**, "CYC: C recycled back to the DOC pool due to microbial death" (a fraction of dead biomass is recycled, the rest is humified); implicit assumption that enzymes are not recycled (humified); overflow respiration when N limited. No freeze-thaw term. | Soil Biol. Biochem. (2003), NREL PDF (text read) | [F] |
| MIMICS-CN v1.0 | microbial C and N pools per functional group, **biomass C:N fixed at 6 (r) and 10 (K)**, NUE 0.85, spill rule: excess C is respired, excess N is mineralised to a DIN pool; SOM C:N is flexible, set by microbial residues; 20 % of DIN leaves per step | Kyker-Snowman et al. 2020 GMD 13, 4413 | [F] |
| MEND | explicit active / dormant microbial biomass, enzyme production and turnover, DOC uptake, maintenance respiration; C-only in the original. N extensions ("MEND-new", "FUN-CORPSE") are named in a search synthesis | Wang et al. 2013, Ecol. Appl., doi:10.1890/12-0681.1 (abstract listed by the search) | [S] |
| CORPSE | microbial biomass relative to substrate saturates decomposition; no enzyme pool; only unprotected pools decompose; C-only in the original | Sulman et al. 2014 (as summarised in the same search synthesis) | [S] |
| Moorhead / Sinsabaugh stoichiometric models, CENTURY, DayCent | not found / not opened | | UNVERIFIED |

Take-away for (b): the two formulations I could read both give the biomass a **fixed or bounded C:N (6-10)** and a **death flux that is split between recycling to available pools and an unavailable (humified) fraction**. The Calibration expert's "N-only pool, fixed C:N 6-12, necromass / AVLN split" matches that structure, minus the C side. No model I read has a freeze-thaw lysis pulse.

## 5. (b) Field MBN: seasonality, the thaw / lysis pulse, biomass C:N

| finding | source | mark |
|---|---|---|
| Low-Arctic sedge meadow (Churchill): peak microbial biomass and nutrient availability early in the freeze-thaw phase; inorganic N then declines; microbial C and soluble organic C and N stay high until the end of the freeze-thaw phase, then a sudden collapse of soluble organic C and N and of phosphatase, followed by a crash of microbial biomass just before soil temperature rises above 0 C. **"Following this, there was no large pulse of available nutrients, implying that competition for nutrients from roots results in the collapse of the microbial pool."** Summer microbial C is a quarter to a fifth of the late-winter peak. The text cites a microbial-N residence time of about 100 days at the end of April versus a few days in summer and October (Buckeridge 2004, cited, not opened). | Edwards et al. 2006, SBB 38, 2843, doi:10.1016/j.soilbio.2006.04.042, https://research.amnh.org/users/rfr/hbp/Edwards2006.pdf | [F] |
| Subarctic Abisko heath: **microbial C decreased 43 % within days after the first freeze-thaw event** (25 April-3 May, as the control plots became snow free); microbial N and P decreased more slowly; with inorganic N and P low, nutrients released by lysis "may have been sequestered by surviving microbes or by plants resuming growth" (no matching DON / DIN rise). | Larsen et al. 2007, Arctic, Antarctic, and Alpine Research (journal from the PDF header), PDF at queensu.ca | [F] |
| Mesic low-Arctic birch hummock tundra (Daring Lake): MBC and MBN vary seasonally, decline from winter to late winter, rise during thaw, drop again by spring, and recover by fall to slightly below the previous winter; **"the seasonal pattern in MBN was muted relative to MBC"** (MBC F = 7.6, MBN F = 2.8). Table 1: MBN 0.36 / 0.28 / 0.31 / 0.30 / 0.30 / 0.19 / 0.39 / 0.30 / 0.33 (mg N per g dry soil, chloroform fumigation, not corrected for extraction efficiency); MBC 7.6 / 4.9 / 7.1 / 5.1 / 5.0 / 2.9 / 4.3 / 3.8 / 6.4. **Uncorrected MBC:MBN = 15-21 (my division)**, higher than the global 7-8.6 below. Winter community fungal-dominated; DOC, DON and DIN fall after thaw (plant-microbe competition). | Buckeridge et al. 2013, SBB 65, 338 | [F] |
| Alpine / tundra: a winter-adapted community immobilises N under snow; at snowmelt it dies off (starvation, temperature intolerance), releasing N that plants and the summer community use. | Schmidt & Lipson 2004, Plant and Soil (Feb 2004), doi:10.1023/B:PLSO.0000020933.32473.7e | [A] (abstract on the Springer page) |
| Tundra and taiga soils, laboratory: repeated freeze-thaw reduced microbial biomass by up to about one third, the first cycle taking most; basal respiration down up to 30 %; no specific percentage of cells lysed given. | Schimel & Clein 1996, Soil Biol. Biochem., doi:10.1016/0038-0717(96)00083-1 | [S] |
| Hypo-osmotic shock from meltwater entering through ice channels, with substrate depletion, as a cause of the late-winter biomass decline. | Jefferies et al. 2010, Soil Biol. Biochem., doi:10.1016/j.soilbio.2009.10.008 | [S] (title and abstract synthesis only) |
| Global mean soil microbial biomass C:N:P = **60:7:1** (molar), so C:N about 8.6 | Cleveland & Liptzin 2007, Biogeochemistry 85, 235, doi:10.1007/s10533-007-9132-0 | [S] |
| Xu et al. 2013 (global MBC:MBN about 7.0), Weintraub & Schimel 2005, Kicklighter 2013, Liao 2019, USGS permafrost leachate | only seen as search excerpts; **not used for numbers** | | UNVERIFIED |

Take-aways (my interpretation, flagged):
1. **A thaw pulse of microbial N exists as a biomass crash (43 % of MBC in days, Larsen; a collapse before 0 C, Edwards), but in three of three tundra papers I read the released N does not show up as a large available-N pulse: it is taken up by surviving microbes and roots.** Whether a model should route lysis N to AVLN (the pulse the Calibration expert wants) or straight back to the biomass / ORGN is exactly the uncertain part. Literature supports a small AVLN share.
2. **MBN seasonality is muted compared with MBC** (Buckeridge), about +-30 % over the year (0.19-0.39), so a seasonal N-only pool will be dominated by its constant part. It does not change annual net mineralisation at a steady state (what goes into biomass comes out).
3. **Biomass C:N: global 7-8.6 [S]; the Arctic uncorrected CFE ratio is 15-21 [F, my division]; MIMICS-CN uses 6 and 10 [F].** The Calibration expert's 6-12 is inside the model literature and below the tundra field values (fungal winter community, uncorrected CFE).

## 6. Not found / not opened (so not used)

EDI stream-chemistry data for Imnavait (not authorised); the Hyp.6920 Kuparuk page body; the Edwards 2013 SBB paper; PMC11564215; Weintraub & Schimel 2005; Kicklighter 2013; Liao 2019; Xu 2013 (fetch timed out); CENTURY / DayCent / TEM / Moorhead / MEND / CORPSE primary papers; Kirkby 2011, Lutz 2011, Tipping 2016, Maranger 2018, Rodriguez-Cardona 2021 (cited inside Ma 2025, not opened). Where the search tool returned a synthesis, it is marked [S] and used only as a lead.

## 7. What the review changes

- **DON**: the code already exists in the form the expert proposes. The open questions are (i) its size (observed 0.048 vs closure-sized 0.115 vs section 32.5's 0.17-0.24), (ii) C:N of the lost DOM (12 default vs 32-57 arctic), and (iii) that the observations favour organic over inorganic N loss, which the AVLN-only leaching does not represent.
- **MBN**: structure is well supported (fixed-C:N biomass, a split of dead biomass between recycling and unavailable), but the thaw pulse to AVLN is not supported as a large flux. Gains will be seasonal timing, not annual.
