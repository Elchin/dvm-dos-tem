# Site-dependent flow-path retention (hg_f_conn) in the dvmdostem Hg module: design (no code, no runs)

Branch feat/hg-t3 at 4cc7585f (fork; T3K adopted). Baseline: **T3K** = B2F (config/hg_t2_overlay_B2F.json, hg_f_conn 0.582)
+ hg_t3 1, hg_t3_closure 1, hg_t2_k_meth_proxy 99.97, hg_t2_k_meth_ch4 6324 (WORK_NOTES_hg_t2 §25). Scores: 9 scored bands
9/9, MeHg primary 7/7. Written 2026-11-26. **No compute:** only code reading and a few seconds of post-processing of existing
T3K and W6 outputs (scripts /tmp/fc_traits.py, /tmp/fc_phi.py, /tmp/fc_phi_w6.py on the VM; results copied to
/workspace/hg/fconn/*.json). 0 core-h; T3 ledger unchanged at 0.7731 (total 13.6339). No commits, no pushes. Box copy:
/workspace/hg/fconn/.

## 0. Summary
- **What f_conn does today.** With hg_t2_xpath 1, the share f_conn of the dissolved Hg (and MeHg) leaving the *organic*
  layers by overland flow (including the melt overland share) or lateral drainage reaches the stream. The rest, 1 - f_conn,
  is "retained on the flow path". With deeproute / deepspread it is booked as HG_DOWN into frozen mineral layers below the
  maximum thaw depth, weighted by soil C. One global value (0.582 in B2F/T3K) is used at all sites and in all months. It
  does not touch DOC (hg_doc_fconn 1) or mineral-layer export.
- **Retention is large.** In T3K (last 20 yr) the flow path keeps 0.48 / 0.66 / 0.36 ug/m2/yr at TVC / HPC / Toolik
  proxy. The stream gets 0.67 / 0.92 / 0.50 of organic-layer export, plus 0.21 / 0.06 / 0.22 from mineral layers [derived].
- **The bands barely identify f_conn (§5).** Taking the T3K responses one at a time, every site's feasible f_conn interval
  contains 0.582: TVC about [0, 1], HPC about [0.34, 0.77], Toolik fen about [0, 0.69]. The binding limits are HPC mineral
  Rm (top 1.69) from below and the MeHg export ceiling (50 ng/m2 May-Oct) at HPC and the fen from above. THg export
  (0.2-2.3) constrains it almost nowhere. **Per-site f_conn values would be fitting noise.** With 3 sites this is the
  expected overfit.
- **The static traits barely differ between the sites (§3).** All three cells have drainage_class 1. Slope is 1.7 / 1.6 /
  0.9 deg (Toolik cell 0,0), organic thickness 0.28 / 0.29 / 0.26 m and ALD 0.72 / 0.79 / 0.69 m. A static-trait f_conn
  would give nearly the same value everywhere, so its fitted coefficients would have no data behind them. TWI /
  contributing area, riparian or wetland fraction and distance to stream are **not** in the dvmdostem inputs.
- **Recommended formulation F2 ("flow-path depth", dynamic and model-internal):**
  f_conn(t) = clamp(f_ref x (phi(t) / phi_ref)^b, 0, 1), where phi = z_org / max(z_org, z_thaw(t)) is the share of the
  thawed flow path that lies in organic soil.
  - Supporting literature (§4): permafrost confines flow to the organic-rich active layer, which gives DOC-rich
    stormflow; flow paths deepen into mineral soil as thaw progresses; connectivity peaks early in summer.
  - It uses model state that already exists (organic layer types, monthly thaw depth). It needs no new input, and b = 0
    is bit-identical to today.
  - Read-only estimate at b = 1: f_eff is 0.54 / 0.62 / 0.65 (TVC / HPC / Toolik proxy). THg export moves by -5 / +6 / +8 %.
    The organic-layer May-Jun share rises by 0.14-0.16, toward the freshet goal.
  - Under +8 C (W6), the Hg-weighted phi falls from 0.68 to 0.45 (TVC), 0.73 to 0.56 (HPC) and 0.86 to 0.30 (fen). So F2
    retains much more Hg in a warmer climate than the global constant does. This is the main scientific consequence and
    should be the headline test.
- **Fit only one global scale f_ref (a linear rescale, as for the k's), with b fixed at 1** and scanned {0.5, 1, 2} as a
  sensitivity. Run a leave-one-site-out (LOSO) transfer check. **Adopt only if 9/9 and 7/7 hold.**
- **Cost:** 0.42 core-h expected, cap 0.60, in 5 phases (§7). About 3-4 developer-days.
- **Order with the Toolik C recalibration (§8):** build the switch and pass the identities now. **Do the f_ref/b fit after**
  the Toolik C recalibration, because phi depends on Toolik organic thickness and thaw, and Toolik DOC/RH is a known
  structural miss that f_conn must not absorb.

## 1. Current state (include/HgTracer.h at 4cc7585f)
| piece | where | what it does |
|---|---|---|
| switches / params | l.335-350 | hg_t2_xpath (0), hg_f_conn (default 1.0), hg_t2_deeproute, hg_f_deep (1.0), hg_z_deep (1.0 m), hg_t2_deepspread |
| hg_t2 preset | `t2_preset_` l.452-458 | xpath 1, f_conn 0.53419, deeproute 1, f_deep 1, z_deep 1.5, deepspread 1, thawrel 1 |
| B2F / T3K overlay | config/hg_t2_overlay_B2F.json | **hg_f_conn 0.582** (D4V1 refit, WORK_NOTES §19.4, with kd_org 3.296) |
| parse / dependencies | l.579, l.603-604, l.661-663, l.694-696 | f_conn in [0, 1]; xpath needs hg_t2 + t2_diss; deeproute needs xpath; deepspread needs deeproute |
| share used | `diss_transport_` l.1160-1162 | lm = first mineral layer; fcx = f_conn if xpath and lm > 0, else 1 (no mineral layer: no retention) |
| receiving layer | l.1178-1190 | deeproute: share f_deep goes to the layer containing z_deep; deepspread: the frozen layers below zmax (top >= zmax), by soil C |
| retain / retain_m | l.1192-1215 | retained Hg(II) to lm / ld / spread, booked as HG_DOWN; MeHg retained "where the Hg goes" (M2 item 2) |
| application | l.1327-1331 | in the daily loop, **after** the Hg:DOC cap: for organic layers l < lm, ov and lat lose (1 - fcx); MeHg mov / mla too; vertical flux `out` untouched |
| DOC link | `doc_fconn` l.897-901 | DOC export share = hg_doc_fconn (B2F 1 = DOC not retained); -1 = use the Hg f_conn |
| thaw state | `thaw_depth` l.1113, `thaw_track` l.1128 | monthly maximum of the daily thaw depth (contiguous thawed zone from the top); zmax / zpf in the restart (hg_thaw) |
| daily water table | Cohort.cpp l.1458 (hg_dwt[31], Hg-only copy) | used by the MeHg satd driver; not passed to diss_transport_ |

**Hydrology traits in the host model:**
- drainage_type (Soil_Env.cpp l.964) only switches free bottom drainage: baseflow 0 if poorly drained.
- cell_slope enters Richards perched lateral drainage as sin(slope) (Richards.cpp l.352, l.400).
- topo tpi and aspect are read but not used by the hydrology. At these sites they are used only by fire, through slope.

**History of the value (WORK_NOTES_hg_t2):**
- E6 near-optimal set: f_conn 0.35-0.73-0.98, **correlation with kd_org 0.94** (§6). The export path and the Kd
  substitute for each other.
- 5c Jacobian: f_conn moves only export and Rm (§8).
- 5d: 0.53419.
- D4V1: 0.582, set together with kd_org 3.296 to restore TVC export (§19.4).
- §8 decision 5 already flagged "a single value for all sites, no site or hydrology dependence".

**What it trades against:**
1. **kd_org.** Both lower dissolved export. kd_org also raises organic Ro, while f_conn with the deep route does not (P5G
   to P5J: Ro unchanged at all sites).
2. **fd** (re-emitted share). fd sets Ro and Rm at TVC / HPC. The deep route adds mineral Hg, and HPC Ro (>= 0.29) vs
   HPC Rm (<= 1.69) is the binding pair (§8).
3. **k_meth.** MeHg export scales roughly as k x f_conn (organic-layer MeHg export is retained the same way), and %MeHg
   fixes k. So f_conn changes move the MeHg export bands, and the k's must follow.
4. **DOC export.** It is not coupled in B2F (doc_fconn 1). The Hg:DOC export ratio (goal 0.2-0.45 ng/mg) therefore scales
   roughly with f_conn, while DOC export (1-5 g C/m2/yr) does not move.

## 2. Read-only numbers (T3K last 20 yr; ug/m2/yr unless noted)
| quantity | TVC | HPC | Toolik proxy | Toolik fen (CH4) |
|---|---|---|---|---|
| THg export (scored, 0.2-2.3) | 0.875 | 0.983 | 0.713 | 0.775 |
| organic-layer export after retention (HG_ORGEXP) | 0.666 | 0.922 | 0.497 | 0.559 |
| retained on the flow path = ORGEXP (1 - f) / f [derived] | 0.478 | 0.662 | 0.357 | 0.402 |
| mineral-layer export = export - ORGEXP [derived] | 0.209 | 0.062 | 0.216 | 0.216 |
| HG_DOWN (retention + percolation to mineral) | 1.79 | 1.00 | 0.85 | 0.91 |
| DOC export g C/m2/yr | 2.16 | 2.88 | 0.58 | 0.60 |
| QRUNOFF / QDRAINAGE mm/yr | 156 / 62 | 70 / 30 | 217 / 19 | 219 / 17 |
| organic thickness (types 0-2) m | 0.279 | 0.288 | 0.262 | 0.261 |
| ALD m | 0.72 | 0.79 | 0.69 | 0.68 |
| water table m (output only at Toolik) | n/a | n/a | 0.061 | 0.061 |
| phi, Hg-export-weighted (§6 F2) | 0.641 | 0.709 | 0.761 | 0.778 |
| phi by month May / Jun / Jul / Aug / Sep | 1 / 1 / 0.64 / 0.48 / 0.43 | 1 / 1 / 0.73 / 0.46 / 0.40 | - / 1 / 0.67 / 0.43 / 0.38 | - / 1 / 0.68 / 0.43 / 0.38 |
| organic-layer export share in May-Jun | 0.31 | 0.44 | 0.50 | 0.53 |
| Ro / Rm (scored 0.29-0.41 / 0.97-1.69) | 0.403 / 1.304 | 0.300 / 1.591 | 1.058 (report) / 1.480 | - |
| MeHg export May-Oct ng/m2 (2-50) | 23.3 | 38.1 | (proxy 7.6) | 42.2 |

How phi was computed: phi is taken from monthly TLAYER > 0 thaw depth, LAYERDZ and LAYERTYPE. It is weighted by
HG_ORGEXP. phi = 1 is assumed in months with flow over frozen ground (melt overland). Code would use `thaw_depth` (the
monthly maximum), so its values will be slightly lower.

W6 (+8 C ramp vs control, last 20 yr, T3K), Hg-weighted phi and May-Jun share:

| | TVC ctl / w8 | HPC ctl / w8 | fen ctl / w8 |
|---|---|---|---|
| phi | 0.68 / 0.45 | 0.73 / 0.56 | 0.86 / 0.30 |
| organic-layer May-Jun share | 0.32 / 0.24 | 0.47 / 0.28 | 0.45 / 0.37 |

## 3. Candidate traits: what dvmdostem has per cell and what is missing
| trait | in the inputs / state? | TVC / HPC / Toolik (cell 0,0) | usable for f_conn? |
|---|---|---|---|
| drainage_class (drainage.nc) | yes, static 0/1 | 1 / 1 / 1 (Toolik grid: 28 cells 0, 72 cells 1) | weak. In the host model it only switches bottom free drainage, and P3 (§27) showed class 0 barely changes WT or flows at Toolik. As a multiplier it would be an untested assumption |
| slope (topo.nc) | yes, static, deg | 1.72 / 1.64 / 0.88 (grid 0.23-2.00) | already in Richards lateral drainage (sin slope). A second slope factor double-counts, and the direction for retention is ambiguous (faster transit vs more hillslope contact) |
| TPI (topo.nc) | TVC / HPC only | 0.165 / 0.433 / absent | missing at Toolik; one value per site, so it is collinear with the site |
| aspect, elevation | yes | 134 / 193 / 290 deg; 85 / 164 / 748 m | no process link to retention |
| soil texture | yes, static | clay 37 / 11 / 8 % | mineral sorption capacity is already in the mineral Kd; a texture factor is possible but has no Hg-specific magnitude |
| CMT (vegetation.nc) | yes | 51 / 1 / 6 | a class table = a site factor (one site per class) |
| organic-layer thickness | prognostic (layer types) | 0.28 / 0.29 / 0.26 m | yes, inside phi |
| thaw depth / ALD | prognostic (`thaw_depth`, zmax) | 0.72 / 0.79 / 0.69 m | yes, inside phi; responds to warming |
| water table | prognostic (d_sois.watertab; hg_dwt in Cohort) | not output at TVC/HPC; 0.06 m Toolik | yes (F2b); needs passing the daily WT into Flux |
| overland / lateral split | prognostic (QRUNOFF, QDRAINAGE) | 0.71 / 0.70 / 0.92 overland | possible, but it is already how the Hg leaves |
| TWI / upslope area, flow length, distance to stream | **no** | - | needs a new DEM-derived input (topo variable). Not now (no input changes) |
| riparian / wetland / peatland fraction of the catchment | **no** | - | the strongest literature predictor for MeHg (Grigal 2002; Kolka 1999), but it needs a new input or a sub-grid tile |
| sub-grid permafrost extent | **no** (single column) | - | no |

## 4. Literature (every DOI resolved via Crossref, 26 Nov 2026; claims from abstracts or public pages only)
**Connectivity and topography as controls:**
- Bishop et al. (2020) list "topography and hydrological connectivity" as master variables for the THg and MeHg response to
  land disturbance.
- Beven & Kirkby (1979) derive the variable contributing area (TOPMODEL) from topographic structure. This is the basis of
  a TWI form (F3).
- Laudon et al. (2011), Krycklan:
  - in small homogeneous catchments, hydrological functioning is the first-order control on DOC temporal variability;
  - in larger catchments the proportion and connectivity of wetland vs forest elements controls it.

**Permafrost confines flow to the organic active layer:**
- MacLean et al. (1999): permafrost "prevented deep percolation of water and generated stormflows rich in DOC", giving
  higher DOC fluxes in the high-permafrost basin.
- Petrone et al. (2006), three Alaskan catchments with 53 / 18 / 4 % permafrost:
  - permafrost "constrained water flow to the active layer, resulting in higher DOC" flux;
  - the active layer drives the late-summer DOC release, and a deeper active layer "may increase N and C loss".
- Walvoord & Kurylyk (2016): permafrost is a primary control on flowpaths and connectivity, and thaw alters them.

**Flow path depth and season:**
- Quinton & Marsh (1999), tundra hillslopes:
  - subsurface flow through the highly conductive upper peat dominates;
  - with the water table in the upper peat, the near-stream thick peat "offered little attenuation" and the source area
    was large;
  - with the water table in the lower peat, the source area was small.
  - This directly supports a water-table / organic-depth form (F2, F2b).
- Koch et al. (2013), boreal catchment on continuous permafrost:
  - flow paths deepen as the active layer thaws;
  - soil-stream connectivity was greatest early in summer and after a flood;
  - but late-season mineral flow paths "may maintain high C export".
- Dittman et al. (2010): at high flow, flow paths shift from mineral soil to upper horizons, and Hg and DOC both rise with
  discharge.
- Thompson et al. (2023), discontinuous permafrost:
  - the mixed catchment shows concentration rising with discharge ("flushing of near-surface, organic-rich flow paths");
  - the peatland catchment does not, and storage thresholds control its runoff.
- Striegl et al. (2005): a decrease in discharge-normalised Yukon DOC export in summer-autumn (title claim). This is
  consistent with deeper, mineral flow paths retaining DOC.

**Wetland and riparian zones (direction caveat):**
- Grigal (2002):
  - stream Hg output is about 2 ug/m2/yr against about 38 in throughfall plus litterfall;
  - DOC and particulates carry Hg;
  - MeHg flux has "a strong positive relationship" with wetland area.
- Kolka et al. (1999), five upland/peatland watersheds:
  - HgT transport was 0.70-2.82 ug/m2/yr;
  - POC is 10-20 % of the OC transported but carries 52-80 % of HgT;
  - peatland area is a promising predictor.
- Lidman et al. (2017): organophilic elements rise up to 60x from upslope mineral soil into the riparian zone, because of
  higher TOC. Riparian peat can be a **source**, not only a sink, for organically bound Hg. That limits how literally
  "retention" can be read.
- Mitchell, Branfireun & Kolka (2008): MeHg hot spots (pore-water %MeHg > 22 %) sit at the upland-peatland interface.
- Connon et al. (2014): permafrost thaw raised connectivity between runoff-producing and runoff-transmitting land covers
  (Liard Valley runoff +112-160 mm, 1996-2012). In discontinuous permafrost, thaw can therefore *increase* connectivity,
  the opposite of the F2 sign. This is a regime caveat for F2.
- Schuster et al. (2011), Yukon:
  - Hg yield 5.17 ug/m2/yr, 90 % particulate;
  - DOC and POC explain 81 % and 50 % of the export variance.
  - The model has no particulate path, so f_conn also absorbs a missing-POC error.

**Model precedent:** Futter et al. (2012), INCA-Hg. Flow-path retention is the existing 1-D stand-in in the code comment.

**What the literature does not give:**
- No study gives a numeric f_conn, or a retention fraction per unit of thaw depth or slope, for tundra/boreal Hg.
- The sign of the thaw effect is regime-dependent: retention with deeper mineral flow paths (Striegl 2005; Koch 2013,
  late season; Walvoord & Kurylyk 2016) vs more connectivity in thawing discontinuous permafrost (Connon 2014).
- So the shape and sign can be literature-motivated, but **no magnitude is**. b must be scanned, not taken from a paper.

## 5. Identifiability with 3 sites and the existing bands
Feasible f_conn per site, one at a time, holding the other T3K parameters fixed [derived]:
- **THg export (0.2-2.3):** E(f) = E_min + f x ORGEXP / 0.582. TVC 0.21 + 1.14 f; HPC 0.06 + 1.58 f (needs f >= 0.09);
  Toolik 0.22 + 0.85 f. Effectively unconstrained.
- **MeHg export (2-50 ng):** upper bound if MeHg export scales with f, i.e. all of it is organic-layer export. That is an
  upper estimate of the sensitivity. HPC f <= 0.582 x 50 / 38.1 = 0.76; fen f <= 0.69; TVC f <= 1.25.
- **Rm (0.97-1.69), deep route:** P5G (f = 1) to P5J (f = 0.6, deep) gives Rm +17 / +11 / +8 % (TVC / HPC / Toolik), Ro
  unchanged.
  - Per unit (1 - f) that is d ln Rm = 0.39 / 0.25 / 0.19 (P5-era structure, a proxy).
  - With T3K HPC Rm at 1.591, HPC needs f >= about 0.34. TVC and Toolik are unconstrained.
- **Hg:DOC export ratio goal (0.2-0.45 ng/mg; reported, not scored):** TVC f in [0.31, 0.93], HPC [0.35, 0.83].
- **Freshet share goal (May-Jun 0.35-0.60; reported):** insensitive to a constant f, but sensitive to the F2 shape b.

| site | feasible f (scored) | adding the goals | T3K |
|---|---|---|---|
| TVC | [0, 1] | [0.31, 0.93] | 0.582 |
| HPC | [0.34, 0.76] | [0.35, 0.76] | 0.582 |
| Toolik fen / proxy | [0, 0.69] / [0, 1] | - | 0.582 |

Consequences:
1. **The data cannot tell a constant from a trait model.** A per-site fit would just move each site to an arbitrary point
   inside a wide interval. The only parameter worth fitting is one global scale.
2. **f_ref and kd_org are collinear (E6 r = 0.94), and so are f_ref and k_meth** (MeHg export). Fix kd_org, fd and dlogkd.
   Refit f_ref, then the k's only if %MeHg or MeHg export leave their bands.
3. **Fix b a priori (1) and scan it.** Its only data-facing constraint is the freshet share. Estimated organic-layer May-Jun
   share at b = 1: TVC 0.31 to 0.47, HPC 0.44 to 0.59, Toolik 0.50 to 0.64-0.67. At b = 2: HPC 0.67, Toolik 0.72-0.74,
   above the 0.60 goal. So **b <= about 1-1.5** is the plausible range.
4. **Leave-one-site-out (LOSO) check (P2, offline from the P1 Jacobian plus one verification set):**
   - For each held-out site, fit f_ref (b = 1) on the other two. The target is today's T3K export and MeHg export,
     i.e. the centre of the current solution, in log space.
   - Predict the held-out site's THg export, MeHg export, Rm and May-Jun share.
   - **Pass:** all held-out values stay in their bands, and the held-out error of F2 is no worse than the constant-f
     LOSO error.
   - Expected outcome: a near-tie, because phi spans only 0.64-0.78 across sites.
   - LOSO tests that F2 is not *worse* at transfer; it cannot prove that F2 is better. The real test of F2 is out of
     sample: the warming response, and later any site with an Hg stream record.
5. **Extra report-only checks:**
   - Toolik drainage cells c00 / c02 (P3 setup), giving the trait spread within one climate;
   - the Hg:DOC export ratio;
   - export-weighted f_eff;
   - the seasonal f_conn cycle.

## 6. Formulations
- **F0, status quo:** one global f_conn (0.582).
- **F1, static trait multipliers:** f = f_ref x m_drain(class) x m_slope(slope) x m_CMT(class).
  - All inputs exist (TPI does not at Toolik).
  - No Hg magnitude is known for any factor, the traits nearly coincide at the 3 sites, slope double-counts with Richards,
    and the CMT factor equals a site factor.
  - Use: sensitivity / regional what-if only.
- **F2, flow-path depth (recommended):** f(t) = clamp(f_ref x (phi(t) / phi_ref)^b, 0, 1).
  - phi = z_org / max(z_org, z_thaw). z_org is the bottom of the last organic layer (types 0-2, from the Snap); z_thaw is
    `thaw_depth(b, f)` of the month. phi = 1 when frozen (overland / melt flow is on top).
  - phi_ref = 0.704 (fixed constant, the pooled T3K Hg-weighted mean) keeps f_ref = 0.582 meaning "today's mean".
  - b = 0 reproduces F0 bitwise.
  - Mechanism: once the thaw reaches the mineral soil, lateral water leaving the organic layers is more likely to pass
    mineral soil before reaching the stream.
  - Evidence: Petrone 2006, MacLean 1999, Koch 2013, Quinton & Marsh 1999, Dittman 2010, Striegl 2005.
  - Responds to the host model's own thaw, so warming, regional grids and fire (organic-layer loss) change it without
    new inputs.
- **F2b, water-table variant:** phi_wt = clamp((z_org - z_wt) / z_org, 0, 1), the saturated share of the organic layer,
  from the daily water table (Quinton & Marsh 1999).
  - It needs hg_dwt passed into Flux.
  - At Toolik WT is about 0.06 m with z_org 0.26 m, so phi_wt is about 0.77, the same as the thaw phi. TVC/HPC WT is
    not output yet.
  - Use: sensitivity mode 2.
- **F3, TWI / contributing area (TOPMODEL):** f from the local TWI against a catchment reference. It needs a new
  DEM-derived input (no input changes in this scope). Deferred.
- **F4, DOC-tied retention:** hg_doc_fconn -1 (the same share for DOC).
  - DOC export would fall by about 42 %: TVC 2.16 to about 1.25 and HPC 2.88 to about 1.67, both still in 1-5. Toolik
    0.58 to about 0.34 is already below the band.
  - This changes the DOC fit (D2, offline at fconn 1) and the Hg:DOC cap inputs.
  - Mechanistically appealing, since Hg moves with DOC, but it is a DOC recalibration. Keep for after the Toolik C recal.

Read-only first-order effect of F2 (monthly organic export x f(phi_m) / 0.582; mineral export fixed):

| b | f_eff TVC / HPC / TLK proxy / fen | THg export change TVC / HPC / TLK proxy / fen | organic-layer May-Jun share TVC / HPC / TLK proxy |
|---|---|---|---|
| 0 (F0) | 0.582 all | 0 | 0.31 / 0.44 / 0.50 |
| 0.5 | 0.55 / 0.59 / 0.61 / 0.61 | -4 / +1 / +3 / +4 % | 0.38 / 0.52 / 0.58 |
| **1** | **0.54 / 0.62 / 0.65 / 0.66** | **-5 / +6 / +8 / +9 %** | **0.47 / 0.59 / 0.64** |
| 2 | 0.52 / 0.65 / 0.69 / 0.71 | -8 / +12 / +13 / +16 % | 0.59 / 0.67 / 0.72 |

Under W6 +8 C at b = 1, f_eff relative to the control drops by about (0.45/0.68) = -34 % (TVC), -23 % (HPC) and
-65 % (fen) [derived from §2]. Warming-era Hg export and MeHg export would be markedly lower than with F0. Whether that is
right is exactly the regime question in §4 (Connon 2014 vs Striegl 2005).

## 7. Switches, tests, phases
### 7.1 Switches (all default off; need hg_t2 1, hg_t2_xpath 1)
- `hg_t2_fconn_trait` 0/1. 1 makes f_conn = clamp(hg_f_conn x (phi / hg_fconn_phiref)^hg_fconn_b, hg_fconn_min,
  hg_fconn_max), computed once per month in `diss_transport_` before the daily loop. It replaces fcx. retain / retain_m and
  deeproute / deepspread are unchanged.
- `hg_fconn_mode`: 1 = thaw-path phi (default), 2 = water-table phi_wt (needs the daily WT in Flux), 3 = static slope
  factor (sin slope / sin hg_fconn_slope_ref)^b (sensitivity only).
- `hg_fconn_b`, default 0. **With b = 0 the result is identical to off even with the switch on.**
- `hg_fconn_phiref` 0.704, `hg_fconn_min` 0, `hg_fconn_max` 1.
- `hg_doc_fconn -1` keeps using the static hg_f_conn. Any DOC tie is F4, a later decision.
- **New outputs (only with the switch on):** HG_FCONN (monthly f used), HG_FCPHI (monthly phi), HG_RETAIN (retained Hg
  of the month; today it is inside HG_DOWN).
- **No restart change:** phi is computed from the current month's state.
- **Validation:** b in [0, 4]; phiref in (0, 1]; min <= max; mode 2 needs the WT feed; the switch needs xpath.

### 7.2 Tests
- **Unit:**
  - switch off and switch on with b = 0 are bitwise identical to F0 (column state after a month);
  - phi = 1 when z_thaw <= z_org or frozen, and phi = z_org / z_thaw otherwise;
  - the clamp holds;
  - lm < 0 (no mineral layer) gives no retention, as today;
  - mass balance HG_BALERR <= 1e-9 and MeHg balance with the closure;
  - mode 2 with WT above or below the organic bottom;
  - parse / dependency errors.
- **Integration:**
  - T3K-off and T3K + switch at b = 0 both bitwise equal T3K (all NetCDF variables, 8 groups);
  - the Hg-off 8-case production check passes (cmp to binR);
  - 585+ unit cases keep the same 8 known xfails.
- **Adoption bar:** 9/9 scored and MeHg 7/7 for the adopted configuration, with the THg balance unchanged. Otherwise
  report and do not adopt.

### 7.3 Phases (test runs n <= 75, <= 4 cores; builds -j1/-j2; all on calib-elchin via vm.sh)
Unit costs from LEDGER: a 4-case set is about 0.05 core-h; a W6 75-yr block (TVC, HPC, fen ctl + w8) is about 0.08
(T3 P4: 0.0817); a fresh Toolik cell spin-up (pr 100 + eq 1000) is about 0.10 per cell (T3 P3).

| phase | content | runs | core-h |
|---|---|---|---|
| F-P0 | code + unit tests; identities: switch off, switch on b = 0 (vs T3K), Hg-off prod | 2 sets + prod | 0.12 |
| F-P1 | b = 1 at f_ref 0.582 (1 set); f_ref linear rescale to T3K mean export / MeHg export + verification (1 set); b {0.5, 2} offline from the b = 1 response, verified only if adoption is in doubt (0-1 set) | 2-3 sets | 0.12 |
| F-P2 | LOSO offline from P1 (0); one verification set at the LOSO-worst f_ref | 1 set | 0.05 |
| F-P3 | warming: W6 TVC / HPC / fen ctl + w8 with F2 b = 1 vs T3K (existing) | 1 W6 block | 0.08 |
| F-P4 (optional) | Toolik drainage cells c00 / c02 with F2 (sp 15 + tr 75), from **copies** of the T3D stage-A restart-eq read-only (needs your OK), else skipped. Fresh spin-ups would cost 0.23 and break the cap | 2 cells | 0.05 |
| docs | WORK_NOTES §28+, figures, ledger line "PHASE FCONN" | 0 | 0 |
| **total** | | | **0.42 expected; cap 0.60** |

Stop rules:
- If any identity fails, stop before P1.
- If b = 1 plus the f_ref rescale cannot hold 9/9 and 7/7, report and keep F2 as a sensitivity (b = 0 stays the default).
- If LOSO fails at any held-out site, report and do not adopt.
- Before each phase, check used + phase estimate <= cap.

## 8. Interaction with the later Toolik carbon recalibration (order of operations)
Why the order matters:
- Toolik organic-layer RH is 29 g C/m2/yr (TVC 197, HPC 180; §19.3). That makes Toolik DOC export (0.58-0.68) a known
  structural miss below the 1-5 band.
- Toolik Ro (1.06) and the Hg:DOC ratio (0.86) are report-only for the same reason.
- A C recalibration will change Toolik organic thickness, the thaw depth (insulation) and possibly the water table. That
  moves phi and the Hg pools.
- Fitting f_ref (or b) before it would let the flow-path parameter absorb a carbon error at the site that pins the upper
  f limit (fen MeHg export ceiling).

Recommended order:
1. **Now:** F-P0, the switch with identities at b = 0. No calibration; adopt nothing.
2. **Toolik C recalibration** (separate approval). Hg in diagnostic mode; C, DOC and hydrology bands only.
3. Re-run T3K on the recalibrated Toolik and re-score (expected drift: Toolik Rm, export, fen %MeHg, MeHg export).
   Refit only k_ch4 if the fen %MeHg leaves its band.
4. Recompute phi_ref from the new pooled phi (read-only).
5. F-P1 / F-P2 (f_ref rescale, b scan, LOSO), then F-P3 warming.
6. Only then consider F4 (DOC-tied retention), because it needs the recalibrated Toolik DOC.

If the C recalibration is far off, F-P1 can run on today's Toolik as a provisional fit, labelled provisional and not
adopted. That costs the 0.12 core-h twice.

## 9. Design choices for Elchin (recommendation in bold)
- **FC1 Formulation:** **F2 thaw-path phi, dynamic and model-internal**. Alternatives: F2b water table (sensitivity mode),
  F1 static multipliers (sensitivity only), F3 TWI (deferred; needs a new input), F0 keep the constant.
- **FC2 Shape and sign:** **power law (phi / phi_ref)^b, retention rising as thaw deepens into mineral soil; b = 0
  identity.** The opposite-sign regime (thaw raising connectivity; Connon et al. 2014) is not represented, and this is
  documented.
- **FC3 b:** **fixed at 1, scanned {0.5, 2} offline; not fitted.** The freshet share goal (<= 0.60) bounds it at about
  <= 1-1.5.
- **FC4 phi_ref:** **constant 0.704 (pooled T3K), recomputed once after the Toolik C recalibration**, so f_ref keeps
  today's meaning.
- **FC5 Time step:** **monthly phi from the existing `thaw_depth` (monthly maximum)**. A daily phi from d_liq/d_ice is
  more faithful at the freshet; it is a later option.
- **FC6 What it acts on:** **Hg(II) and MeHg organic-layer overland + lateral export (as now); DOC stays unretained
  (hg_doc_fconn 1).** F4 (DOC-tied) comes after the Toolik C recalibration.
- **FC7 Static traits** (drainage class, slope, TPI, texture, CMT): **not in the formula; reported as covariates only**.
  Reasons: no magnitude in the literature, near-identical at the sites, slope double-counted, CMT = site.
- **FC8 Calibration:** **refit only the global scale f_ref (linear rescale on export and MeHg export); kd_org, fd and
  dlogkd fixed; k's refit only if %MeHg or MeHg export leave the band.** No per-site f_conn values.
- **FC9 Validation:** **LOSO (pass = held-out site in all bands and no worse than constant-f LOSO) plus the Toolik
  drainage-cell spread (optional P4) plus the W6 warming contrast as the headline.**
- **FC10 Order:** **switch and identities now; fit after the Toolik C recalibration** (§8).
- **FC11 Budget:** **0.42 core-h expected, cap 0.60, own ledger line "PHASE FCONN"; P4 only with copied restarts (your
  OK).**
- **FC12 Identity and adoption bar:** **off == T3K bitwise and switch on with b = 0 == T3K bitwise; adopt only with 9/9
  and 7/7**, otherwise report.

## 10. Key uncertainties and data gaps
- **No Hg (or MeHg) stream measurements from the TVC, HPC or Toolik catchments tied to these cells.** The export bands are
  literature ranges, not site observations, so f_conn is bounded but not measured.
- **The sign of the thaw effect on connectivity is regime-dependent** (§4). F2 encodes one regime: retention rising with
  deeper mineral flow paths.
- **No particulate Hg path.** Most large-river Hg export is particulate (Schuster 2011: 90 %; Kolka 1999: POC carries
  52-80 %). f_conn currently absorbs part of that structural gap.
- **Riparian peat can enrich organophilic elements** (Lidman 2017). "Retention" may be partly the wrong sign at
  peat-lined streams.
- **No TWI / contributing area, riparian or wetland fraction, or flow length in the inputs.** Adding any of them is an
  input change, out of scope now.
- **Proxies:** the Rm response is a P5-era Jacobian proxy. The MeHg-export response assumes all MeHg export is
  organic-layer export, an upper bound. Both should be refreshed by the F-P1 runs.
- **Water table** is not output at TVC/HPC, so F2b cannot be evaluated read-only there.
- **Fen W6:** hydrology collapses under +8 C (ALD 4.9 m) and the control drifts upward from CO2/CH4 (§26). F2 at the fen
  under warming inherits both problems.

## 11. References (DOIs checked against Crossref, 26 Nov 2026; abstract text from OpenAlex / publisher pages; login-walled full texts not read)
- Beven, K. J. & Kirkby, M. J. (1979) A physically based, variable contributing area model of basin hydrology. Hydrol. Sci.
  Bull. 24, 43-69. https://doi.org/10.1080/02626667909491834
- Bishop, K., Shanley, J. B., Riscassi, A., de Wit, H. A. et al. (2020) Recent advances in understanding and measurement of
  mercury in the environment: Terrestrial Hg cycling. Sci. Total Environ. 721, 137647.
  https://doi.org/10.1016/j.scitotenv.2020.137647
- Connon, R. F., Quinton, W. L., Craig, J. R. & Hayashi, M. (2014) Changing hydrologic connectivity due to permafrost thaw in
  the lower Liard River valley, NWT, Canada. Hydrol. Process. 28, 4163-4178. https://doi.org/10.1002/hyp.10206
- Dittman, J. A., Shanley, J. B., Driscoll, C. T., Aiken, G. R. et al. (2010) Mercury dynamics in relation to dissolved
  organic carbon concentration and quality during high flow events in three northeastern U.S. streams. Water Resour. Res.
  46 (2009WR008351). https://doi.org/10.1029/2009WR008351
- Futter, M. N., Poste, A. E., Whitehead, P. G. & Dillon, P. J. (2012) Using the INCA-Hg model of mercury cycling to simulate
  total and methyl mercury concentrations in forest streams and catchments. Sci. Total Environ. 424, 219-231.
  https://doi.org/10.1016/j.scitotenv.2012.02.048
- Grigal, D. F. (2002) Inputs and outputs of mercury from terrestrial watersheds: a review. Environ. Rev. 10, 1-39.
  https://doi.org/10.1139/a01-013
- Koch, J. C., Runkel, R. L., Striegl, R. & McKnight, D. M. (2013) Hydrologic controls on the transport and cycling of carbon
  and nitrogen in a boreal catchment underlain by continuous permafrost. J. Geophys. Res. Biogeosci. 118, 698-712.
  https://doi.org/10.1002/jgrg.20058
- Kolka, R. K., Grigal, D. F., Verry, E. S. & Nater, E. A. (1999) Mercury and organic carbon relationships in streams draining
  forested upland/peatland watersheds. J. Environ. Qual. 28, 766-775. https://doi.org/10.2134/jeq1999.00472425002800030006x
- Laudon, H., Berggren, M., Ågren, A., Buffam, I. et al. (2011) Patterns and dynamics of dissolved organic carbon (DOC) in
  boreal streams: the role of processes, connectivity, and scaling. Ecosystems 14, 880-893.
  https://doi.org/10.1007/s10021-011-9452-8
- Lidman, F., Boily, Å., Laudon, H. & Köhler, S. J. (2017) From soil water to surface water - how the riparian zone controls
  element transport from a boreal forest to a stream. Biogeosciences 14, 3001-3014. https://doi.org/10.5194/bg-14-3001-2017
- MacLean, R., Oswood, M. W., Irons, J. G. & McDowell, W. H. (1999) The effect of permafrost on stream biogeochemistry: a case
  study of two streams in the Alaskan (U.S.A.) taiga. Biogeochemistry 47, 239-267. https://doi.org/10.1007/BF00992909
- Mitchell, C. P. J., Branfireun, B. A. & Kolka, R. K. (2008) Spatial characteristics of net methylmercury production hot
  spots in peatlands. Environ. Sci. Technol. 42, 1010-1016. https://doi.org/10.1021/es0704986
- Petrone, K. C., Jones, J. B., Hinzman, L. D. & Boone, R. D. (2006) Seasonal export of carbon, nitrogen, and major solutes
  from Alaskan catchments with discontinuous permafrost. J. Geophys. Res. Biogeosci. 111 (2005JG000055). https://doi.org/10.1029/2005JG000055
- Quinton, W. L. & Marsh, P. (1999) A conceptual framework for runoff generation in a permafrost environment. Hydrol.
  Process. 13, 2563-2581. https://doi.org/10.1002/(SICI)1099-1085(199911)13:16<2563::AID-HYP942>3.0.CO;2-D
- Schuster, P. F., Striegl, R. G., Aiken, G. R., Krabbenhoft, D. P. et al. (2011) Mercury export from the Yukon River Basin
  and potential response to a changing climate. Environ. Sci. Technol. 45, 9262-9267. https://doi.org/10.1021/es202068b
- Striegl, R. G., Aiken, G. R., Dornblaser, M. M., Raymond, P. A. & Wickland, K. P. (2005) A decrease in discharge-normalized
  DOC export by the Yukon River during summer through autumn. Geophys. Res. Lett. 32 (2005GL024413).
  https://doi.org/10.1029/2005GL024413
- Thompson, L. M., Low, M., Shewan, R., Schulze, C. et al. (2023) Concentrations and yields of mercury, methylmercury, and
  dissolved organic carbon from contrasting catchments in the discontinuous permafrost region, western Canada. Water
  Resour. Res. 59, e2023WR034848. https://doi.org/10.1029/2023WR034848
- Walvoord, M. A. & Kurylyk, B. L. (2016) Hydrologic impacts of thawing permafrost - a review. Vadose Zone J. 15(6), 1-20.
  https://doi.org/10.2136/vzj2016.01.0010

Numbers marked [derived] are my arithmetic on model outputs or quoted values. Model-side history is from WORK_NOTES_hg_t2
§6, §8, §9, §19, §25-27 at 4cc7585f.
