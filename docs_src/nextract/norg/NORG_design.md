# NORG: organic-N uptake from a labile organic-N pool (option d), paired with n_uptake_shared_cap=3

Design only. No runs and no physics code changes. Written by TEM-dev on 2026-11-27 (ET) on feat/hg-nextract (wt at fd92e7e3), after §40.
- Gates: Calibration-expert's reply to Elchin (section 9).
- Evidence: WORK_NOTES_hg_t2 §36-§40, figures hg_t2_fig80-83.
- Line numbers refer to `~/tem-dev/nextract/wt` at fd92e7e3. prod_wt has the same functions and the same mode-2/3 code, with offsets.

**Calibration of record.** X3 fl0.03 stays the CMT06 calibration of record. Adopting mode 3 + NORG would need a CMT06 Stage B recalibration later; that is Elchin's call. Nothing here changes any parameter of record or anything in repo `parameters/`.

## 0. Summary of the recommendation

- **New switch.** Add `model_settings.n_org_uptake` (0 = off, the default; 1 = on), only allowed together with `n_uptake_shared_cap = 3`.
- **Uptake.** Each vascular PFT gets a second, parallel uptake term from a **labile organic-N pool (LON)**. LON is derived from existing state, so no new prognostic pool and no restart change:

  `LON_l = ORGN_l · (RAWC_l + SOMA_l) / (RAWC_l + SOMA_l + SOMPR_l + SOMCR_l)`

  - The rate follows a Michaelis-Menten form on the LON concentration, like the mineral `getNuptake`.
  - Temperature: Q10 on rooted-layer soil temperature, zero in frozen layers.
  - Access: per-PFT access factor a_p (graminoids direct, Decid via mycorrhizae).
  - Bound: total over PFTs ≤ φ_max · LON_l per layer per month.
- **Fluxes.** The organic part is booked as its own per-layer extraction `nextract_org[l]`. It is debited from ORGN_l in `Soil_Bgc::deltastate` (not from AVLN, not from bulk ORGN beyond the LON bound) and reported as a new output **NUPTAKEORG**. There is no hidden give-up: the bound is applied before integration.
- **Interaction with mode 3.**
  - The mineral per-layer budget (0.95 · AVLN, `nushare::scaleLayers`) is unchanged.
  - Organic headroom is used **first to back-fill each PFT's mineral cut** and **second to repay its N debt**. Only the remainder goes to `debitBounded`, then to the debt.
  - With enough organic supply the debt stays at 0, which is a gate.
- **Parameters.** Five scalars plus one per-PFT vector, read from a **new** per-CMT file `cmt_norg.txt` pointed to by `model_settings.n_org_param_file`. The file lives outside repo `parameters/`.
  - CMTs not listed, or with all a_p = 0, take the bit-identical path even when `n_org_uptake=1`. HPC/TVC stay identical unless Elchin opts them in.
- **Main finding from existing data (fig 83).** The gates "total uptake ≈ 2.33" and "graminoid organic share ≤ 70%" can only both hold if net mineralisation is **≥ 0.70 g N m⁻² yr⁻¹**.
  - That is inside the 0.2-1.0 gate but above the observed ~0.42.
  - Both Toolik models currently sit at **0.03-0.17**.
  - NORG cannot raise net mineralisation; it lowers it slightly. So NORG alone cannot pass the full gate set. It has to be paired with the NCYCLE net-mineralisation levers (micbnup / nmincnsoil / kdc) in the Stage B recalibration, or the uptake target has to be revisited (section 9).

## 1. Code path (where organic uptake enters)

| Step | File:line (wt fd92e7e3) | What happens today | NORG change (only when n_org_uptake=1 and the CMT has some a_p > 0) |
|---|---|---|---|
| Settings | ModelData.cpp:356-373 (`n_extract_limiter`, `n_uptake_shared_cap`, range check 362), :554 (`n_don_leach`); Cohort.cpp:90-92 (statics) | read model_settings | read `n_org_uptake` (0/1; FATAL unless shared_cap == 3) and `n_org_param_file`; set `Vegetation_Bgc::n_org_uptake`, `Soil_Bgc::n_org_uptake` |
| Mineral demand | Vegetation_Bgc.cpp:1197-1235 `getNuptake`: MM on root-zone AVLN/liq × knmoist × raq10 × nmax × ffoliage | demand collapses when AVLN is low (Toolik) | new sibling `getNuptakeOrg` (same structure, on LON/liq, `kn_org`, soil-T Q10 `q10_org`, × a_p) |
| Vegetation demand / cap | Vegetation_Bgc.cpp:597-665 `deltanfeed`: innuptake = getNuptake (604-617); cap `sc_cap` (626-629), else 0.95·AVLN in rooted layers (630-645), non-vascular (646-660) | single mineral term | `innuptake = min(D_min, cap_min) + min(D_org, cap_org_p)`. cap_org_p is this PFT's share of φ_max·LON over its rooted layers (§3). Keep both parts as members `inup_min`, `inup_org` |
| N limitation | Vegetation_Bgc.cpp:728-860 (tempnuptake 728, nsupply 731, snuptake 769/816, lnuptake 850-858, mode-1 sc trim 861-870) | uses the total tempnuptake | unchanged (operates on the total) |
| Per-layer extraction | Vegetation_Bgc.cpp:968-1000 (nextract = tempnuptake·fracnuptake 976; nonvasc 994; sc 998) | all uptake → `nextract[l]` (mineral) | split actual uptake U into U_org = U·inup_org/(inup_min+inup_org) and U_min = U − U_org. `nextract[l] = U_min·fracnuptake[l]`; new `nextract_org[l] = U_org·fracorg[l]` with fracorg ∝ froot·LON·fT (like fracnuptake 1238-1250) |
| Flux struct | fluxes.h:168-176 `soi2veg_bgc` (lnuptake 172, snuptakeall 173, nextract 176) | – | add `double nextract_org[MAX_SOI_LAY]; double norguptake;` (cleared with nextract; summed into bdall at Cohort.cpp:2293/2354) |
| Shared budget + debt | Cohort.cpp:1587-1630 (repayDebt 1592-1594, b2 = 0.95·AVLN 1597, scaleLayers 1606, applyUptakeCut 1611, debtYearEnd 1626); Vegetation_Bgc.cpp:88-106 `applyUptakeCut` (mode 3 → `debitBounded`) | mineral cut → bounded debit → debt | insert organic back-fill and repay (§5) between scaleLayers and applyUptakeCut; organic per-layer budget `b_org[l] = φ_max·LON_l(month start)` with its own `scaleLayers` |
| Soil extraction | Soil_Bgc.cpp:1720-1755 (`rtnextract` from `nextract`, per-layer AVLN limit) | – | new `rtnextract_org[l] = min(nextract_org[l], φ_max·LON_l)` (already bounded; the min is a guard) |
| Soil N budget | Soil_Bgc.cpp:2367-2421 `deltan` (netnmin 2392-2401, totnextract 2405-2421) | – | `totnextract_org` for diagnostics; netnmin unchanged in form (it sees the lower ORGN next month) |
| Soil pools | Soil_Bgc.cpp:2788 `del_sois.orgn = ltrfln − netnmin + del_orgn`; DON 2794; AVLN 2851-2858; G1 bulk-ORGN draw 2850-2852 | – | `del_sois.orgn[il] -= rtnextract_org[il]` right after 2794. AVLN lines untouched |
| N-balance diagnostic | Cohort.cpp:845-848 (`vegin = snuptakeall + lnuptake − Σ nextract`) | – | subtract Σ nextract_org too, else organic uptake would appear as an external input |
| Integrator | Integrator.cpp:752-760 (mode 2/3 floors); Integrator.h:98 (I_ORGNLOSS, I_AVLNLOSS) | – | no new state. Optional diagnostic integrand I_NORGUP if the monthly flux needs integrating (not needed; flux is constant in the month) |
| Output | output_spec.csv:85-87 (NUPTAKELAB, NUPTAKEST, ORGN); Runner.cpp:5111ff | – | new rows **NUPTAKEORG** (PFT, yearly/monthly) and **NORGEXTRACT** (layer, diag); `NORG summary:` line in Runner next to `NSTARVE summary` |
| Restart | RestartData.cpp:33-35, 457-470 (NSTARVE sidecar); orgn 130/198/406 | – | nothing new (LON is derived from restart RAWC/SOMA/SOMPR/SOMCR/ORGN; debt already in the sidecar) |

**Why not bulk ORGN.** The G1 limiter (`n_extract_limiter=1`, Soil_Bgc.cpp:2850-2852) already pulls the AVLN shortfall from bulk ORGN without bound or output. That is the hidden "safety net" measured in §36-§40.
- NORG must stay separate from it, and the two are mutually exclusive: FATAL if `n_org_uptake=1` and `n_extract_limiter=1`.
- NORG's draw is bounded by LON, is temperature- and access-dependent, and is reported.

## 2. The labile organic-N pool (LON)

**Recommended (A): derived, no new state.**
- `LON_l = max(0, ORGN_l) · w_l`, with `w_l = (RAWC_l + SOMA_l) / SOC_l` (0 when SOC_l ≤ 0).
- This is the N attributed pro rata to the two fast C pools: litter and active SOM, with kdcrawc / kdcsoma ≈ 5.9e-2 / 1.8e-2 per month vs 8.7e-5 / 1.3e-6 for SOMPR / SOMCR in the repo CMT06 calparbgc.
- It is a stand-in for the depolymerisation-supplied amino-acid / peptide pool, which turns over in hours to days (Jones & Kielland 2002) and so is best modelled as a flux bounded by its parent pool rather than as its own state.
- Values from existing end-of-run restarts (read-only, `src/nstarve/lon_read.py`):

  | Run | ORGN (g N m⁻²) | LON all layers | LON organic layers | Fast-pool C share (organic layers): RAWC + SOMA |
  |---|---|---|---|---|
  | Toolik-prod mode 3, sp200 end | 2492 | 24.7 | 20.8 | 9.3% + 3.1% |
  | Hg Toolik mode 3, tr end | 2302 | 10.1 | 5.7 | 5.3% + 0.9% |

**Alternatives (not recommended):**
- **(B) `n_don_sol`-based DON:** DON_l = n_don_sol · ORGN_l. This reuses the NLOSS leaching parameter, which has no published source, and would tie plant uptake to a leaching calibration. Reject.
- **(C) New prognostic amino-acid pool (Schimel & Bennett 2004):**
  - production k_dep · ORGN · fT; sinks: plant uptake + microbial mineralisation;
  - needs a new restart variable, 2-3 more parameters, and a change to the netnmin closure.
  - Defer to a later version, if (A) is too crude.

## 3. Rate law, temperature and per-PFT access

For a vascular PFT p (non-vascular a_p = 0 in v1; bryophyte organic N is folded into its calibrated nmax), within its rooted layers:

```
C_lon      = Σ_rz LON_l / Σ_rz liq_l                         (same root-zone sums as getNuptake 1206-1214)
f_soil_org = knmoist_rz · C_lon / (kn_org + knmoist_rz · C_lon)
f_T        = Σ_rz froot_lp · q10_org^((ts_l − 10)/10) · [ts_l > 0]   (frozen layers contribute 0)
D_org,p    = a_p · nmax_p · ffoliage_p · f_soil_org · f_T · rootshare_p   (rootshare as in getNuptake 1225-1233)
cap_org,p  = Σ_l φ_max · LON_l · s_lp,   s_lp = a_p·froot_lp·fT_l / Σ_q a_q·froot_lq·fT_l   (shares of the layer bound)
inup_org,p = min(D_org,p, cap_org,p)
```

- The bound is ≤ φ_max of LON per layer per month summed over all PFTs, by construction of s_lp. The Cohort organic `scaleLayers` (§5) enforces it again on the actual extraction.
- With φ_max ≤ 0.2 and LON_l ≤ ORGN_l, ORGN_l can never be driven negative. There is no new integrator rejection mode, so no new give-ups.
- Temperature acts in two places:
  - the Q10 on soil temperature (amino-acid uptake capacity rises with T; Q10 ≈ 2);
  - the frozen-layer gate, as `getNetmin` (Soil_Bgc.cpp:2927, `soilts > 0`).
  - Air-temperature raq10 is not reused; the soil T is the physically relevant one for root and mycorrhizal uptake.
- Access a_p (0-1):
  - **graminoids** (Sedges, Grasses) take amino acids directly (Chapin et al. 1993; Kielland 1994; McKane et al. 2002);
  - **Decid** (Betula/Salix) through ecto- and ericoid mycorrhizae, which supply 61-86% of their N (Hobbie & Hobbie 2006);
  - **Forbs** are low (mostly arbuscular / non-mycorrhizal);
  - lichens and mosses are 0.
- Split of the actual uptake U_p (after the vegetation N limitation, 728-860):
  - U_org = U_p · inup_org / (inup_min + inup_org);
  - proportional, so the organic share equals the potential share. It is smooth and easy to test.
  - Mineral-first would make the organic share a gap filler and is a choice for Elchin (section 10, K4).

## 4. Explicit fluxes, no hidden give-up

- Per PFT: `bd[ip].m_soi2v.norguptake` (g N m⁻² month⁻¹), output **NUPTAKEORG**. Per layer: `nextract_org[l]` (diagnostic **NORGEXTRACT**).
- Soil side: `del_sois.orgn[l] -= rtnextract_org[l]`, a constant monthly rate, as rtnextract.
- `NORG summary: stage= norg_tot= norg_pft=... orgshare_gram= bound_months= backfill= repay=` is printed at the end of each stage.
- `NORG y= ip= norg= share= bound=` is printed yearly when `nstarve_diag` is set.
- The organic draw never exceeds φ_max·LON. If a month's organic extraction is scaled down, the remainder is booked as a cut and goes through the existing mode-3 bounded debit and debt. No month is skipped and nothing is silently created.

## 5. Interaction with the shared budget and the mode-3 debt

New order inside Cohort.cpp:1587-1630 (only when n_org_uptake=1):

1. **Repay first** (`repayDebt`, 1592-1594, unchanged): from labile N above 0.001, then structural N above smin.
2. **Mineral scaling** (unchanged): b2 = 0.95·AVLN_l(month start); `scaleLayers` gives `ex2`, `cut2[p]`.
3. **Organic scaling (new):** b_org[l] = φ_max·LON_l(month start); `scaleLayers(NUM_PFT, nl, exorg, b_org, cutorg)`; then `cut2[p] += cutorg[p]`.
4. **Back-fill (new):** for each PFT, organic headroom h_p = Σ_l min(remaining b_org[l]·s_lp, D_org,p − U_org,p).
   - Move `min(cut2[p], h_p)` from the cut into `nextract_org` (per layer by s_lp) and reduce `cut2[p]`.
   - The plant keeps that N; it is now organic N from the soil, not borrowed.
5. **Organic repayment (new, `n_org_repay=1`, recommended):** if the PFT still has debt and headroom left, take `min(ndebt, h_p')` from the remaining organic headroom.
   - Book it to `nextract_org` and reduce `ndebt` (and `ndebt_repay_yr`).
   - This is the only way §40's floored PFTs can ever repay. It is real soil N, so the corrected closure is unchanged.
6. `applyUptakeCut(cut2[p])` (unchanged, mode 3 → `debitBounded`, rest → debt).

Notes:
- Mode 3 is a hard requirement. Modes 0/1/2 with NORG are rejected (FATAL). That keeps the conserving, give-up-free mode-3 debit as the backstop.
- Debt gate: success means `ndebt_pft` = 0 at the end of spin-up and transient, and no flags. A flag under NORG means the organic supply is too small for that PFT, which the calibration then fixes.

## 6. Mass balance and restart

- **N:** the organic uptake is an internal transfer, ORGN_l → vegetation.
  - System closure (§37/§40 residual, including the mode-3 debt correction) is unchanged in form.
  - The nbal diagnostic must subtract Σ nextract_org (Cohort.cpp:845-848), else it shows up as `vegin`.
  - Unit test: Δ(ORGN + AVLN + VEGN − debt) = inputs − losses, to round-off.
- **C:** v1 moves N only. Amino-acid C (C:N ≈ 3-5) stays in the soil; the plant C gain from organic uptake is minor (Näsholm et al. 1998) and is ignored. C closure is therefore untouched.
  - Side effect: the layer C:N rises a little where LON is drawn, which lowers next month's netnmin through `getNetmin` (2922-2939).
  - At Toolik this is about 0.07%/yr of ORGN for 1.7 g N/yr, small but in the wrong direction for the netnmin gate (section 9).
- **Restart:** no new state. LON is recomputed from the restart pools, the debt is in the NSTARVE sidecar, and the NetCDF format is unchanged.
  - Fresh-start vs k2-restart agreement follows because every NORG quantity is computed from month-start state.
  - Test T5 checks this.

## 7. Parameters (new file, not repo parameters/)

`n_org_param_file` → e.g. `docs_src/nextract/norg/params/cmt_norg.txt`, in the standard CMT block format (one block per CMT, 10 PFT columns, CohortLookup-style parser, as `cmt_calparbgc.txt`).
- A missing CMT block, or all a_p = 0, means NORG is inactive for that cohort (bit-identical path).
- The scalars could alternatively go in model_settings, as the Bnf.h pattern does (Bnf.h:60, 87-107), but per-CMT values belong in a CMT file.

| Parameter | Meaning | Recommended start (CMT06) | Range for calibration | Anchor |
|---|---|---|---|---|
| `a_p` (per PFT) | access factor | Decid 0.8, Sedges 1.0, Grasses 1.0, Forbs 0.3, Lichens/Feather/Sphag 0 | graminoids 0.5-1.0, Decid 0.5-1.0, Forbs 0-0.5 | Chapin et al. 1993 (E. vaginatum ≥ 60% organic); Kielland 1994; McKane et al. 2002 (species partition by N form at Toolik); Hobbie & Hobbie 2006 (61-86% of N via mycorrhizae for shrubs); Schimel & Chapin 1996 |
| `kn_org` | half-saturation on knmoist·LON/liq | = CMT kn1 (knuptake) of the PFT ×10 (LON concentrations are ~20-50× AVLN) | ×3-×30 kn1 | none direct; calibration (scale by LON/AVLN ratio, section 2) |
| `q10_org` | Q10 of organic uptake | 2.0 | 1.5-3.0 | amino-acid uptake / depolymerisation temperature sensitivity (Weintraub & Schimel 2005 [verify]; Jones & Kielland 2002), consistent with rhq10 2.0 |
| `phi_max` | max fraction of LON taken per month (all PFTs) | 0.10 | 0.02-0.20 | bound, not a process rate: ≥ the 1.7%/month needed at Toolik-prod and 4%/month at Hg (fig 83b) |
| `n_org_repay` | organic headroom repays debt | 1 | 0/1 | design (section 5) |
| `lon_def` | LON definition | 0 = (RAWC+SOMA)/SOC share | 0 only in v1 | section 2 |

nmax is shared with the mineral term, so a_p and kn_org carry the organic calibration. If Stage B needs more freedom, a separate `nmax_org` per PFT is a v2 option.

**Literature (check DOIs before citing in a paper):**
- Chapin, Moilanen & Kielland 1993, Nature 361:150;
- Kielland 1994, Ecology 75:2373;
- Schimel & Chapin 1996, Ecology 77:2142;
- Näsholm et al. 1998, Nature 392:914;
- McKane et al. 2002, Nature 415:68;
- Jones & Kielland 2002, Soil Biol. Biochem. 34:209;
- Schimel & Bennett 2004, Ecology 85:591;
- Nordin, Schmidt & Shaver 2004, Ecology 85:955;
- Weintraub & Schimel 2005, Soil Biol. Biochem. 37:1469 (seasonal protein dynamics in tundra soils; verify);
- Hobbie & Hobbie 2006, Ecology 87:816;
- Fisher et al. 2010, Global Biogeochem. Cycles 24:GB1014 (FUN; a modelling precedent for mycorrhizal/organic uptake cost);
- Giblin et al. 1991, Ecol. Monogr. 61:415, and Shaver et al. 2014, Table 5.2 (net mineralisation ~0.42-0.43).

## 8. Expected effect

**Toolik (Toolik-prod and Hg, CMT06):**
- **Debt and give-ups.** The mode-3 debt borrowing is about 0.054 g N/yr at Toolik-prod and about 0.02 g/yr at Hg. That is under 1% of LON per year (fig 83b), so even a conservative setting (a = 0.5, φ_max = 0.05) should stop the debt growth. The flags should go away, and veg give-ups should stay at mode-3 levels (≤ 10).
- **Uptake and NPP.**
  - Vascular uptake rises from about 0.18 (mode 3) towards the PFT targets.
  - NPP should move from 50 back towards or above the base 70 at Toolik-prod (and 32 → about 39 at Hg), capped by the no-N-limit NPP (innpp).
  - LAI recovers towards base (Toolik-prod 0.59 → about 0.9).
  - VEGN rises from 0.36 towards the VegStructuralNitrogen targets: Σ 5.5 g N m⁻², of which Sedges 3.52, Grasses 0.76, Decid 0.28, Forbs 0.18.
- **Mineral pool.** AVLN rises a little, since less mineral N is needed, which helps the AvailableNitrogenSum 0.48 target: Toolik-prod is 1.04 now, Hg 0.07-0.10.
- **Soil.** ORGN drops slightly at first and then is resupplied through more litter N; SOC rises slowly with NPP. The OrganicNitrogenSum target is 2698 vs 2492 (Toolik-prod) and 2302 (Hg). Net mineralisation falls slightly (C:N effect).
- **What it does not fix.** Total uptake 2.33 is out of reach unless net mineralisation also goes up (section 9).

**HPC/TVC:**
- **Off:** bit-identical, by construction and by test T1.
- **On, with no CMT block for those CMTs, or all a_p = 0:** bit-identical. The code takes the legacy branch whenever Σ a_p = 0.
- **On, with Toolik-like a_p:** risk is low at HPC, high at TVC.
  - **HPC:** AVLN is 3.5 under v3, so mineral MM demand is near saturation and nmax binds. Uptake would rise by a few percent with NPP about unchanged. Quantify in T2b.
  - **TVC:** vascular uptake is tiny (0.05-0.07 g/yr) with large organic stocks, so organic uptake could change TVC NPP and C noticeably. Do not opt TVC in without its own calibration.
- **Recommendation:** ship `cmt_norg.txt` with a CMT06 block only.

## 9. Calibration-expert's gates: what NORG can and cannot do

| Gate | Target | Current (Toolik-prod base / mode 3; Hg base / mode 3) | Can NORG meet it? |
|---|---|---|---|
| Net N mineralisation | 0.2-1.0 (obs ~0.42-0.43) | 0.172 / 0.112; 0.028 / 0.031 | **No.** NORG lowers it slightly. Needs the NCYCLE levers (micbnup, nmincnsoil, kdc; NCYCLE_design.md L1-L5) in Stage B |
| Total uptake | ~2.33 | 0.592 / 0.184; 0.334 / 0.096 | Partly. Organic supply is ample (fig 83b), but together with the share gate it needs net min ≥ 0.70 (fig 83a) |
| PFT uptake | Sedges 1.76, Decid 0.04, Grasses 0.38, Forbs 0.09 | (per-PFT model uptake not in the existing outputs) | Via a_p and kn_org per PFT (Stage B) |
| Organic share of graminoid uptake | 30-70% | 0 (no organic term) | Yes, by construction (a_p, kn_org). At obs net min 0.42 with uptake 2.33 it would have to be ≈ 83% (fig 83a) |
| N debt and give-ups | 0 debt; no soil or veg give-ups | mode 3: debt 2.3-4.4 per PFT, veg 10 / 3 | Yes, expected. Back-fill and organic repayment remove the debt source; mode 3 keeps give-ups ≈ 0 |
| N drift | as before | Hg mode 3 0.40 %/century | Neutral (internal transfer) |
| Fresh-start vs k2-restart | agree | – | Yes (no new state; test T5) |
| HPC/TVC | identical when off; essentially unchanged when on | – | Yes (a_p = 0 rows → identical) |
| BNF + deposition | 0.1-0.2 (bnf_asym 0.15 OK) | 0.15 | unchanged |
| AvailableNitrogenSum | 0.48 | 1.04 (Toolik-prod sp end), 0.10 (Hg) | small help at Hg (less mineral demand); Toolik-prod is high for other reasons |
| OrganicNitrogenSum | 2698 | 2492; 2302 | neutral to slightly negative at first |
| VegStructuralNitrogen | Σ 5.5 (above) | VEGN 1.79 / 0.36 (Toolik-prod) | moves towards the target with uptake |

**Feasibility arithmetic (fig 83a).**
- In steady state, plant mineral uptake ≤ net min + (BNF + deposition) − leaching ≈ net min + 0.15 − 0.08.
- Assume non-graminoid mineral uptake of Forbs 0.089·(1 − 0.3), Decid 0.041·(1 − 0.8) and non-vascular 0.055.
- Then the graminoid organic share needed for 2.33 total is:
  - 93% at net min 0.2;
  - 83% at 0.42;
  - 70% at 0.70;
  - 56% at 1.0.
- So the uptake and share gates together require net min ≥ 0.70, in the upper part of the 0.2-1.0 gate.
- Two ways to reconcile this are in K6: accept the upper part, or treat 2.33 as gross uptake that includes direct root recycling and revisit the target with Calibration-expert.

## 10. Choices for Elchin

- **K1. LON definition:** derived (A, recommended), DON-based (B) or a new prognostic pool (C).
- **K2. Access factors:** Decid 0.8 via mycorrhizae, Forbs 0.3. Alternatively, Decid 1.0 to treat ericoid/ECM as fully organic.
- **K3. φ_max:** 0.10/month (recommended) or a tighter 0.05.
- **K4. Split rule:** proportional (recommended) or mineral-first.
- **K5. Organic debt repayment** (`n_org_repay=1`, recommended): needed to clear existing debts.
- **K6. Gate conflict:** treat the net-min ≥ 0.70 requirement as a Stage B target, or ask Calibration-expert to revisit the 2.33 uptake / 70% share combination.
- **K7. Sites:** CMT06 only (recommended); HPC/TVC CMTs not opted in.
- **K8. Next approval** (optional): implementation + tests + screen, cap 0.20 core-h (section 11). Stage B recalibration of CMT06 with mode 3 + NORG comes later and is separate.

## 11. Test plan and core-h

Core-h estimates use the §40 timings: Toolik-prod sp200 ≈ 15 s; Hg sp200 ≈ 74 s, tr75 ≈ 32 s; one HPC/TVC arm ≈ 0.004-0.005 core-h.

| Step | Content | Core-h |
|---|---|---|
| T0 unit tests | `getNuptakeOrg` (a=0 → 0; ts ≤ 0 → 0; monotone in LON; Q10); LON helper; per-layer bound Σ ≤ φ_max·LON; split conservation; back-fill and organic repay conserve ORGN + VEGN − debt to round-off; organic scaleLayers; nbal vegin with nextract_org; FATAL combos (mode ≠ 3, n_extract_limiter=1) | 0 |
| T1 identity off | new vs old binary, n_org_uptake=0: Toolik-prod 20 yr mode 0 and mode 3; Hg 20 yr mode 0 and mode 3 | ~0.01 |
| T2a HPC/TVC on, a_p = 0 / no block | 4 arms, NS3 restart copies, identical to §40 mode 3 | ~0.02 |
| T2b HPC sensitivity (optional) | HPC W/NoW with CMT06-like a_p, to quantify "essentially unchanged" | ~0.01 |
| T3 Toolik-prod screen | sp200 from new eq copies: a_gram {0.5, 1.0} × kn_org {×3, ×10} × φ_max 0.10, plus n_org_repay 0 vs 1 at the centre, plus φ_max 0.05: 7 runs | ~0.03 |
| T4 Hg Toolik | 2 best settings: S sp200 + C tr75, with the NS3 sidecar for C | ~0.06 |
| T5 restart agreement | Hg best setting: 100+100 split vs 200 sp, and tr from k2 restart vs continuous | ~0.03 |
| T6 analysis | gate table (section 9), NUPTAKEORG and share per PFT, debt, give-ups, closure (uncorrected and debt-corrected), drift, NPP/GPP/AVLN/VEGN/SOC/LAI vs base, v3 and mode 3 | 0 |
| **Total** | | **≈ 0.15** (0.16 with T2b). Suggested cap: **0.20** |

**Pass criteria for the screen:**
- veg and soil give-ups ≤ base;
- debt 0 and no flags;
- debt-corrected closure at base level (≤ 1e-4);
- drift gate met;
- T1/T2a identical;
- organic share in 30-70% for at least one setting.
- The net-min and 2.33 gates are reported, not required (section 9).

## 12. Implementation size

About 250-350 lines across Vegetation_Bgc, Cohort, Soil_Bgc, fluxes.h, ModelData, Runner, output_spec and a new `NOrgUptake.h`. The pure helpers go in NOrgUptake.h for unit testing, as NUptakeShare.h, plus a CMT-file parser of about 40 lines.
- All new code sits behind `n_org_uptake == 1 && Σ a_p > 0`.
- The mode-3 code from §40 is reused unchanged except for the insert in section 5.
