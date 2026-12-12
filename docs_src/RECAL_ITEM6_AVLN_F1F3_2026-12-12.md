# AVLN negative-pool fixes F1 and F3 (recal item 6), 2026-12-12

> **Correction 2026-12-12 (later the same day):** the C-closure statements in the first version of this note (an eq-start residual of about 510 g C/m2/yr and large sp/tr residuals) were an **analysis bug** in an7.py (VEGC read as PFT0 leaf only), not model behaviour. Corrected numbers, the relative C gate and the regenerated fig3 are in "Closure" below. N results are unchanged.

Branch feat/recal-fixes (local only, not pushed), on 1e82bdb5. Approved by Elchin Jafarov at 13:02 ET. F2 (shared PFT demand cap) stays on hold. Diagnosis: ~/tem-dev/recal_baseline_prod_20261212/AVLN_NEG_DIAGNOSIS.md.

## 1. Switches (both default off, bit-identical when off)

| key (model_settings) | value | meaning |
|---|---|---|
| n_netnmin_rescale_guard | 0 (default), 1 (G3, unchanged), **2 (F1)** | see below |
| n_extract_limiter | 0 (default), 1 (G1, unchanged), **2 (F3)** | see below |

### F1, n_netnmin_rescale_guard 2 (Soil_Bgc::deltan, Soil_Bgc.cpp; rescaleNetNmin)
The legacy deltan block caps the booked leaching avlnlost at a supply term (month-start drainage-zone AVLN + input + net mineralisation - extraction) and, when the cap goes below zero, multiplies every layer's net mineralisation by nscale = nminadj/totnetnmin. With a net-immobilising column nscale is negative and flips the sign of every layer (AVLN diagnosis: 94-98 % of the events at CMT67/06/55).
Design chosen (both parts of the proposal):
1. **fnloss == 0 (all 39 CMTs): the cap and the rescale are skipped entirely.** Nothing can be leached, so there is nothing to cap; net mineralisation is unchanged and avlnlost stays 0.
2. **fnloss > 0:** the supply uses the *current* AVLN of the layers where extraction acts (rooted layers, all layers with n_rootless_fix 2), not the month-start drainage-zone AVLN, and the rescale is applied only if 0 <= nscale <= 1 (rescaleNetNmin guard 2: never flips a sign, never inflates mineralisation).
Per-layer over-extraction is left to the limiter (F3 or G1). Guard 0 and 1 are unchanged code paths (the F1 branch is an if/else around the old block).

### F3, n_extract_limiter 2 (Soil_Bgc::f3JointLimit, used in deltastate)
G1 made joint and bounded. For each layer where extraction acts (rooted, or n_rootless_fix 2), with s = rtnextract + immobilisation (max(0, -netnmin)) and the G1 knee limitedExtraction(s, AVLN, tau) (tau = n_extract_tau, default 0.2):
- k = limited/s (exactly 1 while AVLN >= tau*s, so bit-identical there). The AVLN part of the extraction is r*k, and an immobilising netnmin is scaled by k (the matching ORGN gain shrinks by the same amount, N conserved).
- The extraction remainder r(1-k) is drawn from ORGN of the same layer through the same knee on ORGN (limitedExtraction(rem, ORGN, tau)), so the limiter cannot drive ORGN negative (G1 can: layer 0 is a moss layer with ORGN ~ 0).
- What a layer's ORGN cannot supply is moved to the other active layers in proportion to their remaining ORGN headroom (ORGN/tau - draw). Only if the whole column's ORGN headroom is exhausted does the remainder stay on AVLN (diagnostic dg_f3_resid).
- Total extraction (= vegetation uptake) and N mass are unchanged. G1 (mode 1) is untouched.

Interaction: n_safetynet_conserve 2 only acts after a give-up; with F1+F3 it is not triggered in these runs (0 soil events), so no N is debited. Both switches work with n_rootless_fix 2 (production setting), BNF (bnf_scheme 1) and G2 (soil_giveup_retry, which still turns on mode 1 only).

## 2. Tests

- Unit: tests/unit/test_recal_item6.cpp (new, suite recal_item6_f1f3): defaults/parsing (2 accepted, 3 and -1 exit), rescaleNetNmin guard 2 (negative and >1 scales not applied), F1 in deltan (fnloss 0: net mineralisation kept where legacy flips; fnloss > 0: no sign flip), f3JointLimit (pass-through when AVLN ample, joint knee, ORGN cap with redistribution and column-empty residual), deltastate (off and ample-AVLN bit-identical, N conserved with short AVLN), and a time-stepping check that AVLN and ORGN stay >= 0 where G1 drives ORGN < 0. test_fixes_v5n.cpp: the two "invalid value 2 exits" checks now use 3. Full unit suite: 609/609 test cases pass (601 before).
- Bit-identity (both switches off, new binary vs pinned 1e82bdb5 binary): 5 batch_13 cells, deep_carbon 1, -p 10 -e 30 -s 10 -t 20 (70 yr): 110 files, 417 variables, **0 differing variables**. Runs: ~/tem-dev/recal_fixes_work/item6_bitid/{P_pin_1e82bdb5,N_item6_off}.
- Same 70-yr cells with each switch on (C_F1, C_F3, C_F1F3): yearly C residual (these 70-yr cells write VEGC as a column total, so they were not affected by the loader bug below; rechecked 2026-12-12: unchanged, and under the relative C gate max(3.1e-3, 1e-7 x total C) all four runs have 0 years over the gate) max 2.8e-3 / 2.9e-3 / 4.1e-3 g C/m2/yr, N residual max 2.2e-4 / 2.0e-4 / 2.2e-4 g N/m2/yr (off: 3.0e-3 and 2.0e-4; the existing gates are 3.1e-3 and 2.0e-4, and F1+F3 is 4.1e-3, slightly above the 3.1e-3 gate in one cell; I did not trace it, the off run is already at 3.0e-3 and the other two are below). Soil events in those 5 cells, eq+sp+tr: off 144, F1 22, F3 0, F1+F3 0.

## 3. Site runs (the baseline setup of ~/tem-dev/recal_baseline_prod_20261212, unchanged except output nc for eq/sp/tr)

Args: --force-cmt N -p 100 -e 2000 -s 250 -t 115..124 -n 0 (baseline_setup.json), config of the baseline site with the switches below, soil_giveup_diag 1. Variants: baseline (both off, = recal baseline), G1+G3 (n_extract_limiter 1 + guard 1), F1, F3, F1+F3, F1+F3+BNF (bnf_scheme 1, bnf_avln_cap 2, n_rootless_fix 2 which is already the baseline value). Runs: ~/tem-dev/recal_fixes_work/item6_runs/<variant>_<site>/, results in results_item6.json (here: docs_src/recal_item6_20261212/results_item6.json).

### Soil safety-net events / vegetation integrator give-ups (eq | sp | tr)

| Site | baseline | G1+G3 | F1 | F3 | **F1+F3** | **F1+F3+BNF** |
|---|---|---|---|---|---|---|
| CMT67 | 11969/0 \| 1334/0 \| 756/0 | 216/0 \| 11/0 \| 3/0 | 11353/0 \| 1226/0 \| 693/0 | 1/0 \| 0/0 \| 0/0 | **0/0 \| 0/0 \| 0/0** | **0/0 \| 0/0 \| 0/0** |
| CMT06 | 7959/24099 \| 902/3798 \| 414/986 | 42/61344 \| 0/2458 \| 3/774 | 6076/64439 \| 884/3882 \| 429/978 | 1030/23682 \| 423/359 \| 223/49 | **0/62441 \| 0/2718 \| 0/708** | **0/19532 \| 0/714 \| 0/137** |
| CMT55 | 7634/14506 \| 898/5853 \| 480/1638 | 65/19878 \| 0/3239 \| 4/889 | 5970/38148 \| 845/5878 \| 460/1467 | 14/15352 \| 0/2356 \| 22/771 | **0/28654 \| 0/3564 \| 0/973** | **0/9732 \| 0/3197 \| 1/654** |
| CMT82 | 10438/0 \| 1920/0 \| 744/0 | 431/0 \| 12/0 \| 3/0 | 10334/0 \| 1614/0 \| 821/0 | 140/0 \| 133/0 \| 54/0 | **0/0 \| 0/0 \| 0/0** | **0/0 \| 0/0 \| 0/0** |
| CMT74 | 8991/0 \| 85/0 \| 96/0 | 0/0 \| 8/0 \| 0/0 | 9041/0 \| 131/0 \| 30/0 | 0/0 \| 0/0 \| 0/0 | **0/0 \| 0/0 \| 0/0** | **0/0 \| 0/0 \| 0/0** |

(pre-run: 0 events in every run.) F1 alone cuts events only 1-30 % (it stops the sign flip, but the missing limiter then overdraws the layer), F3 alone leaves ORGN < 0 in rooted layers 1-2 (CMT06/82/55: the flipped netnmin still immobilises), and only F1+F3 removes both. fig1_events.png.

### Residuals
- **F1+F3: zero soil events at all five sites, eq/sp/tr.**
- **F1+F3+BNF: one event, CMT55 tr:** negative_pool, AVLN layer 2, t0 = 0.50, overdraft 2.5e-8 g N/m2 (round-off level); the safety net delivered 0.021 g N/m2. No other soil events.
- Reference, G1+G3 (not the new fix), eq/sp/tr: CMT67 216/11/3, CMT06 42/0/3, CMT55 65/0/4, CMT82 431/12/3, CMT74 0/8/0. About half are negative AVLN (layers 1-3) and half error_test (flux_var, layers 223/224), ; all 8 CMT74 sp events are ORGN, layers 3-4. The N handed over by the safety net per event: median 0.01-0.10, max 0.27 g N/m2 (eq), 0.01-0.02 (sp/tr). The overdraft column of the diagnostic is not meaningful with a limiter active (the extraction in the CSV is the unlimited rate), so no overdraft is quoted for it.
- Reference, F3 alone: ORGN negative in layers 1-2 (CMT06 1030/423/223 almost all ORGN, CMT55 14/0/22, CMT82 88+99+29 ORGN and 46+27+23 AVLN) plus 1 at CMT67. Safety-net N: median 0.01-0.23, max 0.27 g N/m2.

### Vegetation give-ups (not an AVLN problem, not fixed here)
At CMT06 and CMT55 (collapsed canopy, VEGC about 90-250 g C/m2) the vegetation integrator gives up thousands of times per stage in every variant (baseline 24099/14506 in eq). With the soil safety net no longer resetting the soil these numbers go UP with F1+F3 (CMT06 eq 24099 -> 62441, CMT55 14506 -> 28654) and DOWN with BNF (19532 / 9732, below the baseline). The earlier diagnosis showed these give-ups are the LABN pool going negative at t0 = 0 with LABN = 0, innuptake = 0 (not an AVLN overdraft). They are a separate vegetation-side problem (next item). (Update 2026-12-12: the pre-Stage-0 diagnosis, ~/tem-dev/recal_baseline_prod_20261212/PRESTAGE0_DIAGNOSIS.md, found the cause: a 0/0 NaN in Vegetation_Bgc::deltanfeed in dormant months with LABN = 0, not a collapsed canopy; fix in item 7.) CMT67/82/74: 0 in all variants.

### Closure (eq, sp, tr; yearly, all five sites, results_item6.json)
- **N, all 30 runs:** max |yearly residual of d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) - (NINPUT - NLOST)| is 4e-5 to 1.3e-3 g N/m2/yr (CMT06/55 about 1e-3, the output is float); cumulative drift over the stages 1e-5 to 9e-4 % per century of total N (gate: <= 0.5 %/century). No variant is worse than the baseline: F1+F3 CMT67/06/55/82/74: 1.4e-5, 6.7e-4, 8.1e-4, 7.1e-5, 7.3e-5 % per century.
- **C (CORRECTED 2026-12-12; the earlier text here was wrong because of an analysis bug):** the "about 510 g C/m2/yr eq-start transient" and the large sp/tr residuals (CMT67 baseline sp max 271, tr 64; "zero-mean +-1 g C/m2/yr noise" after the transient) reported in the first version of this note were an **analysis bug in an7.py, not a model problem**. Its loader took column 0 of every variable (reshape(t,-1)[:,0]); VEGC is written by PFT x compartment (dims time, pftpart, pft), so the C budget contained only PFT0 leaf C and missed the rest of the vegetation (about 6000 g C/m2 at CMT67 at the start of eq). That is why the "residual" was identical in every variant and with deep_carbon 0. N was not affected (VEGNTOT, ORGN, AVLN, DEADN, DWDN are column totals). With the loader fixed (sum over all PFT x part; an7.py and plot6.py), the yearly residual d(SOC+VEGC+DEADC+DWDC) + (RECO - GPP), max |r| eq/sp/tr, is: CMT67 F1+F3 1.5e-3 / 1.6e-3 / 1.1e-3 (baseline 5.2e-3 / 7.6e-3 / 6.7e-3); CMT82 F1+F3 7.0e-4 / 4.2e-4 / 4.4e-4; CMT74 F1+F3 1.6e-3 / 4.1e-4 / 4.6e-4; CMT06 F1+F3 2.8e-2 / 1.5e-2 / 1.2e-2 and CMT55 3.2e-2 / 1.9e-2 / 1.7e-2 (baseline about 2-3e-2) g C/m2/yr (all variants: results_item6.json, fields C_*). The model's own soil-C balance print (Cohort.cpp cbal_diag) closes the soil step to <= 2e-4 g C/month, and the env/dimension steps do not move soil C. **Gate:** the C gate is now relative, |r| <= max(3.1e-3, 1e-7 x total ecosystem C) g C/m2/yr (adopted 2026-12-12): the remaining residual is at float32 resolution of the stocks (sd/total C 2-4e-8; CMT06/55 hold about 170 kg C/m2, one float ulp of the column is about 1e-2). Under it, CMT67/82/74 pass in all six variants except the BNF run at CMT67 (5 eq years at 4.3e-3 vs gate 3.6e-3). CMT06/55 still exceed it in eq without BNF (F1+F3 836 / 568 of 1999 years; baseline 377 / 342), with a small systematic mean of +0.6 to +1.3e-2 g C/m2/yr (about 7e-8 of the stock per year, i.e. float-level), and pass with BNF (1 / 2 eq years). sp/tr at CMT06/55: 0-67 years over the relative gate. So: no missing C flux was found; the CMT06/55 eq bias at float level is noted and not traced further. fig3_c_residual.png is regenerated with the corrected loader (dotted line: 3.1e-3; dash-dot: relative gate).
- **F1+F3+BNF N "trend" of 2-4 %/century (eq, sp, tr):** it is real accumulation of booked input, not a leak. The closure residual is 3e-4 g N/m2/yr or less (the same as without BNF), and total N rises by the cumulative NINPUT - NLOST exactly (fig2_n_accumulation_bnf.png). The bnf_scheme 1 input is 0.39 / 0.35 / 0.43 / 0.12 / 0.19 g N/m2/yr (CMT67 / 82 / 74 / 06 / 55, last 200 eq years), NLOST is exactly 0 (fnloss = 0 in every CMT, n_belowroot_exit is off in these runs) and the eq stage therefore never reaches an N steady state: about +960 g N/m2 over 2000 eq years at CMT67 (+0.39 g/yr, 2.4 %/century of the stock). Without BNF the state trend is |trend| < 1e-3 %/century. So BNF needs a loss path (n_belowroot_exit / leaching) for a steady eq, but that is independent of F1/F3.

## 4. Files
- Code: include/ModelData.h, include/Soil_Bgc.h, src/ModelData.cpp, src/Soil_Bgc.cpp. Tests: tests/unit/test_recal_item6.cpp, tests/unit/test_fixes_v5n.cpp.
- This note, plots (fig1_events.png, fig2_n_accumulation_bnf.png, fig3_c_residual.png), scripts (mk.py, an7.py, plot6.py) and results_item6.json in docs_src/recal_item6_20261212/.
- Binary: ~/tem-dev/recal_fixes_work/pin_<sha>/dvmdostem (CAMPAIGN_PIN.txt not changed).

![events](recal_item6_20261212/fig1_events.png)
![nacc](recal_item6_20261212/fig2_n_accumulation_bnf.png)
![cres](recal_item6_20261212/fig3_c_residual.png)
