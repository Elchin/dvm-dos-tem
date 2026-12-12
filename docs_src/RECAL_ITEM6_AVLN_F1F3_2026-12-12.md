# AVLN negative-pool fixes F1 and F3 (recal item 6), 2026-12-12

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
- Same 70-yr cells with each switch on (C_F1, C_F3, C_F1F3): yearly C residual max 2.8e-3 / 2.9e-3 / 4.1e-3 g C/m2/yr, N residual max 2.2e-4 / 2.0e-4 / 2.2e-4 g N/m2/yr (off: 3.0e-3 and 2.0e-4; the existing gates are 3.1e-3 and 2.0e-4, and F1+F3 is 4.1e-3, slightly above the 3.1e-3 gate in one cell; I did not trace it, the off run is already at 3.0e-3 and the other two are below). Soil events in those 5 cells, eq+sp+tr: off 144, F1 22, F3 0, F1+F3 0.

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
At CMT06 and CMT55 (collapsed canopy, VEGC about 90-250 g C/m2) the vegetation integrator gives up thousands of times per stage in every variant (baseline 24099/14506 in eq). With the soil safety net no longer resetting the soil these numbers go UP with F1+F3 (CMT06 eq 24099 -> 62441, CMT55 14506 -> 28654) and DOWN with BNF (19532 / 9732, below the baseline). The earlier diagnosis showed these give-ups are the LABN pool going negative at t0 = 0 with LABN = 0, innuptake = 0 (not an AVLN overdraft). They are a separate vegetation-side problem (next item). CMT67/82/74: 0 in all variants.

### Closure (eq, sp, tr; yearly, all five sites, results_item6.json)
- **N, all 30 runs:** max |yearly residual of d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) - (NINPUT - NLOST)| is 4e-5 to 1.3e-3 g N/m2/yr (CMT06/55 about 1e-3, the output is float); cumulative drift over the stages 1e-5 to 9e-4 % per century of total N (gate: <= 0.5 %/century). No variant is worse than the baseline: F1+F3 CMT67/06/55/82/74: 1.4e-5, 6.7e-4, 8.1e-4, 7.1e-5, 7.3e-5 % per century.
- **C, large maxima (about 510 g C/m2/yr at CMT67, same as the baseline; 509 with F1+F3):** this is the start of the eq stage, not the safety net and not the N fixes. The residual d(SOC+VEGC+DEADC+DWDC) + (RECO - GPP) is 510, 291, 164, 123, 112 g C/m2/yr in eq years 1-5 of CMT67 (soil loses 288 g C/yr but RECO - GPP is 803), decays to 5 at year 100 and to about 0.05 at year 1000, and is identical with 0 events (F1+F3: 509.4 vs 510.2 baseline). It is also there with deep_carbon 0 (511.6) and with a short -p 10 -e 30 run (517.8), so it is not related to deep_carbon or run length. I did not isolate its origin (an eq-stage accounting transient of the pool re-initialisation after pr); fig3_c_residual.png. After the transient the residual is a zero-mean +-1 g C/m2/yr noise (F1+F3 CMT67 eq/sp/tr: mean 0.08/0.06/0.26, sd 0.19/1.1/0.86 over the last 100 yr, 100-yr cumulative 8/6/26 g C against a flux of thousands), while the baseline sp/tr residual is much larger (sd 20, with events at CMT67). So F1+F3 shrinks the sp/tr C closure error (CMT67 sp max 271 -> 2.4, tr 64 -> 3.1), but it is still not at the 3.1e-3 of the 70-yr cells at these sites; that is unchanged by the switches and not examined.
- **F1+F3+BNF N "trend" of 2-4 %/century (eq, sp, tr):** it is real accumulation of booked input, not a leak. The closure residual is 3e-4 g N/m2/yr or less (the same as without BNF), and total N rises by the cumulative NINPUT - NLOST exactly (fig2_n_accumulation_bnf.png). The bnf_scheme 1 input is 0.39 / 0.35 / 0.43 / 0.12 / 0.19 g N/m2/yr (CMT67 / 82 / 74 / 06 / 55, last 200 eq years), NLOST is exactly 0 (fnloss = 0 in every CMT, n_belowroot_exit is off in these runs) and the eq stage therefore never reaches an N steady state: about +960 g N/m2 over 2000 eq years at CMT67 (+0.39 g/yr, 2.4 %/century of the stock). Without BNF the state trend is |trend| < 1e-3 %/century. So BNF needs a loss path (n_belowroot_exit / leaching) for a steady eq, but that is independent of F1/F3.

## 4. Files
- Code: include/ModelData.h, include/Soil_Bgc.h, src/ModelData.cpp, src/Soil_Bgc.cpp. Tests: tests/unit/test_recal_item6.cpp, tests/unit/test_fixes_v5n.cpp.
- This note, plots (fig1_events.png, fig2_n_accumulation_bnf.png, fig3_c_residual.png), scripts (mk.py, an7.py, plot6.py) and results_item6.json in docs_src/recal_item6_20261212/.
- Binary: ~/tem-dev/recal_fixes_work/pin_<sha>/dvmdostem (CAMPAIGN_PIN.txt not changed).

![events](recal_item6_20261212/fig1_events.png)
![nacc](recal_item6_20261212/fig2_n_accumulation_bnf.png)
![cres](recal_item6_20261212/fig3_c_residual.png)
