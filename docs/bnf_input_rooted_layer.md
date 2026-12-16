# BNF soil input into the rooted layers (bnf-input-rooted-layer)

Work notes, 2026-12-16, branch `bnf-input-rooted-layer` (local only, not pushed). Everything ran on calib-elchin.

## Why

With `nfeed` on and `bnf_scheme > 0`, the monthly soil BNF (`m_a2soi.avlninput`, Soil_Bgc.cpp ~1826) is added to AVLN of one layer, `tk_ninput_layer` (Soil_Bgc.cpp ~3004). Outside the RTS regrow path (Cohort.cpp ~1617) that layer is always 0, the moss layer, which has no vascular roots. Vascular uptake only sees AVLN of rooted layers (Vegetation_Bgc.cpp ~555-570: `innuptake <= 0.95 * sum(AVLN of rooted layers)`), and nothing moves AVLN between layers, so in CMT06 the BNF is stranded (about 1.6 gN/m2 in layer 0 vs about 0.0003-0.01 in the rooted layers) and the vegetation is N-starved.

## Code findings

**Does the soil integrator assume avlninput lands in the root zone? It counts it as supply, regardless of layer.**
- F1 safety cap (n_netnmin_rescale_guard 2, Soil_Bgc.cpp ~2610-2631): `supply = rzavln - totnextract + totnetnmin + avlninput`. `avlninput` is added in full, with no check of the layer it lands in. `rzavln` sums AVLN of layers with `rtlfalfrac > 0 || n_rootless_fix == 2`; with the campaign setting n_rootless_fix 2 that is **every layer including the moss layer**, so the stranded moss N is also counted as root-zone supply. The legacy cap (guard 0/1) uses the drainage-zone AVLN `totdzavln` (includes layer 0 whenever it is above the drain depth).
- Safety net (Integrator.cpp ~336): the remaining (1-t0) of the input goes to layer 0 (legacy), same layer as deltastate().
- Both only matter when fnloss > 0 (the cap is skipped for fnloss = 0, true for CMT06), but they show that the **N budget books the input as available N while the plant-uptake path cannot reach it**: the legacy routing is inconsistent between the budget and the uptake, not an intended "moss pool". (Not a conservation error: N_drift is 1e-5 %/century in every run.)

**Is there any vertical AVLN transport?** No. `ndrain` (Soil_Bgc.cpp ~3013-3030, `leach_nd` for n_leach_fix 1) is a **loss out of the column**, spread over the drainage-zone layers by liquid-water share (times the drained fraction of a partly drained layer); it is not a transfer to the layer below, and it is 0 in CMT06 (fnloss 0). The comment in the code says the internal N transport is not estimated. The only other AVLN sinks are root extraction, `belowRootNExit` (removes N below max(root zone, drain depth)) and DON leaching. N mineralised in the (rootless) moss layer also stays in layer 0 (n_rootless_fix 2).

## What was added (all default off, bit-identical off)

Base: 3b4d2bba (campaign pin) + the fibric cap patch (cherry-pick of 0c9e0a9c, so the code equals the campaign binary bin_S3L5, hash f9c90bd3d2d749d2) + this work.

| setting | values | meaning |
|---|---|---|
| `bnf_input_layer_mode` | 0 (default) / 1 | 1 = all soil BNF into the first layer with `rtlfalfrac > 0`, chosen every month (`Soil_Bgc::bnfInputLayer`); no rooted layer -> layer 0 (legacy fallback) |
| `bnf_rootzone_frac` f | [0, 1], default 0 | fraction f of avlninput spread over rooted layers weighted by rtlfalfrac (as CLM spreads plant-available N over the rooting profile); 1-f stays in layer 0; nothing rooted -> all in layer 0 (`Soil_Bgc::bnfInputSplit`) |
| `moss_avln_transfer_k` k | [0, 5] 1/yr, default 0 | monthly, after the integration: dN = AVLN[0] (1-exp(-k/12)) (1-frozenfrac[0]) moves from layer 0 (only if it is a moss layer) to the rooted layers il>=1 (rtlfalfrac weights), exact column conservation (`mossTransferLayers`, `mossAvlnTransfer`) |

Relation of mode 1 and f: mode 1 = "first rooted layer, all of it"; f spreads over all rooted layers. They are exclusive: **f > 0 together with mode 1 is FATAL**. f = 0, k = 0, mode 0 is legacy. Bad values (outside the ranges, non-numbers, booleans, strings, null) are FATAL. While an RTS regrow is active (thermokarst 1, tk_regrow.on, after an initiation) neither routing is applied there (that path already moves avlninput to the first rooted layer, so nothing is double counted). The integrator safety net delivers the remaining input with the same split as deltastate(). A summary line (`BNF routing summary`: cumulative N sent to the rooted layers, N moved out of the moss layer) is printed at the end of each stage when any of the three is on (nothing printed when off).

## Tests

- Unit tests: tests/unit/test_bnf_layer.cpp (suites bnf_layer, bnf_layer_general; 11 cases: defaults, validation, helpers, 500-column random conservation, deltastate, safety net, mode 0 unchanged). Whole suite 638/638 cases pass (the 8 failed assertions are the existing documented should_fail / may_fail cases).
- Bit identity vs the campaign binary bin_S3L5 (f9c90bd3d2d749d2), CMT06, `-p 10 -e 300 -s 20 -t 20`, 151 output files / 619 variables each: S3L6_CMT06_09 params, key absent (mode 0): 619/619 identical; S3L5_CMT06_00 params, explicit mode 0: 619/619 identical. Same for the final (f, k) binary with the keys absent (09) or explicit 0/0/0 (00): 619/619 identical in both. The full-length S3L6_09 re-run with the layered AVLN/NETNMIN output spec: all 613 variables except the 6 layered AVLN/NETNMIN variables (which have a different shape by design) are identical to the campaign run.

## Science runs (CMT06, S3L6_CMT06_09 parameters, full length -p 100 -e 2000 -s 250 -t 115, 1 cell)

Runs: runs/SCI_* and runs/GEN_* under ~/tem-dev/bnf_layer/; scoring with a copy of the campaign finalize script (tools/finalize_bnflayer.py, step3_BNFL / step3_BNFG .txt/.json). Last-10-eq-year means.

| run | GPP | NPP | PLANTN gN/m2 | NETNMIN | BNF | AVLN layer 0 | AVLN layers>=1 | SHLWC (tgt 3358) | DEEPC (8401) | MINEC (44252) | ORGN (2698) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 09 off (reference) | 94 | 59.5 | 1.08 | +0.011 | 0.12 | 1.60 | 0.0003 | 4141 (+23%) | 10081 (+20%) | 42399 (-4%) | 2878 (+7%) |
| control S3L5_00 off | 160 | 109.7 | n/a | +0.028 | 0.11 | - | - | (campaign) | | | |
| 09 mode 1 | 419 | 296 | 5.37 | -1.36 | 1.60 | 0.000 | 0.485 | 13267 (+295%) | 11679 (+39%) | 53335 (+21%) | 4972 (+84%) |
| 09 f 0.3 | 398 | 275 | 4.42 | +0.023 | 0.24 | 1.66 | 0.092 | 12096 (+260%) | 11551 (+38%) | 52504 (+19%) | 3037 (+13%) |
| 09 f 0.5 | 418 | 294 | 4.99 | +0.002 | 0.26 | 1.64 | 0.100 | 13179 (+292%) | 11685 (+39%) | 53362 (+21%) | 3089 (+14%) |
| 09 f 0.7 | 417 | 289 | 5.27 | -0.021 | 0.29 | 1.63 | 0.080 | 13751 (+309%) | 11815 (+41%) | 54798 (+24%) | 3179 (+18%) |
| 09 f 0.5 + k 0.2 | 417 | 285 | 5.45 | -0.030 | 0.31 | 1.50 | 0.190 | 13792 (+311%) | 11831 (+41%) | 54080 (+22%) | 3154 (+17%) |

AVLN by layer (last 10 eq years, g N/m2): off: L0 1.604, L1 0.0012, rest 0; mode 1: L0 0, L1 0.394; f 0.3: 1.664 / 0.012 / 0.0095 / 0.0024; f 0.5: 1.641 / 0.024 / 0.016 / 0.005; f 0.7: 1.636 / 0.032 / 0.043 / 0.009; f 0.5 + k 0.2: 1.496 / 0.040 / 0.060 / 0.020. The routing summary of the f runs: bnf_to_rootzone 177 / 331 / 543 gN (f 0.3 / 0.5 / 0.7) and 383 gN for f 0.5 + k 0.2, with 207 gN moved out of the moss layer by k = 0.2 over the 2200 model years (about 0.09 gN/yr).

Findings:
1. **The N starvation is a routing problem.** With 09's soil parameters the reference collapses (GPP 450 -> 83-94 within about 400 eq years as the rooted layers run dry); every routed variant stays at GPP 400-420 for the whole spin, inside the eco range (200-470), PLANTN 4.4-5.5 (range 3-10), N ratio 1.0-1.05 (band 1.4-1.6 slightly missed on the low side). The ~1.6 gN/m2 stock in layer 0 is the release transient in the first ~10 years.
2. **Even f = 0.3 is enough** to prevent the collapse (GPP 398, a mild 1000-1500-yr oscillation to ~380); f 0.5-0.7 is flat. k = 0.2 adds little here (0.09 gN/yr) but lowers the moss pool (1.64 -> 1.50) and raises rooted AVLN.
3. **The BNF scheme interacts with the stranded pool.** bnf_avln_cap 2 tapers BNF by 1 - AVLN/2 with AVLN the column total. In the f runs the unrouted part fills layer 0 to ~1.6 gN/m2, which caps BNF at 0.24-0.31 gN/yr, so the f runs fix 5-6x less than mode 1, where layer 0 stays empty and BNF reaches 1.6 gN/yr (the c = 3.94 PRO term follows NPP). That is why mode 1 has NETNMIN -1.4, ORGN +84%, DON100 0.43 (outside the DON bound) and fails closure_gap more strongly (gap100 1.15 gN/yr: ORGN still growing 2.3%/century). Mode 1 therefore needs bnf_pro_c / bnf_avln_cap re-tuned (the taper should act on the rooted AVLN) before use; f 0.3-0.7 behaves much more sanely.
4. **N is conserved** in all runs: the model's own N budget residual is 1e-5 %/century (the N_drift gate trips on the slow ORGN trend, not on a budget error). closure_gap fails in the reference as well (slow N accumulation: fnloss 0, DON the only exit).
5. **Soil C now overshoots.** With the vegetation alive, shallow organic C goes to 3.6-4.1x the target (+260 to +310%, fibric 0.62-0.74 m) and deep/mineral C +19 to +41%; ORGN +13 to +18% for f runs. Soil parameters tuned under N starvation (s2df x10, d2mf x10, kdcsompr x3) no longer fit: the soil C step has to be redone with routing on. None of the runs passes step 3 (2 soil fails for f runs; 3 for mode 1).
6. NETNMIN changes sign (-0.03 to +0.02) as the rooted layers receive N and microbes immobilise part of it; the uptake itself (Nup 0.25-0.27 gN/yr plus resorption and labile N) is still small against NPP 275-295.

Plots: fig1_eq_trajectories.png (GPP, AVLN layer 0, AVLN layers >= 1, NETNMIN, eq stage), fig2_avln_profile.png (AVLN profile at the end of the eq spin).

![trajectories](bnf_input_rooted_layer/fig1_eq_trajectories.png)
![AVLN profile](bnf_input_rooted_layer/fig2_avln_profile.png)

## Caveats
- One cell, CMT06 only, 09 parameters (also mode 1 with S3L5_00 control params: GPP 415, SHLWC +3130%, SHLWDZ 13.7 m, i.e. the control soil, tuned without the corner s2df/d2mf/kdcsompr multipliers, piles up shallow C unboundedly with the vegetation alive; and S3L5_02 params: GPP 421, SHLWC +234%).
- The literature check (the file literature_bnf_moss_fate.md on the box) supports a mostly retained / slowly released moss-fixed N, which argues for f < 1 plus a moss release rate k rather than mode 1; the f and k forms themselves have no published source.
- Not tested: other CMTs, thermokarst / RTS runs, nfeed off (the input is 0 there).
