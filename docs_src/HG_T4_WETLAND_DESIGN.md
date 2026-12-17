# T4: wetness-resolving methylation and a wetland (fen) class for the Hg line (design, 2026-12-16)

Design only. No code, parameter or config change goes with this note. Branch `feat/hg-on-prod`. It answers item 5 of Elchin's 2026-12-16
decisions ("T4 wetland/wetness path: design doc only"). Background: `docs_src/T3_design.md` sections 4.7, 5 and 6;
`HG_RESUME_2026-12-08.md` 3.3; `HG_ON_PROD_2026-12-16.md` section 3 (the HPQ fen miss).

## 1. Problem

1. **The landscape contrast exists only through the driver switch.**
   - MeHg production (`mehg_month`) uses one of two drivers, chosen per cell by `cd.ch4_on` (wetland CMT with the CH4 module on):
     - driver A, CH4: layer CH4 production / layer C;
     - driver B, proxy: saturated fraction (daily water table with `satd`) x RH / layer C.
   - Toolik upland and fen are the same CMT (06), so the fen is a fen only because the CH4 module is switched on for that run.
     Drainage class alone gives no contrast (T3 P3, section 27). A grid cell has no continuous wetness weighting between
     upland and fen.
2. **The fen fails as soon as the carbon is realistic.**
   - On the production CMT06 set with the thermal proposal P1 (HPQ, permafrost present), the fen gives %MeHg 5.9 (band 1.6-2.4)
     and May-Oct MeHg export 167 ng/m2 (band 2-50).
   - On the k2 carbon (NPP 38) it gave 2.2-2.3 and 40-42.
   - Driver A scales with CH4 production, which scales with labile C input. A 3x larger upland canopy (NPP 113 vs 38) gives the
     fen 3x more substrate.
   - The fen inherits upland CMT06 vegetation and decomposition, because there is no fen CMT for Toolik.
3. **k_meth is shared.** k_meth_ch4 (6324) and k_meth_proxy (99.97) are global. A fen refit would move the TVC / HPC proxy
   results unless the fen has its own path.

## 2. Options

| option | what | for | against |
|---|---|---|---|
| **W-A wetness factor** | continuous methylation factor f_w(S) from a daily saturation index S of each layer (liquid water / porosity and the water-table position), applied to both drivers | one physics for upland and fen; uses state the model already has; works for any CMT | needs a well-posed S in frozen / partly frozen layers; f_w shape is weakly constrained |
| **W-B wetland CMT for fens** | run the Toolik fen cell on a fen CMT (CMT55 Arctic Fen, Imnavait calibration; or CMT32 / CMT93) instead of CMT06; `wetland.cmts` already lists 55 | fen carbon / vegetation that is fen-calibrated; no new Hg physics; fixes the HPQ substrate inflation at the source | needs a CMT55 thermal / carbon check at Toolik (its `snwdenmax` is the same 136 that broke CMT06 permafrost); one CMT per cell, so the landscape mix stays in post-processing (T3 W3) |
| W-C driver normalisation | driver A = CH4 production / (layer C x labile fraction), or capped by a class ceiling | small code change | ad hoc; hides the substrate problem instead of fixing it |
| W-D sub-grid fen tile | second soil column per cell | physically complete | rejected (T3 W4): a model-structure change far beyond Hg |

**Recommendation: W-B first, then W-A.**
- W-B removes the cause of the HPQ miss (upland carbon in a fen) with parameters and set-up only. It is a run protocol, not new code.
- W-A is the T4 physics: it gives the upland / fen contrast inside one CMT and makes drainage class meaningful.
- W-C is not recommended.

## 3. Physics of W-A (T4 wetness factor)

- Saturation index per layer and day: S_l = theta_liq,l / (phi_l - theta_ice,l). It is clamped to [0, 1], and is 0 when the
  layer is fully frozen, consistent with the T2 freeze cutoff (`frz`, `frzd`).
- Water-table term, so that layers below the water table count as saturated: S_l = 1 for layers fully below WT (the daily `satd` path
  already computes the saturated fraction).
- Methylation factor: f_w(S) = f_min + (1 - f_min) x S^a / (S^a + S_half^a) / (1 / (1 + S_half^a)), normalised so that f_w(1) = 1.
  - f_min: residual methylation in unsaturated, oxic soil (default 0.02).
  - S_half: half-saturation (default 0.8).
  - a: steepness (default 4).
  - Basis: methylation is anaerobic (hgcA in sulfate reducers, methanogens, Fe reducers), and it rises sharply near saturation
    (Gilmour et al. 2013, hgcA distribution; Mitchell et al. 2008 upland-wetland interfaces; St. Louis et al. 1994 wetland /
    upland yields 26-79x).
- Applied as P = k_m x substrate x A x q10 x freeze x f_w. With T4 on, driver B's own saturated-fraction factor is replaced by
  the layer f_w, not multiplied on top of it, to avoid counting saturation twice. Driver A keeps CH4 production (already
  anaerobic) and gets f_w only as a wetness weighting of the layer, behind a separate key.
- Mass balance: unchanged. f_w scales a rate; no new pools or fluxes. The MeHg balance (HG_MEHGBAL) and the T3 species closure
  hold as now.

## 4. Switches and parameters (all default off, bitwise identical when off)

| key | values (default) | meaning |
|---|---|---|
| `hg_t4` | 0/1 (0) | master. Needs hg_mehg 1, hg_t2 1, hg_t3 1. With hg_t4 1 and every sub-key at its default the run must equal T3K bitwise (f_w applied only when `hg_t4_wet` 1) |
| `hg_t4_wet` | 0/1 (0) | apply f_w to the proxy driver (replaces satd) |
| `hg_t4_wet_ch4` | 0/1 (0) | also weight the CH4 driver by f_w |
| `hg_t4_fmin` | 0..1 (0.02) | residual methylation, unsaturated |
| `hg_t4_shalf` | 0.05..1 (0.8) | half-saturation index |
| `hg_t4_a` | 1..20 (4) | steepness |
| `hg_t4_k_meth` | 0..1e9 (absent = hg_t2_k_meth_proxy) | k_m used with f_w (refit only if the T4 runs need it) |

- W-B needs no key. It is a run set-up: the Toolik fen cell gets CMT55 (or the fen CMT chosen) in a COPY of the
  veg / run-mask inputs, plus the wetland block as now.
- New outputs (spec rows invalid by default): HG_T4FW (layer f_w, monthly) and HG_T4S (layer S, monthly).
- Parse errors: the sub-keys without hg_t4, hg_t4 without hg_t3, and out-of-range values.

## 5. Tests

- **Unit (`tests/unit/test_hg_tracer.cpp`):**
  - parse defaults / ranges / dependencies;
  - f_w monotone in S, f_w(1) = 1, f_w(0) = f_min, and f_w = 0 contribution for frozen layers;
  - hg_t4 0 vs hg_t4 1 with `hg_t4_wet` 0: bitwise in mehg_month;
  - MeHg balance to round-off over random months;
  - replacement, not stacking: driver B with T4 on has no satd factor.
- **Identity (model runs):**
  - arm (a) protocol with hg_t4 absent vs explicit hg_t4 0 vs hg_t4 1 + sub-keys off: `cmp_m5.py`, 0 differences.
  - Hg-off run: bitwise.
- **Regression:** the default regression set (Hg off): bitwise.

## 6. Validation data and targets

| target | value | source | used for |
|---|---|---|---|
| fen %MeHg | 1.6-2.4 % (fen class 2.0 %) | Thompson et al. 2025 class targets (T3 design) | **primary**: the HPQ miss (5.9 %) |
| fen MeHg export, May-Oct | 2-50 ng/m2 | Thompson et al. 2023 peatland catchments 5.2-36 ng/m2 per open-water season | **primary**: the HPQ miss (167) |
| TVC / HPC %MeHg, ratio | 0.56-0.84 / 0.08-0.12 / 4.67-10.5 | T3K bands | must not break (HPX 7/7) |
| wetland / upland MeHg yield | 26-79x | St. Louis et al. 1994 | report-only, Toolik 6 + 6 drainage contrast |
| fen vs bog porewater MeHg | 4.5-14.5x | Gordon et al. 2016 | report-only |
| collapse fen vs plateau %MeHg | 13x | Tarbier et al. 2021 | report-only (TVC-type vs HPC-type) |
| tracer k_m plateau < bog < fen | 8e-4, 4e-3, 0.059-0.146 /d | Thompson et al. 2025 | bound on any class factor (<= 15x poor fen / bog) |

Validation runs:
1. **W-B at Toolik:** the fen cell on CMT55 + the P1 thermal values. First a CMT55 permafrost / NPP check at Toolik (n = 1), then T3K
   unrefitted. Success = fen %MeHg and export in band with TVC / HPC unchanged (they do not use CMT55).
2. **W-A:** 6 + 6 CMT06 cells (well / poorly drained, copied run-mask; n = 12 <= 75), proxy driver with hg_t4_wet 1:
   - fit f_min / S_half (2 parameters) to the fen class target with the upland cells as the contrast (report-only 26-79x);
   - then re-score T3K for TVC / HPC: all 9 bands and 7 primaries must hold, or k_m gets one refit.
3. **Warming:** W6 +8 C on the fen with T4 on, to check that the 2026-11 fen-collapse regime (hydrology) is not amplified by f_w.

## 7. Effort and risk

| step | work | runs | estimate |
|---|---|---|---|
| W-B CMT55 Toolik fen check + T3K score | set-up, n = 1 + one HP set | about 10 min of runs | 0.5 day |
| T4 code (parse, f_w, outputs) | `HgTracer.h` (mehg_month, parse), `Cohort.cpp` (pass S / WT; most of it is there for satd) | none | 1 day |
| unit + identity tests | as section 5 | 2 identity sets | 0.5 day |
| W-A fit (6 + 6 cells) and T3K re-score | 2-parameter fit, 10-20 sets of 12 cells | about 2 core-h | 1-1.5 days |
| docs, figures | work notes with plots | | 0.5 day |
| **total** | | | **about 3.5-4 days** |

Risks:
- S in partly frozen layers is noisy. Mitigation: use the monthly mean of daily S, as satd does.
- f_min / S_half are collinear with k_m. Mitigation: fit them on the fen only and keep k_m fixed unless TVC / HPC break.
- CMT55 shares `snwdenmax` 136 / `nfactor(w)` 0.529 with the old CMT06 set, so it may lose permafrost at Toolik for the same reason
  (HG_ON_PROD_2026-12-16 section 1). Check this first; if needed, give it the same P1 thermal pair on a copy, as a proposal.

## 8. Decisions needed before coding

1. W-B first (fen CMT for the Toolik fen), then W-A: yes / no.
2. Which fen CMT: CMT55 (Arctic Fen, Imnavait calibration; recommended), CMT93 or CMT32.
3. Whether T4 should replace driver B's satd factor (recommended) or multiply it.
