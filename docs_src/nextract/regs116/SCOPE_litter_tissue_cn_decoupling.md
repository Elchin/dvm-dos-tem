# Scope note (S116): decoupling litter C:N from live-tissue C:N — future model development, no code

**Status:** scope only. Nothing implemented; no parameter changed. Written after §113–§115 (Toolik CMT06, RI candidate).

**Why.** In dvmdostem, monthly litterfall N = min(nfall·strn, litter C / tissue C:N). For CMT06, nfall ≥ cfall for every PFT/part except forb roots and deciduous stems, so the min is the second term: resorption is zero and **litter C:N equals live-tissue C:N** (§114). Tissue C:N = cnevenb × (1 + 0.000519·CO2) (≈ ×1.154). The litter-quality lever tested in §113–§114 (sedge/grass `cnevenbr` 58.1 → 45–46) therefore changes three things at once:
1. **Plant N demand and NPP** (C45 −2.3 %, C46 −1.0 % vs REF, y201–300).
2. **Litter C:N** fed to the 12-month `prvltrfcn` queue.
3. **Decomposition rate of all four SOM pools** in every layer that receives litter: kd = kdc·(ltrfcn/41.3)^−0.784 (`getKdyrly`). §115 attributed −429 g C m⁻² of the extra 150-yr L4–L6 loss (C45 vs RI) to this rate term alone, enough to fail the ±5 % deep-SOC gate.

Gough et al. 2012 (PANGAEA 10.1594/PANGAEA.810277, opened in §114) gives *live* root C:N 34 ± 5 (tussock) and 36 ± 3 (heath). It constrains tissue C:N, not litter C:N. So moving `cnevenbr` to 45 is tuning, not calibration.

**Candidate developments.** Each would be default-off, bit-identical when off, and come with unit tests and N closure.
- **A. Explicit resorption.** A per-PFT/part fraction r: litter N = (1 − r)·(litter C / tissue C:N), and the resorbed N goes back to labile N. Litter C:N = tissue C:N / (1 − r). This separates nutrient conservation from tissue chemistry, and it is the standard approach in other land models.
- **B. Rate effect on fresh litter only.** Apply the ltrfcn modifier only to the fresh-litter (raw C) pool, not to soma/sompr/somcr. Litter quality would then stop scaling the decay of old, deep SOM.
- **C. Layer weighting.** Weight `ltrfcn` per layer by that layer's actual litter-C share. Fine-root litter reaches the mineral layers through `getSoilFineRootFrac_Monthly` (ROOTTHICK 10 × 0.1 m).

**Data needed before any of these.** Measured senesced-litter C:N (leaf and root) for Toolik sedges and grasses, plus a decomposition-rate response to litter C:N. Neither source has been located or opened yet, so none is cited here. Live-tissue C:N (Gough 2012) would stay the constraint on `cnevenb`.

**Evaluation (when funded).**
- Toolik CMT06 RI protocol: carry rule §8, G1–G5, NPP −3 % soft, L4–L6 SOC ±5 %, organic C:N 36–79, L3 margin.
- A second site/CMT. Per §116, the CMT05 cell is in a different N regime, so a calibrated tundra site is needed.
- 300-yr runs plus 50+50 restart identity.

**Out of scope here:** root C:N changes (step 4 of the S116 plan says none), and any production change.
