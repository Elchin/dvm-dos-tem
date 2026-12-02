
## Section 98 (Elchin, widget t320s2688, approved Dec 1 2026): gate 3 build and first check, frozen-respiration options (i) and (ii)

Standing rules applied:
- vm.sh only; n ≤ 75; ≤ 4 runs at once, 1 core each; -j1.
- **No rm in any form** (mkdir -p and mv only; build timing files go to ~/tem-dev/hg_t2/tmp98/, not /tmp).
- No pushes; no in-place parameters/ edits; new output dirs only; copies of the CK restart; nothing adopted.
- New switches default-off, bit-identical, with tests.

All times are ET (UTC−5); work ran 8:00–8:15 PM ET. Total used: **0.0596 of 0.145 core-h**.

### Decisions recorded (PREREG §11)
- Plain T1 r=0.3 is the leading candidate; the budget form is carried but not leading.
- Gate 0 (P0/CK) stays the carry reference until gate 3 is checked.

### Code (one tree b98, binR98 md5 844712e2…, build -j1 30.7 core-s, shared by items 1 and 3)
Header `include/FrozenGate98.h`; patches `patchW98.py` (Soil_Bgc, ModelData, Cohort; Integrator unchanged).
- **`d2m_transfer_gate 3`:**
  - Both transfer paths (deep_carbon 1 = the CK path, and the legacy path) use the gate-1 donors and thawed-thickness receiver weights.
  - The donor factor is 1 instead of f when f > 0, so the full gate-0 amount moves. f = 0 means nothing moves.
  - The parser now accepts 0–3.
- **`rh_deep_frozen_mode 1` (option i):**
  - In the thawfrac_decomp-1 modifier, the legacy frozen term below the permafrost table, (1−f)(1−w)·rhmoistfrozen·Q10^(min(ts,0)/10), is removed.
  - The thawed share is rescaled so the thawed-part RH (the N-mineralisation gate) is unchanged.
  - The table depth is the one rh_frozen_mode 1 uses.
  - **Value 2 (a steeper sub-zero dependence) is not implemented:** no sourced value was verified in this section, so the parser rejects it with a FATAL.
  - Requires thawfrac_decomp 1.
- **`rh_frozen_nrelease 1` (option ii):**
  - Monthly, after the soil step, the frozen-part RH above the table releases N at the layer pool N:C from ORGN into a held pool. The held N goes to the layer's AVLN in the first month that layer has ts > 0.
  - Held N of layers that disappear goes to the deepest AVLN.
  - Year-end `FRZN` lines (held N, in, out) are written to run.log.
  - **Limitation:** the held pool is not in the restart, so it is for continuous runs only.
  - Requires thawfrac_decomp 1.
- **Tests:**
  - test_d2mgate_s98: the b85 d2mgate suite with "3 is FATAL" replaced by "3 accepted, 4 FATAL", plus 3 gate-3 legacy-path cases. The old b85 object is left out of the unit link (superseded).
  - test_frz98_s98: gate-3 deep-C cases (full gate-0 donor amount, only thawed receivers, C and N conserved over 36 combinations), parse/ModelData wiring, stopBelow, nrelLayer.
  - All suites: 120 cases, 167873 assertions, 0 failed.
- **Bit-identity (binR98, 10 yr, all new keys off):**
  - gate 0 vs the P0 prefix: all shared non-restart outputs identical;
  - gate 1 vs the G1 prefix: 119 compared, 0 non-restart differences.

### Item 1: gate 3 first check, 300 yr, CK + gate 3 from a copy of the CK restart (N2_T_R98_G_G3T; cap 0.03, used 0.0257)
Scripts: `g98.py`, `an98.py` (§8). Reference: P0 (gate 0, same start and years). Spec adds monthly TLAYER and the C-closure terms (output only).

| years 201–300 | P0 | G1 (gate 1) | G3T (gate 3) | check |
|---|---|---|---|---|
| ALD (m) | 0.693 | 0.638 | 0.695 | ΔALD +0.22 cm: **pass** (§79: ≤ 2 cm) |
| T5 JJA / DJF / ann (°C) | n/a | n/a | 4.22 / −4.88 / −1.77 | **not checked**: P0/CK has no TLAYER output |
| organic thickness (m) | 0.2498 | 0.2708 | 0.2515 | +0.0017 m: **pass** (≤ +0.005) |
| organic N, end (g N/m²) | 102.3 | 128.6 | 117.3 | **+14.7 %: fails** the PLAN's PROPOSED ≤ +2 % (organic C only +0.7 %) |
| never-thawed L9–L18 N change | +25.75 mg N/m/yr | 0 | **0** | transfer into frozen layers = 0: **pass** |
| never-thawed dC (g C/m/yr) | −0.5 to −0.66 | −1.24 to −1.41 | −1.24 to −1.41 | frozen RH, not touched by gate 3 |
| N closure (residual mean / max) | closed | closed | 1.5e-7 / 5.3e-5, **closed** | pass |
| C closure (mean / max, g C/m²/yr) | | | −0.0036 / 0.0079 | pass (§79-type threshold 0.015) |
| NPP | 111.4 | 123.9 | 122.0 (+9.5 %) | inside the G3 ±10 % gate, barely |
| active mineral C:N (L4/L5/L6) | 320/360/153 | 280/278/144 | 312/355/167 | still far above Koyama 18.9–22.5 |
| §8 vs P0 | | | (a) +4.3 % neutral, (b) 0.889 improved, (c) 1.26 improved | **not carried**: G2 DIN fails; 0 events |

- **Reading:**
  - Gate 3 removes the ALD drop and the organic thickening of gate 1.
  - Organic N still builds up, with a lower C:N rather than more thickness, and NPP stays about +10 %.
  - The extra N in the active layers did not lower active mineral C:N.
- **Verdict: item 1 is not passed.**
  - **T5:** ΔT5 vs CK could not be checked. P0 has no TLAYER, and a CK reference with TLAYER (300 yr, about 70 core-s) would have taken item 1 to about 0.045 against its 0.03 cap.
  - **Organic N:** +14.7 % fails the pre-stated organic-N limit.
- **Item 2 was therefore not run.**

### Item 2: reruns on gate 3 (cap 0.065): NOT RUN (item 1 not passed; reasons above). Used 0.

### Item 3: frozen-respiration options (cap 0.05, used 0.0340); gate 1 used because item 1 did not pass
- **Pre-registered check: gate 1 + rh_deep_frozen_mode 1, 300 yr (N2_T_R98_F_I). PASS.**
  - All never-thawed layers L9–L18 have ΔC = 0.0000 g C/m/yr and ΔN = 0.000000 g N/m/yr. For comparison, gate 1 alone gives ΔC −1.24 to −1.41.
  - N closed (−2.3e-6 / 3.1e-5); C closure −0.0004 / 0.0026.
  - **vs G1:** ALD 0.620 vs 0.638 m (−1.7 cm); NPP 122.7 vs 123.9; organic N 129.1 vs 128.6; §8 vs G1 all neutral. It fails G2 DIN and DON against the G1 reference (G1 shares the G2 DIN failure vs P0); 0 events.
- **Option (ii) closure: gate 1 + rh_frozen_nrelease 1, 100 yr (N2_T_R98_F_II). Closed once the held pool is counted.**
  - Residual with the held pool: mean −3.8e-6, max 5.8e-5.
  - Without it, max 0.086, because the held pool sits outside the output pools.
  - **About 0.48 g N/m²/yr cycles through the hold**, almost the whole 0.6 g N/m²/yr input. That is gross release at pool N:C with no immobilisation. Held N at year end is about 0.21 g N/m².
  - **Effects vs G1, years 1–100:** NPP 135.5 vs 121.2 (+12 %); ALD 0.657 vs 0.690 m; net gain 0.052 vs 0.097 (more of the released N is lost at thaw).
  - This is a large change; it needs a 300-yr §8 score before any use.

### Slips
- None in the runs.
- **Earlier slip, reported in §97:** an `rm -rf` on empty /tmp folders on the box.
- **Scope notes:**
  - option (ii) works at monthly resolution, not per integrator step as the s97 PLAN wrote;
  - option (ii) uses RH (the CO2 flux) as the respired C;
  - the held pool is not in the restart.

### Decisions for Elchin
1. **Gate 3 completion:** approve a 300-yr CK reference with TLAYER (about 0.02 core-h) to finish the T5 check? And is organic N +14.7 % with thickness unchanged acceptable, or does it fail "no organic thickening"? (The PLAN wrote the +2 % N limit.)
2. **Reruns on gate 3:** if 1 is accepted, run the three gate-3 reruns (0.065)?
3. **Option (i):** keep (stop only), and score it vs P0 on gate 3 if gate 3 is accepted? Or source a sub-zero sensitivity for value 2?
4. **Option (ii):** about 0.48 g N/m²/yr through the hold and NPP +12 %. Score it at 300 yr, or lower the release (net of immobilisation, as winter_nmin does)? Restart support would need a RestartData change.

Figures:
- fig195 `hg_t2_fig195_s98_gate3_check.png` (item 1);
- fig196 `hg_t2_fig196_s98_frozen_rh.png` (item 3).
