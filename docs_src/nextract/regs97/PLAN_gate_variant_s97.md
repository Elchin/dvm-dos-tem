# PLAN (§97 item 1, 0 core-h): d2m_transfer_gate 3, the blocked deep->mineral transfer shared over thawed mineral layers

Status: PLAN only, nothing built. Calibration-expert additions are marked [CE].

## Why
Gate 1 (§96) scales the donor removal by f = thawed receiver thickness above max(ALD, previous-year ALD) / 5.2 m (about 0.1). The blocked part (1 - f, about 90 %) stays in the humic donor. That conserves N, but the organic horizon builds up: organic N 102.3 -> 128.6 g/m², organic thickness 0.239 -> 0.263 m, ALD 0.693 -> 0.638 m (-8 %) and NPP 111.4 -> 123.9 (+11 %). On those NPP and ALD numbers gate 1 fails the checks vs P0.

## Proposed switch
`d2m_transfer_gate 3` (0 = legacy, 1 = thaw-gated, 2 = off; 3 = new). Default stays 0 and the parser accepts 3.
- **Donor side:** removal as in gate 0 (f = 1, the full mobile amount `rhsum * mobiletoco2`), but only when some receiver thickness is thawed (etot > 0). C and N leave together, N at the donor C:N, or nothing leaves. This is the gate-1 rule.
- **Receiver side:** the gate-1 weights w[il] = thawed thickness of each top-mineral receiver / etot (sum = 1), reusing `d2mGateReceivers` as it is. No N reaches frozen receivers.
- **ALD = 0 or no thawed receiver:** f = 0 and nothing moves, as in gate 1.
- **Implementation:** the gate-1 branch with `const double fd = (d2m_transfer_gate == 3 && f > 0.0) ? 1.0 : f;` used in the donor removal; receivers unchanged. About 5 lines in Soil_Bgc.cpp and 1 line in the ModelData parse.

## Expected effects (hypotheses, to test)
- **Organic build-up:** the donor loses C and N at the legacy (gate-0) rate, so organic thickness and organic N should return to about P0 (0.239 m, 102 g N/m²). That removes the insulation that lowered ALD in gate 1.
- **ALD and T5:** ALD back towards 0.693 m (P0). Residual difference from where the material ends up (thawed mineral layers rather than the whole 5.2 m) should be small, because the mineral thermal properties do not depend on SOM in this setup [U, check].
- **Active mineral C and N:** the full transfer goes into the roughly 0.45 m of thawed mineral soil instead of 5.2 m. That concentrates it about 1/f ≈ 10x in the active mineral layers. Expect more mineralisation in the rooting zone, so NPP rises again. The size is the main uncertainty: NPP could go above gate 1, not just back to P0.
- **Active mineral C:N:** the donor material carries the humic C:N. Gate-1 active mineral C:N is 280/278/144 against Koyama et al. 18.9-22.5 [CE]. Gate 3 can raise these further if donor C:N > receiver C:N. Watch item: this is the B2a problem [CE].
- **Frozen N gain:** 0, as in gate 1 (no frozen receivers).

## Test design
1. **Unit tests:**
   - parse (0-3 accepted, 4/-1/1.5/bool FATAL);
   - gate-3 transfer total = gate-0 donor removal when etot > 0;
   - weights = gate-1 weights; ALD = 0 gives no transfer;
   - C and N conservation: donor loss = receiver gain, to 1e-12.
2. **Bit-identity:** 10 yr gate 0 and 10 yr gate 1 with the new binary vs binR94 (P0 / G1 prefix).
3. **First check [CE]:** 300 yr CK + gate 3 from the CK restart vs CK/P0 (gate 0), years 201-300.
   - ΔALD and ΔT5 within the REVIEW band (§79: ALD pass ≤ 2 cm, REVIEW 2-5 cm, fail > 5 cm; T5 as §79).
   - No organic thickening: organic thickness ≤ P0 + 0.005 m and organic N ≤ P0 + 2 % (PROPOSED thresholds).
   - Also report NPP (G3 ±10 %), frozen N gain (expect 0), active mineral C:N per layer, and closure (gate85).
4. **If it passes [CE]:** rerun CK, T1 r=0.3, and T1 r=0.3+T2+budget on gate 3 as the new standing reference (300 yr each, §8 scoring vs gate-3 CK). After that, B2a returns (warm start from the new reference, §95 plan) because of the C:N gap above. B2b stays for projections.

## Cost (estimate)
| step | core-s |
|---|---|
| build (Soil_Bgc + ModelData + link + unit) | ≈ 14 |
| 2 × 10-yr identity runs + cmp | ≈ 6 |
| 300-yr gate-3 run | ≈ 68 |
| analysis | ≈ 5 |

- **First check total:** ≈ 93 core-s ≈ **0.026 core-h** (cap request 0.03).
- **If it passes:** 3 × 300 yr + scoring ≈ 210 core-s ≈ **0.058 core-h** (cap request 0.065).
