# PLAN (§99 item 3, 0 core-h): rh_frozen_nrelease v2: net release, held pool in the restart, step resolution if needed

Status: PLAN only. It replaces option (ii) of §98, which released gross N at pool N:C: about 0.48 g N/m²/yr through the hold, NPP +12 % vs G1, and no restart support.

## 1. Net of immobilisation (as winter_nmin)
- **New value:** `rh_frozen_nrelease 2`. Value 1 stays as built in §98, for comparison.
- **Per layer, frozen part above the table** (rh_fz = RH × (1 − thawshare) × w_above), compute the net with the winter_nmin mode-2 expressions:
  - nimmob_fz = getNimmob(h2o_fz, C, ORGN, AVLN, ksn_fz, kn2), with h2o_fz and ksn_fz from winn::nimmobWater / winn::nimmobKsoil (frozen water; rhmoistfrozen scalar);
  - net = getNetmin(nimmob_fz, C, ORGN, rh_fz, nmincnsoil, decay, micbnup, ts_gate = 1).
- **net > 0:** ORGN → hold (released to AVLN at thaw, as v1).
- **net < 0 (immobilisation):** taken first from the layer's hold, then from AVLN, capped by limitedExtraction(−net, AVLN, n_extract_tau) (the G1 limiter), and booked to ORGN. Nothing beyond the cap.
- **Interaction:** FATAL with winter_nmin ≠ 0, because both would book the same frozen-part N.

## 2. Held pool in the restart: sidecar file, no RestartData.h change
- **Recommended:** write `restart-eq.nc.frzhold.txt` next to the restart (as the NSTARVE `restart-eq.nc.nstarve_y0_x0.txt` sidecar): numsl, then the held N per layer, %.17g.
  - Read it at start when rh_frozen_nrelease ≥ 1. A missing file means hold = 0, with one warning line (as for the BNF restart variables).
  - prep scripts copy it with the restart (they already copy the nstarve sidecar).
- **Alternative:** a `frz_hold` variable in RestartData. That changes RestartData.h, so every object that includes it must be recompiled (RestartData, Cohort, TEM and dependents, about 6–8 objects, about 45 s) and b87 RestartData.o can no longer be reused. Not recommended unless a NetCDF-only restart is required.

## 3. Time resolution
- v1/v2 work monthly, after the soil step, on the month-integrated frozen-part RH.
- **Criterion for moving to per-step:** step 1 stays monthly. Go per-step only if, in the v2 100-yr run, the monthly net flux into or out of the hold in any month exceeds 10 % of that layer's AVLN or ORGN change in the same month (PROPOSED). The concern is that the month lag then shifts the N timing visibly.
- **Per-step design, if needed:** add the hold as an integrated state (a new Integrator index block), net rates inside deltan/deltastate. That changes Integrator.cpp/.h, Soil_Bgc and Cohort, so it is a full rebuild of 4 objects plus the Integrator tests, about 30 s more.

## Tests (unit)
- **parse:** 0/1/2; 2 needs thawfrac_decomp 1; FATAL with winter_nmin ≠ 0; bad values FATAL.
- **net function:**
  - net > 0 moves ORGN to hold;
  - net < 0 draws hold then AVLN, capped by limitedExtraction;
  - ts > 0 releases hold to AVLN;
  - per layer, ORGN + AVLN + hold is constant (1e-12).
- **sidecar:**
  - write then read round trip is bitwise;
  - missing file gives 0 plus a warning;
  - numsl mismatch puts the held N into the deepest AVLN (conserves) plus a warning.
- **Defaults:** value 0 is bit-identical (10 yr gate 0 and gate 3 vs binR98).

## Conservation and run checks
- **Closure:** gate85 with S = ORGN + AVLN + VEGNTOT + hold (FRZN lines); |mean residual| ≤ 1e-4 and max ≤ 1e-3 g N/m²/yr.
- **Restart chain:** 50 yr then 50 yr from the 50-yr restart plus sidecar must equal the 100-yr continuous run bitwise (all yearly outputs). This is the test the v1 design would fail.
- **Size check (PROPOSED expectation):** flux through the hold well below the v1 0.48 g N/m²/yr. Report NPP, ALD and gain vs the gate control.

## Cost (estimate)
| step | core-s |
|---|---|
| build (Soil_Bgc, ModelData, Cohort, 2 tests, link, unit) | ≈ 32 |
| identity 2 × 10 yr + cmp | ≈ 6 |
| v2 100-yr closure run on gate 3 | ≈ 28 |
| chain 50 + 50 yr | ≈ 28 |
| 300-yr §8 score on gate 3 | ≈ 70 |
| analysis | ≈ 6 |

- **Total:** ≈ 170 core-s ≈ **0.047 core-h** (cap request 0.05).
- **If per-step is needed:** +≈ 35 core-s and a rerun of the closure and chain runs (+56), ≈ 0.026 more.
