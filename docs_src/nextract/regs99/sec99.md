
## Section 99 (Elchin, widget t320s2695, approved Dec 1 2026): gate-3 T5 check, T1 candidates on gate 3, option (ii) v2 plan

Standing rules applied:
- No rm anywhere (mkdir -p and mv only); vm.sh only; n ≤ 75; ≤ 4 runs at once, 1 core each.
- Copies of the CK restart; new output dirs only (created before any scorer wrote); no pushes; nothing adopted.

All times are ET (UTC−5); work ran 8:15–8:25 PM ET. Total used: **0.0610 of 0.085 core-h**.

### Decisions recorded (PREREG §12)
- Gate 3's +14.7 % organic N is accepted; the +2 % limit is dropped for gate 3.
- Option (i) stays stop-only and is scored once a gate is accepted.

### Item 1: CK reference with layer temperatures, and the T5 check (cap 0.02, used 0.0196)
- **Reference run:** N2_T_R99_K_CKT, 300 yr, gate 0, binR98, from a copy of the CK end state. Its spec is nup + monthly TLAYER (output only).
- **Bitwise equal to P0** for yearly ALD and ORGN, so it is a valid stand-in for P0/CK.
- **Not rerun:** the existing gate-3 run N2_T_R98_G_G3T already had TLAYER. Script: `t99.py`.

| years 201–300 | CK (gate 0) | gate 3 | Δ | §79 band |
|---|---|---|---|---|
| T5 JJA (°C) | 4.205 | 4.225 | +0.020 K | pass |
| T5 DJF | −4.881 | −4.880 | +0.001 K | pass |
| T5 annual | −1.777 | −1.772 | +0.005 K | pass |
| T50 / T100 annual | −2.354 / −2.371 | −2.353 / −2.371 | +0.001 K | pass |
| ALD (m) | 0.6931 | 0.6953 | +0.22 cm | pass |

- **Final verdict, gate-3 first check: PASS.** ALD and T5 pass; thickness +0.17 cm passes; the organic-N limit is dropped (PREREG §12); the L9–L18 transfer is 0; N and C budgets close (§98).

### Item 2: T1 candidates on gate 3, 300 yr, §8 (cap 0.065, used 0.0414)
- **Runs:** N2_T_R99_V_R03G3 (plain T1 r=0.3 + gate 3) and N2_T_R99_V_TTBG3 (T1 r=0.3+T2+budget + gate 3), binR98.
- **CK-on-gate-3 arm reused:** N2_T_R98_G_G3T has the same config (CK + nleach_split_out 1 + gate 3) and binary.
- **Scripts:** `an99.py` (= an98 + R99 sites), `g98.py`.

**Against P0 (the carry reference):**

| arm | (a) dU | (b) CN_org | (c) org_ugg | carried | gates failed | NPP | ALD (m) | active mineral C:N L4/L5/L6 |
|---|---|---|---|---|---|---|---|---|
| P0 (reference) | | | | | | 111.4 | 0.693 | 320/360/153 |
| CK gate 3 | +4.3 % | 0.889 | 1.26 | no | G2 DIN | 122.0 (+9.5 %) | 0.695 | 312/355/167 |
| T1 r=0.3 gate 3 | +6.3 % improved | 0.841 | 1.62 | **no** | **G3 NPP (+12.4 %)** | 125.3 | 0.683 | 296/327/158 |
| T1+T2+budget gate 3 | +2.5 % | 0.820 | 2.54 | **no** | **G3 NPP (+13.3 %)** | 126.2 | 0.694 | 289/325/158 |

**Paired comparison, arm minus the gate-3 CK, clearly labelled as a paired sensitivity:**

| arm | (a) | (b) | (c) | carried | gates failed | ΔNPP | ΔALD |
|---|---|---|---|---|---|---|---|
| T1 r=0.3 | +1.9 % | 0.945 | 1.29 | **yes** | none | +3.3 | −1.2 cm |
| T1+T2+budget | −1.7 % | 0.922 | 2.02 | **yes** | none | +4.2 | −0.1 cm |

- **On all runs:** 0 safety-net / give-up events; N closed (residual max ≤ 5.7e-5); G4 pass (vegetation first differs in month 5, physics on day 177).
- **Reading:**
  - On gate 3 the T1 arms behave as they did on gate 0 relative to their own control.
  - Against P0, the gate-3 NPP rise (+9.5 %) plus the T1 effect (+3 to +4) pushes NPP past the G3 ±10 % gate.
  - Active mineral C:N falls a little with T1 (L4 312 → 296/289) but stays far above Koyama 18.9–22.5 (B2a still needed).
- **Not flagged:** T5 was inside the band, so no flag was needed.

### Item 3: option (ii) v2 plan (0 core-h): `PLAN_frz_nrelease_v2_s99.md`
- **Net release:** `rh_frozen_nrelease 2` uses the winter_nmin expressions (frozen water, rhmoistfrozen scalar). Positive net goes to the hold; immobilisation draws the hold first, then AVLN, under the G1 limiter. FATAL together with winter_nmin.
- **Restart:** held pool in a sidecar file `restart-eq.nc.frzhold.txt`, as the NSTARVE sidecar; no RestartData.h change.
- **Resolution:** monthly, with a pre-stated criterion for moving to per-step.
- **Tests:** unit tests, a closure including the hold, and a bitwise 50+50 vs 100-yr restart-chain check.
- **Cost:** about 0.047 core-h, plus about 0.026 if per-step is needed.

### Slips
None.

### Decisions for Elchin
1. **Carry reference:** switch to gate 3? It passed the first check, but against P0 both T1 arms then fail G3 NPP. Paired against the gate-3 CK, both carry.
2. **NPP gate:** if gate 3 becomes the reference, is the G3 NPP gate judged against P0 or against the gate-3 CK? Alternatively, approve a gate-3 + option (i) control (300 yr, about 0.02 core-h), the pending scoring of option (i).
3. **Option (ii) v2:** approve the build (about 0.05)?
4. **B2a (active mineral C:N):** is still far above Koyama on every arm. Resume the warm-start plan from the chosen reference?

Figures:
- fig197 `hg_t2_fig197_s99_gate3_T5.png` (item 1);
- fig198 `hg_t2_fig198_s99_gate3_candidates.png` (item 2).
