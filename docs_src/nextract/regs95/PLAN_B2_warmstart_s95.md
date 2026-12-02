# PLAN B2 warm start (section 95 item 4) — plan only, nothing implemented; DEPENDENT ON ITEM 1

**Status.** Plan text, 0 core-h. [CE] = Calibration-expert, PROVISIONAL. **[CE] recommends holding B2 until the deep-N source (item 1: the ungated deep-C humic->mineral transfer) is fixed and the C:N profile is rechecked; this plan adopts that hold.**

## 1. What changes after item 1
- The deep mineral C:N of 38-41 and the B2b ("rest") increment in section 94 were computed on a profile shaped by two things:
  - (i) the ungated transfer, which puts C and N at C:N about 107 into every mineral layer;
  - (ii) frozen RH without N release.
  Increments must be **recomputed after the fix arm** (d2m_transfer_gate 1, plus rh_frozen_mode 1 if approved).
- The B2a band (top mineral 0.25 m to max ALD + 0.5 m = 1.25 m) keeps its definition. Its current increments (CK restart; section 94) are:
  - **21: +985** (active 772, permafrost 213);
  - 18.9: +1151;
  - 22.5: +886;
  - 24.6: +767.
- B2b is not planned until a clean profile exists, which needs a 2000-yr eq with the gate.
- **The retained-gain baseline changes:** CK's net N gain of 0.099 g N m-2 yr-1 is smaller than the 0.143 that the transfer buries in the mineral column. With the gate on, the gain and the organic-layer N both shift, so "retained gain vs CK" has to be measured against the gate-on control, not CK.
- **L4-L6 C:N 139-350 is mainly organic N uptake (and probably root litter), not the transfer** (item 1). B2a would add +590 g N to these three layers at 21. They are rooted, and n_org_uptake 1 takes ORGN directly, so they are the first stranding and uptake-pulse risk.

## 2. Switch design (default off; a one-time initial N addition recorded in the run record)
- `model_settings.n_b2_warm`:
  - 0 = off (default, bit-identical);
  - 1 = B2a;
  - 2 = B2a + B2b (projections only, after the clean profile);
  - anything else is FATAL.
- `model_settings.cn_min_target`: real, 10-40, FATAL outside; headline 21, arms 18.9 / 22.5 / 24.6.
- `model_settings.b2_depth_below_ald`: default 0.5 m. The max ALD is taken from the restart's ALD history if present, otherwise from a required `b2_maxald` key (FATAL if missing).
- **Applied once**, in `Cohort` after the restart is read (eq continuation, TEM_EQ_FROM_RESTART=1), before the first month:
  - per mineral layer in the band, `dN_i = max(0, C_i / cn_min_target - ORGN_i)`, added to ORGN_i;
  - AVLN untouched; no C change.
- **Bookkeeping:**
  - The addition is NOT NINPUT. It is written to `output/b2_warm_record.json` (per-layer C, ORGN before and after, dN, band limits, target, restart md5) and as one line in the run record (prep script).
  - The closure gate starts at year 1 after the addition, and the total is reported separately.
- **Double-application guard:** the output restart carries the attribute `b2_applied = target`. Reading a restart that has it with n_b2_warm > 0 is FATAL, unless `b2_allow_reapply 1` (default 0).
- **Tests:**
  - parse cases;
  - dN >= 0, with only band layers changed;
  - column N increases exactly by the sum of dN;
  - switch off is bit-identical (75-yr compare against binR94, as in section 94);
  - the guard FATAL.

## 3. Checks (pre-registered [CE])
- **Stranding flag:** organic-band AVLN and active-layer mineral AVLN each <= 2x the reference (window means).
- **Per-layer C:N drift** in B2a layers <= the reference drift (%/100 yr).
- **Retained gain** reported against the gate-on control.
- **X3 carbon band:** NPP and uptake are expected to rise. The X3 band definition and window must be named before the first run (decision).
- Toolik organic C:N 36-79 is used as a band [CE].
- The PREREG §8/§9 metrics (a)-(c) and gates G1-G5 apply as for any arm.

## 4. Sequence and cost (estimates)
1. Item-1 fix arm: d2m_transfer_gate 1 (± rh_frozen_mode 1), 300 yr from the CK restart: 0.02-0.04. Recheck the C:N profile and the deep gain; optionally a 2000-yr eq for a clean profile (0.13).
2. Recompute the B2a increments on the fixed profile (read, about 0).
3. B2 code + tests + bit-identity: about 0.03.
4. 4 targets x 300 yr (about 70 s each): about 0.08, with n_sink_budget on only if the coupling arm carried (section 95 item 3: TTB carried, fallback active).

Total for the B2a path after the fix: about 0.11 core-h, plus 0.02-0.17 for step 1.
