# PLAN B2 rethink (section 94 item 4) — plan only, 0 model core-h, nothing implemented

**Status.** Plan text. The numbers come from one read of existing CK output (N2_T_R89_C_K: `restart-eq.nc` per-layer rawc/soma/sompr/somcr/orgn/avln, yearly `ORGN`, `LAYERDZ`, `LAYERTYPE`, `ALD`; script `src/b2a94.py`, data `data/dataN94_b2a.json`, booked 0.26 s). The Calibration-expert steering (Dec 1, 6:57 PM ET) is **PROVISIONAL** and marked [CE] where used. Sources are cited only where I read them (section 93 list); Mack 2004 has still not been read.

## 1. The +5036 figure was a cold-start number; from the CK end state the increment is 2-3x smaller
- Section 93 computed +5036 g N m-2 from the **CMT06 init parameters** (initminec 175000 g C m-2 at C:N 24.6 against the legacy 2078 g N). That is the right number for a **cold start**.
- In the CK end state (yr 2000), mineral layers hold **96 264 g C m-2 and 2 257 g N m-2** (column mean C:N 42.7). The organic layers (types 1-2) hold 10 559 g C and 105.7 g N. Raising the mineral layers of the **CK restart** to a target C:N needs:

| target mineral C:N | full column (B2a+B2b) | B2a: top mineral (0.25 m) to max ALD + 0.5 m (1.25 m) | of which active (layer top < max ALD 0.75 m) | of which permafrost (0.75 to 1.25 m) | B2b rest (1.25 to 5.45 m) | B2a in NINPUT-years (0.60) |
|---|---|---|---|---|---|---|
| 18.9 (Koyama lower) | +2 836 | +1 151 | +887 | +265 | +1 685 | 1 920 |
| **21 (headline [CE], Koyama ~21)** | **+2 327** | **+985** | **+772** | **+213** | **+1 341** | **1 640** |
| 22.5 (Koyama upper) | +2 021 | +886 | +703 | +183 | +1 135 | 1 480 |
| 24.6 (whole-soil arm) | +1 656 | +767 | +621 | +146 | +889 | 1 280 |

(The bottom layer, 4.45-5.45 m with 672 g C, sits at C:N 9.1 and gets a negative increment of about -42 g N at 21; the full-column sums are net of it. All B2a layer increments are positive.)
- **Active/permafrost split:** "active" is layers whose top is above the max ALD of the last 100 yr (0.750 m; mean 0.704 m). Layer 8 (0.65-0.85 m) straddles the ALD and is counted as active.
- Koyama's values are from the top 5 cm of the mineral horizon. Using them for the whole B2a band, and even more for B2b, is an extrapolation. **Data gap [CE]:** I have no verified deep (> 0.3 m) mineral C:N for Toolik tussock.

## 2. CK per-layer C:N (end state) and where the ORGN gain went
- Organic: L1 86.9, L2 89.1, L3 106.3 (types 1-2; L0 moss holds no C).
- Top mineral layers are extremely N-poor: **L4 310.8, L5 350.4, L6 139.2** (0.25-0.55 m). Then L7-L17 sit at a uniform **38-41**, and L18 is 9.1.
- At C:N 21, L4-L6 alone take +590 of the +985 B2a increment.
- **[CE] check — NOT supported:** the expert expected the +143-187 g ORGN gain to sit in the B2a layers. It does not.
  - Over 2000 yr, column ORGN rose by +156 (2206.8 to 2362.8). Grouping the layers by end-of-run geometry:
    - deep mineral (top >= 1.25 m): 1441 to 1750, **+309**;
    - B2a band: 637 to 507, **-130**;
    - organic: 129 to 106, **-24**.
  - The organic stack changed layer count, so the year-1 sums for the upper layers are approximate.
  - Over the last 1000 yr: deep +127.4, B2a -13.4, organic -21.6. Within B2a, L4-L6 lose (-8.2, -7.7, -17.8) and L7-L10 gain (+2.0, +6.1, +6.1, +6.1).
  - **The deep gain is uniform per unit thickness: +30.3 g N per m of layer per 1000 yr** (0.3 m layers +9.10, 0.5 m +15.16, 1.0 m +30.32). That is about 0.030 g N m-3 yr-1 down to 5.45 m, in layers that should be permanently frozen.
- **Consequence:** the [CE] premise "frozen ORGN is inert because getNetmin is gated on ts>0" does not hold for CK as run. Some process adds N to deep frozen mineral layers in proportion to dz, and it takes essentially all of CK's net N gain (0.092 of 0.0993 g N m-2 yr-1). It is not identified [U]. Candidates to check by code read only (0 core-h), with no conclusions drawn here:
  - frozen-layer immobilisation not gated on ts;
  - the n_safetynet_conserve 2 debt return;
  - a dz-weighted rescale or redistribution;
  - the per-layer DON/N bookkeeping.
- **This must be identified before B2a/B2b is designed:** a "frozen inert" deep stock that in fact accumulates would drift away from any target set at the boundary.

## 3. Options (increment, convergence, stranded-AVLN risk, run cost)
Convergence column: the increment is treated as an **initial stock** [CE]. The "years" given are only the scale at which the model's own input would supply it: increment / NINPUT 0.60, and increment / CK net gain 0.0993 in brackets. Judge B2 by **per-layer C:N drift and retained gain**, not by increment size [CE].

| option | increment at C:N 21 | input-years | stranded-AVLN risk | run cost (est.) | verdict |
|---|---|---|---|---|---|
| O1 full column, cold start (section 93 plan) | +6 255 at 21 vs init params (+5 036 at 24.6) | 10 400 (63 000) | high; the INITA precedent stranded 3.5 g N m-2 AVLN | pr100 + eq2000 x 3 arms = 0.37 | superseded by O2/O3 |
| **O2 B2a from the CK restart (top mineral to max ALD + 0.5 m)** [CE] | **+985** (active 772, permafrost 213) | 1 640 (9 900) | **moderate to high**: 590 g goes into L4-L6, the thawed mineral layers with the largest relative jump (ORGN x15-x20), so net mineralisation rises where T1/T2 coupling events occurred (L4, L6). Needs n_sink_budget on. | code + tests + bit-identity about 0.03; 75-yr confirm per arm 0.005; 300-yr per arm 0.02; 4 targets x 300 yr about 0.08 | **lead, after the deep-gain mechanism (section 2) is explained** |
| O3 B2b full column from the CK restart (projections) [CE] | +2 327 (B2a 985 + rest 1 341) | 3 880 (23 400) | low while frozen (if the deep layers really are inert, which section 2 questions); high on thaw (it is the thaw-release stock) | same code as O2; the projection runs are costed separately | apply together with O2 for projections, or taper (section 4) |
| O3' active only (top < max ALD) | +772 | 1 290 | as O2; leaves a C:N step at 0.75 m that the ALD will cross in projections | as O2 | not recommended (step inside the seasonally varying ALD band) |
| O3'' top N cm of mineral (e.g. 30 cm = L4-L6) | +590 | 980 | highest per gram (all of it lands in the N-poor thawed layers) | as O2 | not recommended: arbitrary depth; equals drift-targeting here by coincidence |
| O4 smaller target chosen to shrink the increment | e.g. +767 at 24.6 for B2a | 1 280 | slightly lower | as O2 | **rejected as the headline** [CE]; 24.6 and 18.9/22.5 stay as sensitivity arms |
| O5 phased increment in time (e.g. 25/50/100 % over 3 restarts) | same total | same | lower per step (smaller AVLN pulse) | 3x the arm cost (about 0.06 per target at 300 yr) | only as a numerical fallback if the one-step O2 restart gives safety-net events with n_sink_budget on |
| O6 C:N target only where drift is observed | B2a layers losing N in the last 1000 yr: L4-L6 (+590 at 21) | 980 | as O3'' | as O2 | folded into O2's per-layer C:N drift check; not a separate arm |
| O7 deep frozen mineral N treated as inert (leave deep N at its model value) | = O2 | = O2 | = O2 | = O2 | **premise contradicted by CK** (section 2); a decision after the mechanism check |

## 4. Proposed sequence and pre-registered checks [CE, PROVISIONAL]
1. n_sink_budget (done in section 94 item 2; default off; 0 events in the 75-yr T1+T2 confirm).
2. T1/T2 (+ n_sink_budget) scored under PREREG section 8/9 (300-yr arms against P0). Only an arm that carries goes forward.
3. **0-core-h code read** of the deep frozen ORGN gain (section 2) — prerequisite for B2a.
4. B2a: switch `n_b2_mode` (0 off; 1 = B2a; 2 = B2a + B2b), `cn_min_target` (21 headline, 18.9/22.5/24.6 arms), applied once to a restart copy with a record of the applied increment per layer, plus a restart-mismatch warning (section 93 plan).
   - **Boundary:** to avoid a sharp C:N step at 1.25 m, apply B2b together with B2a for projections, or taper the target linearly from the B2a value at 1.25 m to the layer's own C:N over the next 0.5 m. The taper is a proposal; it has no source.
5. **Pre-registered flags:**
   - **stranding:** organic-band AVLN and active-layer mineral AVLN each <= 2x CK (window means);
   - per-layer C:N drift in B2a layers <= the CK drift;
   - retained gain reported against CK 0.0993;
   - **X3 carbon-band check:** NPP and uptake are expected to rise [CE], and every B2a arm must be checked against the X3 carbon band. This needs the X3 band definition and window to be named before the first run.
   - Toolik organic C:N 36-79 is used as a band, not a target [CE].
6. Costs, B2a path, estimated: code + tests + identity about 0.03; 4 targets x 300 yr about 0.08; total about 0.11 core-h. B2b projections are not costed.
