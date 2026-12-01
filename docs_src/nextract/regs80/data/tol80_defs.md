# §80 item 4 (TOL): gate definitions, written BEFORE the rescoring (0 core-h, existing output only)

Written 2026-12-01 (America/New_York, before an80t.py was run). The numbers below were fixed from first principles and the float32 arithmetic, not tuned on the arms; the same definitions are applied to every arm (F1 FA/FB §78, INITA IA/IB and B6 BA/BB §79).

## TOL-N: N closure per year (replaces "<= 1e-3 g N m-2 yr-1")
- Residual as in §78/§79: r_N(y) = (Np(y) - Np(y-1)) - (NINPUT(y) - NLOST(y)), Np = VEGNTOT + ORGN + AVLN + DEADN + DWDN (column totals, yearly output), first and last model year of the stage excluded.
- **Tolerance: tol_N(stage) = max(1e-3, 4 * ulp32(M)), ulp32(x) = 2^(floor(log2 x) - 23), M = the largest yearly column ORGN of that stage and arm (g N m-2).** At M = 7,690 g: ulp32 = 4.88e-4, tol_N = 1.95e-3.
- Why ulp of ORGN: ORGN is the largest N stock (state held in float32 in the integrator and in the output), so it sets the rounding floor of any stock difference. Why k = 4: the annual balance differences two year-end stocks (each rounded to 1/2 ulp: at most 1 ulp), and the stock is advanced by 12 monthly float32 integrations in the year (random-sign roundings of up to 1/2 ulp each: about sqrt(12) * 1/2 = 1.7 ulp as an rms value); 1 + 1.7 = 2.7 ulp, rounded up to 4 for margin. The floor 1e-3 keeps the old tolerance where ORGN < 2,048 g (ulp32 <= 1.2e-4). Cumulative N tolerance (2e-2 g N per 1000 eq yr) is unchanged.
- After rescoring, the observed max |r_N| / ulp32(M) of every arm is reported as a check of k (not used to change k).

## TOL-L: layer gate (replaces "0 layer-count switches in the last 100 eq yr")
Why it changes: a count switch 19 <-> 21 layers is a change of the numerical discretisation of the soil (moss/fibric/humic layer split with the thickness of the organic horizon). It matters physically only if the structure is not stable or the stocks respond to it. The new gate tests exactly that, on the last 100 yr of the eq stage (years 901-1000, or 601-700 for B6):
- **(L1) no regime shift:** the modal layer count of the first 20 yr of the window equals the modal count of the last 20 yr (a persistent structural change = FAIL; an oscillation around a stable mode is benign).
- **(L2) no drift:** |OLS slope * 100 yr| / mean <= 0.5 % for total soil C (MINEC + SHLWC + DEEPC) and for total soil N (ORGN + AVLN) over the window. Basis: the float32 noise floor of the C closure (0.015 gC yr-1 on 1.2e5 gC = 1e-4 % per yr = 0.01 % per 100 yr) is 50x below this; the A/B soil-C review band is 2 %, 4x above.
- PASS iff L1 and L2 pass. Reported but not gated (information): the raw number of count switches in the window, the switch rate per 100 yr, the minority/majority years, and (L3) the difference of the mean total soil C and N between minority-count and majority-count years (a hysteresis indicator).
- Not used: any threshold on the raw switch count.
