# PLAN (§97 item 2, 0 core-h): frozen respiration below the permafrost table, and N release with frozen respiration

Status: PLAN only, nothing built. [CE] = Calibration-expert.

## Why rh_frozen_mode 1 misses the deep layers (code read, b97 Soil_Bgc.cpp 2283-2315, 3281-3297)
- `rhf_zt = rhFrozenTableDepth(ald, previous ald, d2m_ald_prevyr)`: the permafrost table depth.
- Per layer, under thawfrac_decomp 1:
  - `w_al = fracAboveDepth(z, dz, rhf_zt)` (the fraction of the layer above the table);
  - `efr_al = (w_al > 0) ? rhFrozenEfr(il, ts) : 0`;
  - `E = thawfracModifier(fthaw, ts, sws, thawshare, w_al, efr_al)`.
- In `thawfracModifier`, the frozen part is `efr = rhmoistfrozen * getRhq10(min(ts, 0))`, and only `if (w_al > 0)` is it blended with efr_al.
- Below the table, w_al = 0, so the **legacy expression is kept unchanged**: rhmoistfrozen × Q10^(ts/10). With fthaw = 0 the layer still respires at that rate.
- So mode 1 changes only the frozen rate **above** the table (unfrozen-water rate in the seasonally frozen active layer). It does nothing below the table.
- That is why frozen-layer dC was −1.25 g C/m/yr in both gate arms in §96. This replaces the [U] in sec96.
- The legacy branch (thawfrac_decomp 0, line 2290) also sets `rhmoist = rhmoistfrozen` for any ts < 0.

## Option (i) [CE]: never-thawing layers below the table
New key `rh_deep_frozen_mode` (default 0 = legacy, bit-identical):
- **1 = stop:** E = 0 for the part of a layer below the table (weight 1 - w_al) when the layer has ts < 0. In the blend, efr_below = 0, so E = f·eth + (1-f)·[w_al·efr_al + (1 - w_al)·0].
- **2 = steep:** efr_below = rhmoistfrozen × exp(k·ts) with k a steeper sub-zero sensitivity (k from sub-zero incubation studies, e.g. Mikan et al. 2002, doi:10.1016/S0038-0717(02)00168-2 [DOI to verify]; value [U], to be sourced before any run).
- **Scope:** only with thawfrac_decomp 1 (FATAL otherwise, to keep one code path). The table depth uses the same function as rh_frozen_mode 1, so it can be used with or without mode 1.
- **Implementation:** about 10 lines in thawfracModifier (an extra argument, the below-table weight), plus the parse and unit tests.

## Option (ii) [CE]: seasonally frozen layers (above the table, ts < 0): N released with C
- Today frozen-layer respiration removes C. N mineralisation in frozen layers goes through the winter immobilisation path, so pool C:N falls (frozen C:N drift −5.7 to −6.6 %/kyr, §96).
- New key `rh_frozen_nrelease` (default 0):
  - 1 = gross N release = RH_frozen × (ORGN/C of the pool) at each step, booked to a held pool `nfz_hold[il]`, not to AVLN;
  - the held N moves to AVLN when the layer thaws (ts ≥ 0 or fthaw > 0), as in the winter_nmin mode-2 design (§83).
- The held pool is in the restart (optional variable, 0 when absent, with a warning as for the BNF restart).

## Conservation checks
- **Unit:**
  - (i) E ≥ 0; E = legacy when the mode is 0 or w_al = 1.
  - (ii) ORGN loss = hold gain each step; release on thaw = hold to AVLN; sum ORGN + hold + AVLN constant without other fluxes (to 1e-12).
- **Run:** gate85 closure (S = ORGN + AVLN + VEGNTOT + hold), |mean residual| ≤ 1e-4.
- **Pre-registered [CE]:** gate 1 (or gate 3) + option (i) mode 1 gives ΔC = ΔN ≈ 0 in never-thawed layers. PROPOSED threshold: |dC| < 0.01 g C/m/yr and |dN| < 1e-4 g N/m/yr per frozen layer, years 201-300.
- **Bit-identity:** both keys at 0, 10 yr vs binR94 / binR97.

## Cost (estimate)
| step | core-s |
|---|---|
| build (Soil_Bgc, ModelData, RestartData for the hold pool, Cohort, link, unit) | ≈ 25 |
| identity 2 × 10 yr + cmp | ≈ 6 |
| gate 1 + (i) mode 1, 300 yr | 68 |
| gate 1 + (i) + (ii), 300 yr | 68 |
| analysis | ≈ 6 |

- **Total:** ≈ 173 core-s ≈ **0.048 core-h** (cap request 0.05).
- Option (i) mode 2 needs a sourced k before a run (+68 core-s).
