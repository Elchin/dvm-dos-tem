# D5 default: T3K MeHg preset when Hg is on (2026-12-16)

Branch `feat/hg-on-prod`. Decision 2 of Elchin's 2026-12-16 items: "default hg_t2_mehg_preset = 2 when Hg is on and the key is absent;
explicit settings must still win; Hg-off must stay bit-identical".

## Change

- `include/HgTracer.h`:
  - New `constexpr int MEHG_PRESET_DEFAULT = 2`.
  - In `hgtr::parse`: when `hg_t2_mehg_preset` is absent, `hg_tracer` = 1, hg_t2 is on (explicit 1 or absent, where T2_DEFAULT applies)
    and `hg_mehg` = 1, parse continues as if `hg_t2_mehg_preset` = 2 (the T3K bundle: k_meth_ch4 6324, k_meth_proxy 99.97, t3 1, wavail
    0.5, ...).
- **No other change:**
  - Any explicit value (0, 1 or 2) and any explicit per-key override wins as before; the key-wise T3K fill is unchanged.
  - Hg off, hg_mehg 0 or absent, and hg_t2 0 all parse as before (no preset).
  - **To get the pre-2026-12-16 behaviour, give** `"hg_t2_mehg_preset": 0`.
- Production stays untouched: CMT parameters, inputs and config/ are unchanged, and the default config has Hg off.

## Tests

- `tests/unit/test_hg_tracer.cpp`:
  - The D5 case gains checks for:
    - absent key -> T3K;
    - hg_t2 absent -> T3K;
    - explicit 0 -> old values (t3 0, k_meth_proxy 71);
    - explicit 1 unchanged;
    - hg_mehg 0 / absent -> no preset;
    - hg_t2 0 -> same as explicit 0;
    - Hg-off defaults.
  - The M2-transport, M4 and M5 tests that asserted the old MeHg defaults now set preset 0 explicitly.
- Result: **593 / 593 test cases pass.** There are 8 assertion failures, all in the known xfail climate / richards / seb / stefan
  checks, the same as on production. See `hg_on_prod/data/unit_d6_summary.txt`.

## Bit-identity (binHPD6, md5 acb0052b; `src/check_d6.sh`, `src/cmpdir.py`)

| check | variables | differing |
|---|---|---|
| Hg off, proxy-A protocol: binHPD6 vs production-code binary | 350 | 0 |
| Hg off, TVC: binHPD6 vs re-spin chain segment | 277 | 0 |
| key removed vs explicit 2 (HPD), proxy sp / tr | 74 / 357 | 0 / 0 |
| key removed vs explicit 2 (HPD), ch4 sp / tr | 75 / 358 | 0 / 0 |
| explicit preset 1 + T3K keys, binHPD6 vs binHPD5 (`cmp_m5.py`, 8 groups) | all | 0 |

- "Differing" excludes `run_status.nc:total_runtime` (wall clock).
- Raw output: `hg_on_prod/data/d6_default_identity.txt` and `cmp_HPA_HPA6.txt`.

![identity](hg_on_prod/figs/hp_fig9_d5_default_identity.png)

The T3K scorecard under this default is the HPD / HPX one in `HG_ON_PROD_2026-12-16.md`, because removing the key reproduces explicit 2
bitwise:

![scorecard](hg_on_prod/figs/hp_fig1_scorecard.png)

## Also in this commit

- `docs_src/HG_T4_WETLAND_DESIGN.md`: the T4 design (doc only, decision 5).
- `hg_on_prod/src/`:
  - `d4sci_spin2.py`: re-spin continuation chain.
  - `cmpdir.py` and `check_d6.sh`: identity tools.
  - `mkcs_hpc.py` and `hpc_cand.sh`: HPC Ro candidate screening on caseset copies; no parameter files in the repo are changed.
  - `figs_d5.py`.
