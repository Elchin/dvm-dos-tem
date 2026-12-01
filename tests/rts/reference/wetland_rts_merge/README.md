# wetland/rts-merge branch references

Written by the unmodified `wetland/rts-merge` binary (fork commit b29caa0c, g++ 14.2 /
Debian 13) on `testing-data/rts-synthetic`, with `tests/rts/rtslib.py` run settings:

- `baseline`: `thermokarst = 0`, all defaults
- `rts`: `thermokarst = 1`, v0.3 defaults, `RTS_PARAMS`
- `rts_ice`: as `rts` plus `ICE_PARAMS`

Used by `test_rts_branch_identity.py` (all three) and
`test_rts_regression.py::test_fluxes_present_and_baseline_identical` (baseline).
The rts-light references in the parent directory (`baseline`, `rts`, `rts_ice`,
`legacy_m2d`, `v02`, `v03`) come from a different base model and are not
reproduced on this branch; see `conftest.py`.
