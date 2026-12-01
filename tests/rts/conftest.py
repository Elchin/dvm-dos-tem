"""Branch-specific expectations for the RTS pytest suite on wetland/rts-merge.

The tests below compare against stored rts-light references (reference/baseline,
rts, rts_ice, legacy_m2d, v02, v03) or exercise rts-deepc features that this branch
does not have. wetland/rts-merge runs the RTS port on a different base model
(wetland, enthalpy, deep-C, fire, v5 N fixes), so those references are not
reproduced; the branch's own references are in reference/wetland_rts_merge
(test_rts_branch_identity.py).

They are marked xfail(strict=True): they still run, a pass is reported as a
failure (XPASS strict), and no tolerance is changed. Delete an entry here once its
reference is regenerated on this branch or the feature is ported (both need
Elchin's sign-off).
"""
import pytest

_REF = ('stored rts-light reference; base model differs on wetland/rts-merge '
        '(branch refs: reference/wetland_rts_merge)')
_M2D = ('mean-preserving monthly->daily is not wired into the model on this branch '
        '(merge 95590b49: m2d not ported); only the static helpers are, for the unit tests')

BRANCH_XFAIL = {
    'test_rts_regression.py::test_baseline_matches_reference': _REF,
    'test_rts_regression.py::test_rts_matches_reference': _REF,
    'test_rts_regression.py::test_rts_ice_matches_reference': _REF,
    'test_rts_regression.py::test_floor_off_bit_identical_to_v01[rts]': _REF,
    'test_rts_regression.py::test_floor_off_bit_identical_to_v01[rts_ice]': _REF,
    'test_rts_regression.py::test_regrow_off_bit_identical_to_v02[rts-rts_rgoff]': _REF,
    'test_rts_regression.py::test_regrow_off_bit_identical_to_v02[rts_ice-rts_ice_rgoff]': _REF,
    'test_rts_ch4.py::test_ch4_switch_off_identical_to_v01': _REF,
    'test_rts_ch4.py::test_floor_switches_off_identical_to_v01': _REF,
    'test_rts_regression.py::test_m2d_flag_off_bit_identical_to_legacy[baseline-leg_base]': _M2D,
    'test_rts_regression.py::test_m2d_flag_off_bit_identical_to_legacy[rts-leg_rts]': _M2D,
    'test_rts_regression.py::test_m2d_flag_off_bit_identical_to_legacy[rts_ice-leg_rts_ice]': _M2D,
    'test_rts_regression.py::test_m2d_new_path_changes_and_deepens_ald': _M2D,
    'test_rts_regression.py::test_soil_giveup_diag_synthetic':
        "this branch's soil_giveup_diag (v5n) does not write rts-deepc's "
        'soil_giveup_diag_yearly.csv / SOIL_GIVEUP_* lines',
}

def pytest_collection_modifyitems(config, items):
    for item in items:
        key = item.nodeid.split('tests/rts/')[-1]
        if key in BRANCH_XFAIL:
            item.add_marker(pytest.mark.xfail(reason=BRANCH_XFAIL[key], strict=True))
