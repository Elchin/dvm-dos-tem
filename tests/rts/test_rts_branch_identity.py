"""Bit-identity regression for wetland/rts-merge.

reference/wetland_rts_merge/{baseline,rts,rts_ice} were written by the *unmodified*
wetland/rts-merge binary (fork b29caa0c) on the 1-cell synthetic case:
  baseline  thermokarst = 0 (all defaults; RTS code not run)
  rts       thermokarst = 1, v0.3 defaults, r.RTS_PARAMS
  rts_ice   as rts + r.ICE_PARAMS (excess ice)
The current binary must reproduce them. This guards the CI port (static helpers
ported from rts-deepc, not called by the model) and any later default-off switch.
Tolerance from RTS_RTOL / RTS_ATOL (default 1e-9, i.e. exact on the reference
toolchain: g++ 14 / Debian 13; CI on Ubuntu sets 1e-5 for compiler/libm drift).
"""
import os
import pytest
import rtslib as r

BIN = os.environ.get('DVMDOSTEM_BIN', os.path.join(r.REPO, 'dvmdostem'))
REFB = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'reference', 'wetland_rts_merge')
RTOL = float(os.environ.get('RTS_RTOL', '1e-9'))
ATOL = float(os.environ.get('RTS_ATOL', '1e-9'))

CASES = {
    'baseline': dict(rts_on=False),
    'rts': dict(rts_on=True, outputs={**r.BASE_OUTPUTS, **r.RTS_OUTPUTS}),
    'rts_ice': dict(rts_on=True, outputs={**r.BASE_OUTPUTS, **r.RTS_OUTPUTS, **r.ICE_OUTPUTS},
                    extra=r.ICE_PARAMS),
}

@pytest.mark.parametrize('case', sorted(CASES))
def test_matches_unmodified_branch(tmp_path, case):
    kw = dict(CASES[case]); on = kw.pop('rts_on')
    out = r.run(BIN, str(tmp_path / case), on, **kw)
    assert r.compare_dirs(os.path.join(REFB, case), out, RTOL, ATOL) == []
