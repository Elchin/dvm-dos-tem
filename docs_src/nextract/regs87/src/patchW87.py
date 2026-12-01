#!/usr/bin/env python3
"""§87 item 2: write ~/tem-dev/nextract/b87/src/RestartData.cpp (from the worktree's, repo wt NOT modified), tests and the new header into the b87 build tree.
Changes (log only): include BnfRestartWarn.h; read_px_bnf_vars records which of the four variables are present and, if any is missing, logs one warning per file."""
import sys, shutil
from pathlib import Path
W = Path.home() / "tem-dev/nextract/wt"; B = Path.home() / "tem-dev/nextract/b87"; S = Path.home() / "tem-dev/hg_t2/src/init"
(B / "src").mkdir(parents=True, exist_ok=True); (B / "tests/unit").mkdir(parents=True, exist_ok=True)
s = (W / "src/RestartData.cpp").read_text()
def rep(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a[:60]); s = s.replace(a, b)
rep('#include "../include/RestartData.h"\n', '#include "../include/RestartData.h"\n#include "../include/BnfRestartWarn.h"   // section 87: log-only warning for a restart without the bnf_* memory\n')
rep('  bool all = true;\n  for (int k = 0; k < 4; k++) { if (nc_inq_varid(ncid, names[k], &v[k]) != NC_NOERR) { all = false; } }\n',
    '  bool all = true; bool pres[4] = {false, false, false, false};\n  for (int k = 0; k < 4; k++) { pres[k] = (nc_inq_varid(ncid, names[k], &v[k]) == NC_NOERR); if (!pres[k]) { all = false; } }\n')
rep('    has_bnf_state = true;\n  }\n  temutil::nc( nc_close(ncid) );\n}',
    '    has_bnf_state = true;\n  }\n  temutil::nc( nc_close(ncid) );\n  if (!all && bnfwarn::first_time(fname)) { BOOST_LOG_SEV(glg, warn) << bnfwarn::restart_message(fname, pres); }   // section 87: log only\n}')
(B / "src/RestartData.cpp").write_text(s)
shutil.copy2(S / "test_bnf_restart_warn.cpp", B / "tests/unit/test_bnf_restart_warn.cpp")
print("patched", B / "src/RestartData.cpp")
