#!/usr/bin/env python3
"""§81 SPINCONV driver switch (default off, environment variable TEM_EQ_FROM_RESTART, read in TEM.cpp only, no header change, no model code touched): allows the eq stage to CONTINUE from a restart file
(restart_from, loaded exactly as the sp stage loads it: update_from_ncfile + verify_logical_values + set_state_from_restartdata). Without the variable the three asserts are unchanged. usage: patchTEM81.py TEM.cpp"""
import sys
p = sys.argv[1]; s = open(p).read()
def rep(a, b):
    global s
    assert s.count(a) == 1, a[:60]; s = s.replace(a, b)
rep('''    assert ( (args->get_eq_yrs() == 0) && 
      "Cannot run EQ years when restarting from a previous run!");''', '''    assert ( (args->get_eq_yrs() == 0 || getenv("TEM_EQ_FROM_RESTART") != NULL) &&   // TEM_EQ_FROM_RESTART (section 81, default off)
      "Cannot run EQ years when restarting from a previous run!");''')
rep('''    assert( modeldata.restart_from.empty()  && 
      "You can't restart an eq run. Either turn off eq years, or set restart_from to an empty string!");''', '''    assert( (modeldata.restart_from.empty() || getenv("TEM_EQ_FROM_RESTART") != NULL) &&   // TEM_EQ_FROM_RESTART (section 81, default off)
      "You can't restart an eq run. Either turn off eq years, or set restart_from to an empty string!");''')
rep('''    runner.cohort.md->set_dynamic_lai_module(runner.cohort.md->eq_dyn_lai);

    // This variable ensures that OpenMP threads do not modify''', '''    runner.cohort.md->set_dynamic_lai_module(runner.cohort.md->eq_dyn_lai);

    if (!modeldata.restart_from.empty() && getenv("TEM_EQ_FROM_RESTART") != NULL) {   // SPINCONV (section 81, default off): continue the eq stage from a restart file, loaded as the sp stage does
      BOOST_LOG_SEV(glg, info) << "TEM_EQ_FROM_RESTART: continuing the eq stage from " << modeldata.restart_from;
      runner.cohort.restartdata.update_from_ncfile(modeldata.restart_from, rowidx, colidx);
      runner.cohort.restartdata.verify_logical_values();
      runner.cohort.set_state_from_restartdata();
    }

    // This variable ensures that OpenMP threads do not modify''')
open(p, "w").write(s); print("patched", p)
