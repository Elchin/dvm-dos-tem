#!/usr/bin/env python3
"""NLOSS tr-75 runs (C from copies of the sp200 restart-sp): tcscore.cstats (1946-75), tcscore.jt -> J_T_est = J_T - J_T(TC_ctl_Cp) + 1.229
(tcgates formula), closure_cell_v2 (tr) water / N residual, tcgates.c_resid_doc, safety events. usage: an_nlc.py NAME .. > json"""
import json, sys
from pathlib import Path
T2 = Path.home() / 'tem-dev/hg_t2'; sys.path.insert(0, str(T2 / 'src/toolik_c'))
import tcscore as TS, tcgates as TG
jc = TS.jt(str(T2 / 'sites2/TC_ctl_Cp/output'))['J_T']
out = {'J_T_ctl': jc}
for n in sys.argv[1:]:
    d = T2 / 'sites2' / n; o = str(d / 'output'); c = TS.cstats(o); th = TS.jt(o); cl = TG.closure(d)
    cr, cr2, cm = TG.c_resid_doc(d / 'output')
    out[n] = {'C': c, 'J_T': th['J_T'], 'J_T_est': round(th['J_T'] - jc + 1.229, 4), 'safety_events': TG.safety(d),
              'closure': {k: cl.get(k) for k in ('W_resid_pctP', 'N_resid_mean_gm2yr', 'Enth_res_max_abs_Wm2', 'closure_fail', 'error')},
              'C_resid_max_docfix': cr2, 'NPP_in_band': 109 <= c.get('NPP', 0) <= 181}
print(json.dumps(out, default=float))
