#!/usr/bin/env python3
"""§86 item 1 (decisive hand-over experiment, debug only, NOT a fix, not applied to the repo wt): reads the wt's src/Snow_Env.cpp and writes ~/tem-dev/nextract/b86/src/Snow_Env.cpp with a default-off dump (env SNOWDUMP=<file>, appended; absent = no output, no behaviour change).
Line S (start of Snow_Env::updateDailyM, every day): cnt, snow flag, top-layer tem/dz/rho/age/ice/liq, snow extramass, dsmass, swthfl, nirr, fpcsum, and per PFT lai, fpc, vegcov, unnormleaf, fleaf, foliagemx, eetmx, monthly tran.
Line R (updateDailySurfFlux, after sublim is computed): cnt, albvis, insw, rn, tdrv, swesum, sublim. All %.17g."""
import sys
from pathlib import Path
H = Path.home() / "tem-dev/nextract"; s = (H / "wt/src/Snow_Env.cpp").read_text()
pre = '''#include <cstdio>
#include <cstdlib>
static long dbg86_cnt = 0;
static FILE* dbg86_fp() { static FILE* f = getenv("SNOWDUMP") ? fopen(getenv("SNOWDUMP"), "a") : NULL; return f; }
'''
assert s.startswith('#include "../include/Snow_Env.h"\n'); s = s.replace('#include "../include/Snow_Env.h"\n', '#include "../include/Snow_Env.h"\n' + pre, 1)
a = "void Snow_Env::updateDailyM(const double & tdrv) {\n"
dumpS = '''  if (FILE* f86 = dbg86_fp()) {
    ++dbg86_cnt; Layer* tl = ground->toplayer;
    double dsm = ed->d_v2g.sthfl + ed->d_v2g.sdrip + (1.0 - cd->m_vegd.fpcsum) * ed->d_a2l.snfl;
    fprintf(f86, "S %ld %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g", dbg86_cnt, (int)tl->isSnow, tl->tem, tl->dz, tl->rho, tl->age, tl->ice, tl->liq, ground->snow.extramass, dsm, ed->d_v2g.swthfl, ed->d_a2l.nirr, cd->m_vegd.fpcsum);
    for (int ip = 0; ip < NUM_PFT; ip++) { if (cd->m_veg.vegcov[ip] > 0.) fprintf(f86, " |%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g", ip, cd->m_veg.lai[ip], cd->m_veg.fpc[ip], cd->m_veg.vegcov[ip], cd->m_vegd.unnormleaf[ip], cd->m_vegd.fleaf[ip], cd->m_vegd.foliagemx[ip], cd->m_vegd.eetmx[ip], ed->m_v2a.tran); }
    fprintf(f86, "\\n");
  }
'''
assert a in s; s = s.replace(a, a + dumpS, 1)
b = "    Layer * currl=toplayer;\n    double actsub = 0.;"
dumpR = '''    if (FILE* f86 = dbg86_fp()) { fprintf(f86, "R %ld %.17g %.17g %.17g %.17g %.17g %.17g\\n", dbg86_cnt, albvis, insw, rn, tdrv, ed->d_snws.swesum, sublim); }
'''
assert b in s; s = s.replace(b, dumpR + b, 1)
(H / "b86/src").mkdir(parents=True, exist_ok=True); (H / "b86/src/Snow_Env.cpp").write_text(s); print("patched", len(s))
