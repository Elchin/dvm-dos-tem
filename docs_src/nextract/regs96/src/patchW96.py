#!/usr/bin/env python3
"""Section 96 (SBDIAG): patch Soil_Bgc.cpp, ModelData.cpp (b94 versions) and Integrator.cpp, Cohort.cpp (b91 = wt versions) in SRC_DIR -> <file>.new.
Every anchor is matched an exact number of times."""
import sys, os, re
d = sys.argv[1]
def sub(t, old, new, tag, n=1):
    c = t.count(old)
    if c != n: sys.exit(f"anchor {tag}: {c} (want {n})")
    return t.replace(old, new)
def rd(f): return open(os.path.join(d, f)).read()
def wr(f, t): open(os.path.join(d, f + ".new"), "w").write(t)
# Soil_Bgc
t = rd("Soil_Bgc.cpp")
t = sub(t, '#include "../include/SinkBudget.h"    // SINKBUD (section 94): shared per-layer AVLN sink budget (default off)\n',
        '#include "../include/SinkBudget.h"    // SINKBUD (section 94): shared per-layer AVLN sink budget (default off)\n'
        '#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96): output-only counter of the budget ORGN fallback (default off)\n', "inc")
t = sub(t, "    if (sinkbud::mode == 1) {\n      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n      bool inp[MAX_SOI_LAY] = {false};\n",
        "    if (sbdiag::on) { sbdiag::zero_cur(); }   // SBDIAG (section 96, output only)\n"
        "    if (sinkbud::mode == 1) {\n      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);\n      bool inp[MAX_SOI_LAY] = {false};\n", "zero")
t = sub(t, "        const double back = sinkbud::payback(sb_phi[il], sb_rx[il], sb_d2[il]);\n",
        "        const double back = sinkbud::payback(sb_phi[il], sb_rx[il], sb_d2[il]);\n"
        "        if (sbdiag::on && sb_phi[il] < 1.0) { sbdiag::cur[0][il] = (1.0 - sb_phi[il]) * sb_rx[il]; sbdiag::cur[1][il] = (1.0 - sb_phi[il]) * sb_d2[il]; }   // SBDIAG (section 96)\n", "back")
wr("Soil_Bgc.cpp", t)
# ModelData
t = rd("ModelData.cpp")
t = sub(t, '#include "../include/SinkBudget.h"\n', '#include "../include/SinkBudget.h"\n#include "../include/SinkBudgetDiag.h"\n', "minc")
t = sub(t, "    const std::string err = nlsplit::parse(controldata[\"model_settings\"], nlsplit::on);\n    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }\n  }\n",
        "    const std::string err = nlsplit::parse(controldata[\"model_settings\"], nlsplit::on);\n    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }\n  }\n"
        "  {  // SBDIAG (section 96): output-only monthly n_sink_budget ORGN-fallback CSV, default 0 (see include/SinkBudgetDiag.h)\n"
        "    const std::string err = sbdiag::parse(controldata[\"model_settings\"], sinkbud::mode, sbdiag::on);\n"
        "    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }\n  }\n", "mparse")
wr("ModelData.cpp", t)
# Integrator: one sbdiag line after every nlsplit hook line
t = rd("Integrator.cpp")
t = sub(t, '#include "../include/NLeachSplit.h"   // NLSPLIT (section 91): default-off output-only\n',
        '#include "../include/NLeachSplit.h"   // NLSPLIT (section 91): default-off output-only\n#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96): default-off output-only\n', "iinc")
out = []; n = 0
for line in t.split("\n"):
    out.append(line)
    if "nlsplit::" in line and "#include" not in line:
        ind = line[:len(line) - len(line.lstrip())]
        m = re.search(r"if \((nlsplit::on[^)]*)\) \{ nlsplit::(\w+)\((.*?)\); \}", line)
        if not m: sys.exit("unparsed nlsplit line: " + line)
        cond, fn, args = m.group(1).replace("nlsplit::on", "sbdiag::on"), m.group(2), m.group(3)
        if fn == "save_stage": args = args.split(",")[0]
        out.append(f"{ind}if ({cond}) {{ sbdiag::{fn}({args}); }}   // SBDIAG (section 96)"); n += 1
if n != 11: sys.exit(f"integrator hooks {n} (want 11)")
wr("Integrator.cpp", "\n".join(out))
# Cohort: writer + call
t = rd("Cohort.cpp")
t = sub(t, '#include "../include/NLeachSplit.h"   // NLSPLIT (section 91)\n', '#include "../include/NLeachSplit.h"   // NLSPLIT (section 91)\n#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96)\n', "cinc")
t = sub(t, "void nlsplitWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage);   // NLSPLIT (section 91), defined below\n",
        "void nlsplitWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage);   // NLSPLIT (section 91), defined below\n"
        "void sbdiagWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage);   // SBDIAG (section 96), defined below\n", "cdecl")
t = sub(t, "    if (nlsplit::on == 1) { nlsplitWrite(*this, yrcnt, currmind, stage); }   // NLSPLIT (section 91, output only)\n",
        "    if (nlsplit::on == 1) { nlsplitWrite(*this, yrcnt, currmind, stage); }   // NLSPLIT (section 91, output only)\n"
        "    if (sbdiag::on == 1) { sbdiagWrite(*this, yrcnt, currmind, stage); }   // SBDIAG (section 96, output only)\n", "ccall")
t = t.rstrip("\n") + "\n\n" + r'''// SBDIAG (section 96): monthly n_sink_budget ORGN fallback (see include/SinkBudgetDiag.h). Output only (model_settings.sink_budget_diag 1).
void sbdiagWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage) {
  static std::ofstream fo;
  if (!fo.is_open()) {
    fo.open((boost::filesystem::path(co.md->output_dir) / "sink_budget_fallback.csv").string().c_str(), std::ios::app);
    fo << "stage,yr,m,rx_col,d2_col";
    for (int l = 0; l < sbdiag::NW; l++) { fo << ",rx_L" << l; }
    for (int l = 0; l < sbdiag::NW; l++) { fo << ",d2_L" << l; }
    fo << ",blackhole\n";
  }
  char b[64];
  fo << stage.substr(0, 2) << "," << yrcnt << "," << currmind;
  snprintf(b, sizeof(b), ",%.9g,%.9g", sbdiag::col(0), sbdiag::col(1)); fo << b;
  for (int q = 0; q < 2; q++) { for (int l = 0; l < sbdiag::NW; l++) { snprintf(b, sizeof(b), ",%.9g", sbdiag::last[q][l]); fo << b; } }
  fo << "," << sbdiag::last_blackhole << "\n"; fo.flush();
}
'''
wr("Cohort.cpp", t)
print("patched OK")
