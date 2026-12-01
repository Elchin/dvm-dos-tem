#!/usr/bin/env python3
"""Section 91 (T4 output): patch src/Integrator.cpp, src/Cohort.cpp, src/ModelData.cpp for NLSPLIT. usage: patchW91.py SRC_DIR -> <file>.new. Every anchor exactly once."""
import sys, os, re
d = sys.argv[1]
def sub(t, old, new, tag):
    n = t.count(old)
    if n != 1: sys.exit(f"anchor {tag}: {n}")
    return t.replace(old, new)
# Integrator: mirror every BAGEQ hook
p = os.path.join(d, "Integrator.cpp"); t = open(p).read()
t = sub(t, '#include "../include/BagEq.h"', '#include "../include/NLeachSplit.h"   // NLSPLIT (section 91): default-off output-only\n#include "../include/BagEq.h"', "inc")
out = []; n = 0
for l in t.split("\n"):
    out.append(l)
    if "bageq::" in l and "#include" not in l:
        ind = re.match(r"\s*", l).group(0); body = l.strip()
        body = re.sub(r"//.*$", "", body).rstrip()
        a = body.replace("bageq::", "nlsplit::")
        a = re.sub(r"nlsplit::save_stage\((\d), ssl->del_soi2soi\.netnmin, numsl\)", r"nlsplit::save_stage(\1, ssl->leach_over, ssl->leach_drain, ssl->n_leach_fix, ssl->del_soi2l.avlnlost)", a)
        if "save_stage" in a and "leach_over" not in a: sys.exit("save_stage form: " + l)
        out.append(ind + a + "   // NLSPLIT (section 91)"); n += 1
if n != 11: sys.exit(f"integrator hooks {n}")
open(p + ".new", "w").write("\n".join(out))
# Cohort: writer
p = os.path.join(d, "Cohort.cpp"); t = open(p).read()
t = sub(t, '#include "../include/BagEq.h"   // BAGEQ (section 80)\n', '#include "../include/BagEq.h"   // BAGEQ (section 80)\n#include "../include/NLeachSplit.h"   // NLSPLIT (section 91)\nvoid nlsplitWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage);   // NLSPLIT (section 91), defined below\n', "cinc")
t = sub(t, "    if (bageq::on == 1) { bageqWrite(*this, yrcnt, currmind, stage); }   // BAGEQ (section 80, output only)\n",
           "    if (bageq::on == 1) { bageqWrite(*this, yrcnt, currmind, stage); }   // BAGEQ (section 80, output only)\n    if (nlsplit::on == 1) { nlsplitWrite(*this, yrcnt, currmind, stage); }   // NLSPLIT (section 91, output only)\n", "ccall")
t = sub(t, "// DIAGP0 (section 69): per-layer N-state diagnostic",
  "// NLSPLIT (section 91): monthly overland / drainage AVLN leaching (see include/NLeachSplit.h). Output only (model_settings.nleach_split_out 1).\n"
  "void nlsplitWrite(Cohort & co, const int & yrcnt, const int & currmind, const std::string & stage) {\n"
  "  static std::ofstream fo;\n"
  "  if (!fo.is_open()) {\n"
  "    fo.open((boost::filesystem::path(co.md->output_dir) / \"nleach_split.csv\").string().c_str(), std::ios::app);\n"
  "    fo << \"stage,yr,m,over,drain,avlnlost,orgnlost,blackhole\\n\";\n"
  "  }\n"
  "  char b[300];\n"
  "  snprintf(b, sizeof(b), \"%s,%d,%d,%.9g,%.9g,%.9g,%.9g,%d\\n\", stage.substr(0, 2).c_str(), yrcnt, currmind, nlsplit::last[0], nlsplit::last[1],\n"
  "           co.bdall->m_soi2l.avlnlost, co.bdall->m_soi2l.orgnlost, nlsplit::last_blackhole);\n"
  "  fo << b; fo.flush();\n"
  "}\n\n"
  "// DIAGP0 (section 69): per-layer N-state diagnostic", "cdef")
open(p + ".new", "w").write(t)
# ModelData: parse
p = os.path.join(d, "ModelData.cpp"); t = open(p).read()
t = sub(t, '#include "../include/AvlnPool.h"\n', '#include "../include/AvlnPool.h"\n#include "../include/NLeachSplit.h"\n', "minc")
t = sub(t, "    if (fnls::over != 1.0 || fnls::drain != 1.0) { std::cerr << fnls::report(fnls::over, fnls::drain) << std::endl; }   // T4: both factors reported\n  }\n",
  "    if (fnls::over != 1.0 || fnls::drain != 1.0) { std::cerr << fnls::report(fnls::over, fnls::drain) << std::endl; }   // T4: both factors reported\n  }\n"
  "  {  // NLSPLIT (section 91): output-only monthly overland / drainage N leaching CSV, default 0 (see include/NLeachSplit.h)\n"
  "    const std::string err = nlsplit::parse(controldata[\"model_settings\"], nlsplit::on);\n"
  "    if (!err.empty()) { std::cerr << err << std::endl; exit(EXIT_FAILURE); }\n"
  "  }\n", "mparse")
open(p + ".new", "w").write(t)
print("patched OK")
