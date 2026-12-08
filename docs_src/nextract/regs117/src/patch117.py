#!/usr/bin/env python3
"""S117 parse move (RI keys): d2m_transfer_cn / _alpha / _target (S108), d2m_transfer_cn_mode / _guard (S109) and org_reinit_cn / _target (S110)
are parsed by ModelData.cpp from model_settings (keys, defaults, validation unchanged); the lazy ./config.js reads in Restart108/109/110.h are removed.
Paths: restart_from and output_dir come from the run's IO block (ModelData). The S109 refs sidecar and the S110 re-init sidecar are written to
<output_dir>/restart-eq.nc.{d2mcn,orgreinit}.txt (was cwd-relative "output/..."). usage: patch117.py WT"""
import sys, re
from pathlib import Path
W = Path(sys.argv[1])
def sub1(p, old, new):
    t = p.read_text(); n = t.count(old); assert n == 1, f"{p.name}: {n} hits for {old[:70]!r}"; p.write_text(t.replace(old, new))
h8 = W / "include/Restart108.h"
sub1(h8, " * Read lazily from ./config.js (the run's cwd) at the first transfer; no config.js -> off. ModelData.cpp untouched. */",
         " * Section 117: parsed by ModelData.cpp from model_settings (keys, defaults and validation unchanged); the former lazy read of\n * ./config.js at the first transfer (no config.js in the cwd -> silently off) is removed. Paths come from the IO block (setPaths). */")
sub1(h8, "inline int on = 0; inline double alpha = 0.0, cn_tgt = 25.0; inline bool parsed = false;\n",
         "inline int on = 0; inline double alpha = 0.0, cn_tgt = 25.0; inline bool parsed = false;\n"
         "inline std::string out_dir = \"output/\", restart_from = \"\";   // S117: set by ModelData from IO.output_dir / IO.restart_from\n"
         "inline void setPaths(const std::string& od, const std::string& rf) { out_dir = od; if (!out_dir.empty() && out_dir.back() != '/') out_dir += \"/\"; restart_from = rf; }\n"
         "inline std::string sidecar() { return out_dir + \"restart-eq.nc.d2mcn.txt\"; }   // S109 refs sidecar (was cwd-relative output/...)\n")
sub1(h8, "  parsed = true;\n  std::ifstream in(\"config.js\"); if (!in) return;\n  Json::Value root; if (!(in >> root)) return;\n  const std::string e = parse(root[\"model_settings\"]); if (!e.empty()) { std::cerr << e << std::endl; std::exit(EXIT_FAILURE); }\n}\n",
         "  parsed = true;   // S117: values already parsed by ModelData (no config.js read)\n}\n")
h9 = W / "include/Restart109.h"
sub1(h9, "  done = true; refInit();\n  std::ifstream in(\"config.js\"); if (!in) { return; }\n  Json::Value root; if (!(in >> root)) { return; }\n  const std::string e = parse109(root[\"model_settings\"]); if (!e.empty()) { std::cerr << e << std::endl; std::exit(EXIT_FAILURE); }\n  const std::string rf = root[\"IO\"].get(\"restart_from\", \"\").asString(); if (on == 1 && mode == 1 && !rf.empty()) loadRefs(rf + \".d2mcn.txt\");\n}\n",
         "  done = true; refInit();   // S117: mode/guard parsed by ModelData; restart_from from IO (setPaths)\n  if (on == 1 && mode == 1 && !restart_from.empty()) loadRefs(restart_from + \".d2mcn.txt\");\n}\n")
h10 = W / "include/Restart110.h"
sub1(h10, "inline int on = 0; inline double cn_tgt = 55.0; inline bool done = false; inline double added = 0.0;\n",
          "inline int on = 0; inline double cn_tgt = 55.0; inline bool done = false; inline double added = 0.0;\n"
          "inline std::string out_dir = \"output/\", restart_from = \"\";   // S117: set by ModelData from IO.output_dir / IO.restart_from\n"
          "inline void setPaths(const std::string& od, const std::string& rf) { out_dir = od; if (!out_dir.empty() && out_dir.back() != '/') out_dir += \"/\"; restart_from = rf; }\n"
          "inline std::string sidecar() { return out_dir + \"restart-eq.nc.orgreinit.txt\"; }   // S110 re-init record (was cwd-relative output/...)\n")
sub1(h10, "  done = true;\n  std::ifstream in(\"config.js\"); if (!in) { return; }\n  Json::Value root; if (!(in >> root)) { return; }\n  const std::string e = parse(root[\"model_settings\"]); if (!e.empty()) { std::cerr << e << std::endl; std::exit(EXIT_FAILURE); }\n  if (on != 1) { return; }\n  const std::string rf = root[\"IO\"].get(\"restart_from\", \"\").asString(), mk = \"output/restart-eq.nc.orgreinit.txt\";\n",
          "  done = true;   // S117: on / cn_tgt parsed by ModelData; paths from IO (setPaths)\n  if (on != 1) { return; }\n  const std::string rf = restart_from, mk = sidecar();\n")
for h in (h8, h9, h10): assert "config.js\")" not in h.read_text(), h
sb = W / "src/Soil_Bgc.cpp"
sub1(sb, 'd2mcn::saveRefs("output/restart-eq.nc.d2mcn.txt")', "d2mcn::saveRefs(d2mcn::sidecar())")
m = W / "src/ModelData.cpp"
sub1(m, '#include "../include/Restart107.h"   // S107 restart_debug_log (parsed here since section 116)\n',
        '#include "../include/Restart107.h"   // S107 restart_debug_log (parsed here since section 116)\n#include "../include/Restart109.h"   // S108/S109 d2m_transfer_cn* (includes Restart108.h; parsed here since section 117)\n#include "../include/Restart110.h"   // S110 org_reinit_cn* (parsed here since section 117)\n')
t = m.read_text(); L = t.split("\n"); hit = [i for i, l in enumerate(L) if "rst7::parse(controldata" in l]; assert len(hit) == 1
ind = " " * (len(L[hit[0]]) - len(L[hit[0]].lstrip()))
L[hit[0] + 1:hit[0] + 1] = [ind + s for s in (
  '{ const std::string e108 = d2mcn::parse(controldata["model_settings"]); if (!e108.empty()) { std::cerr << e108 << std::endl; exit(EXIT_FAILURE); } }   // S108 (section 117: moved from the lazy ./config.js read)',
  '{ const std::string e109 = d2mcn::parse109(controldata["model_settings"]); if (!e109.empty()) { std::cerr << e109 << std::endl; exit(EXIT_FAILURE); } }   // S109 (section 117)',
  '{ const std::string e110 = orgri::parse(controldata["model_settings"]); if (!e110.empty()) { std::cerr << e110 << std::endl; exit(EXIT_FAILURE); } }   // S110 (section 117)',
  '{ const std::string od117 = controldata["IO"]["output_dir"].asString(), rf117 = controldata["IO"]["restart_from"].asString(); d2mcn::setPaths(od117, rf117); orgri::setPaths(od117, rf117); }   // S117: sidecars follow IO.output_dir')]
m.write_text("\n".join(L))
print("PATCH117 OK")
