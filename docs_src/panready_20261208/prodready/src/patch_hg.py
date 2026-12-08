from pathlib import Path
f = Path.home()/"tem-dev/panarctic_ready/wt/include/HgTracer.h"; t = f.read_text(); o = t
def rep(a, b, n=1):
    global t; assert t.count(a) == n, (a, t.count(a)); t = t.replace(a, b)
rep("// T2 phase 1 (hg_t2 = 1, needs hg_tracer = 1; default 0 = T1 unchanged; docs_src/HG_T2_design.md):",
    "// T2 phase 1 (hg_t2 = 1, needs hg_tracer = 1; docs_src/HG_T2_design.md). Default (2026-12-08): an absent hg_t2 means\n"
    "// hg_t2 = T2_DEFAULT = 1 when hg_tracer = 1 (with the phase-5 preset, hg_t2_preset default 1), and is inert (0) when\n"
    "// hg_tracer = 0, so the Hg-off default is unchanged. hg_t2 = 0 gives T1. An explicit hg_t2 = 1 without the tracer is an error:")
rep("  int    t2          = 0;     // hg_t2: 0 off (default), 1 T2 phase-1 surface interface (needs hg_tracer = 1, hg_dep_file components)",
    "  int    t2          = 0;     // hg_t2 (effective): 0 T1 / inert, 1 T2 phase-1 surface interface (needs hg_tracer = 1, hg_dep_file\n"
    "                              // components). parse(): absent key -> T2_DEFAULT with hg_tracer = 1, 0 with the tracer off")
rep("inline bool num_(const Json::Value& v) {", "constexpr int T2_DEFAULT = 1;   // hg_t2 when absent and hg_tracer = 1 (2026-12-08; was 0)\n\ninline bool num_(const Json::Value& v) {")
rep('  const bool pre = num1("hg_t2") && (!ms.isMember("hg_t2_preset") || num1("hg_t2_preset"));',
    '  // hg_t2 default: an absent hg_t2 follows the tracer (T2_DEFAULT with hg_tracer = 1, inert with the tracer off)\n'
    '  const bool t2_req = ms.isMember("hg_t2") ? num1("hg_t2") : (num1("hg_tracer") && T2_DEFAULT == 1);\n'
    '  const bool pre = t2_req && (!ms.isMember("hg_t2_preset") || num1("hg_t2_preset"));')
rep('    if (!known) { return "model_settings." + key + ": unknown hg_* setting"; }\n  }\n',
    '    if (!known) { return "model_settings." + key + ": unknown hg_* setting"; }\n  }\n'
    '  if (!ms.isMember("hg_t2")) { p.t2 = (p.tracer == 1) ? T2_DEFAULT : 0; }   // hg_t2 default (see T2_DEFAULT)\n')
rep('" is a T1 setting; with hg_t2 = 1 use hg_t2_" + (k + 3); }',
    '" is a T1 setting; with hg_t2 = 1 (the default with hg_tracer = 1) use hg_t2_" + (k + 3) + ", or set hg_t2 = 0 for T1"; }')
assert t != o; f.write_text(t); print("HgTracer.h patched")
