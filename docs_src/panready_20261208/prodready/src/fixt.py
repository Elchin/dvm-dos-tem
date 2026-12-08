import re
from pathlib import Path
f = Path.home()/"tem-dev/panarctic_ready/wt/tests/unit/test_hg_tracer.cpp"; t = f.read_text()
a = 'Json::Value m = ms0(); m["hg_tracer"] = 1; m["hg_r_min"] = 1.6;'; assert t.count(a) == 1
t = t.replace(a, 'Json::Value m = ms0(); m["hg_tracer"] = 1; m["hg_t2"] = 0; m["hg_r_min"] = 1.6;   // T1 (hg_t2 defaults to 1 with the tracer since 2026-12-08)\n ')
b = 'Json::Value t1 = ms0(); t1["hg_tracer"] = 1; t1["hg_mehg"] = 1;'; assert t.count(b) == 3, t.count(b)
t = t.replace(b, 'Json::Value t1 = ms0(); t1["hg_tracer"] = 1; t1["hg_t2"] = 0; t1["hg_mehg"] = 1;')
L = t.splitlines(); n = 0
for i, l in enumerate(L):
    if '["hg_tracer"] = 1;' in l and '"hg_t2"]' not in l and "needs hg_t2" in l:
        L[i] = re.sub(r'(\w+)\["hg_tracer"\] = 1;', r'\1["hg_tracer"] = 1; \1["hg_t2"] = 0;', l, count=1); n += 1; print("needs-hg_t2 line", i + 1, L[i].strip()[:110])
t = "\n".join(L) + "\n"
c = 'CHECK(hgtr::T2_DEFAULT == 1);\n  hgtr::Params p, q, d;'; assert t.count(c) == 1
t = t.replace(c, 'CHECK(hgtr::T2_DEFAULT == 1);\n  (void)t2params();   // writes T2DEP\n  hgtr::Params p, q, d;')
e = '  Json::Value t1 = ms0(); t1["hg_tracer"] = 1; t1["hg_t2"] = 0; CHECK(hgtr::parse(t1, q) == ""); CHECK(q.t2 == 0);   // T1 as before\n}'
assert t.count(e) == 1; t = t.replace(e, e[:-1] + '  std::remove(T2DEP);\n}')
f.write_text(t); print("patched; needs-hg_t2 lines:", n)
