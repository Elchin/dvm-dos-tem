from pathlib import Path
f = Path.home()/"tem-dev/panarctic_ready/wt/tests/unit/test_hg_tracer.cpp"; t = f.read_text()
for a, b in (('m["hg_tracer"] = 1; m["hg_dep_file"] = fn; m["hg_dep_soil"] = 9.0;', 'm["hg_tracer"] = 1; m["hg_t2"] = 0; m["hg_dep_file"] = fn; m["hg_dep_soil"] = 9.0;'),
             ('a["hg_tracer"] = 1; a["hg_t2_diss"] = 1; CHECK(hgtr::parse(a, p) != "");', 'a["hg_tracer"] = 1; a["hg_t2"] = 0; a["hg_t2_diss"] = 1; CHECK(hgtr::parse(a, p) != "");'),
             ('b["hg_tracer"] = 1; b["hg_t2_rts"] = 1; CHECK(hgtr::parse(b, p) != "");', 'b["hg_tracer"] = 1; b["hg_t2"] = 0; b["hg_t2_rts"] = 1; CHECK(hgtr::parse(b, p) != "");')):
    assert t.count(a) == 1, a; t = t.replace(a, b)
f.write_text(t); print("ok")
