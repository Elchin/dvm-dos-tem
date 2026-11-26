from pathlib import Path
W = Path.home() / "tem-dev/nloss/wt/tests/unit"
src = (W / "test_leachcurn_v5q.cpp").read_text()
i = src.index("struct CurSoil {"); j = src.index("  // Section-13 geometry")
k = src.index("  void totals()"); l = src.index("  void step()")
st = (src[i:j] + src[k:l]).replace("CurSoil", "DonSoil").replace("DonSoil(int n_, int sw, bool set_switch = true)", "DonSoil(int n_)")
st = st.replace("    if (set_switch) { sb.n_leach_curn_fix = sw; }\n", "    sb.n_leach_curn_fix = 1;\n")
st += "  void step() { sb.deltan(); sb.deltastate(); }\n};\n"
t = (Path.home() / "tem-dev/hg_t2/src/nloss/test_donleach_nloss.cpp").read_text()
t = t.replace("Json::Value dcfg(", st + "Json::Value dcfg(", 1)
(W / "test_donleach_nloss.cpp").write_text(t); print("ok")
