#!/usr/bin/env python3
"""§101 item 2 (box): write patchD101.py = debug-only state dump for the restart hand-over diagnosis (tree b101d; never a production binary)."""
from gen101 import members
H = lambda f: open("hdr/%s.txt" % f).read()
C, E, B, D, L = (members(H(f + ".h"), c) for f, c in (("Cohort", "Cohort"), ("EnvData", "EnvData"), ("BgcData", "BgcData"), ("CohortData", "CohortData"), ("Layer", "Layer")))
lines = []
for n in C: lines.append('      M101("COHORT", "", this, (*this), %s);' % n)
for n in D: lines.append('      M101("COHORT", "cd.", this, cd, %s);' % n)
lines.append("      for (int ip = 0; ip < NUM_PFT; ip++) { char pe[16], pb[16]; snprintf(pe, 16, \"ed[%d].\", ip); snprintf(pb, 16, \"bd[%d].\", ip);")
for n in E: lines.append('        M101("COHORT", pe, this, ed[ip], %s);' % n)
for n in B: lines.append('        M101("COHORT", pb, this, bd[ip], %s);' % n)
lines.append("      }")
for n in E: lines.append('      M101("EDALL", "", edall, (*edall), %s);' % n)
for n in B: lines.append('      M101("BDALL", "", bdall, (*bdall), %s);' % n)
lines.append("      { int k = 0; for (Layer* l = ground.toplayer; l != NULL; l = l->nextl, k++) { char nm[16]; snprintf(nm, 16, \"LAYER%02d\", k); blk(nm, l, sizeof(Layer));")
lines.append('          if (k == 0) {')
for n in L: lines.append('            M101("LAYER", "", l, (*l), %s);' % n)
lines.append("          } } fprintf(ix, \"NLAYER %d\\n\", k); }")
code = "\n".join(lines)
P = r'''#!/usr/bin/env python3
"""Section 101 (S101) item 2: DEBUG-ONLY patch of Cohort.cpp (tree b101d, binary binR101d; never production): env HAND101=<prefix> HAND101_YEAR=<K>
dumps, once, at the start of Cohort::updateMonthly for year K month 0, the bytes of the Cohort object, *edall, *bdall and every ground layer (<prefix>.bin)
with a member offset index (<prefix>.idx) generated from the class headers (gen101.py). Default (env unset): no effect."""
import sys, os
d = sys.argv[1]; f = os.path.join(d, "Cohort.cpp"); t = open(f).read()
a = 'void Cohort::updateMonthly(const int & yrcnt, const int & currmind,\n                           const int & dinmcurr, std::string stage) {\n'
assert t.count(a) == 1, "anchor"
CODE = r"""  { // S101 HAND101 debug dump (debug tree b101d only)
    static bool hand101_done = false; const char* h101 = getenv("HAND101"); const char* h101y = getenv("HAND101_YEAR");
    if (!hand101_done && h101 && h101y && currmind == 0 && yrcnt == atoi(h101y)) { hand101_done = true;
      FILE* ix = fopen((std::string(h101) + ".idx").c_str(), "w"); FILE* bf = fopen((std::string(h101) + ".bin").c_str(), "wb"); long pos = 0;
      auto blk = [&](const char* nm, const void* p, size_t n) { fprintf(ix, "B %s %ld %zu\n", nm, pos, n); fwrite(p, 1, n, bf); pos += (long)n; };
      blk("COHORT", this, sizeof(Cohort)); blk("EDALL", edall, sizeof(EnvData)); blk("BDALL", bdall, sizeof(BgcData));
#define M101(BK, PFX, BASE, OBJ, NM) fprintf(ix, "M %s %s%s %ld %zu\n", BK, PFX, #NM, (long)((const char*)&((OBJ).NM) - (const char*)(BASE)), sizeof((OBJ).NM))
@@CODE@@
#undef M101
      fprintf(ix, "YEAR %d\n", yrcnt); fclose(ix); fclose(bf);
    }
  }
"""
t = t.replace(a, a + CODE)
open(f + ".new", "w").write(t); print("patched D101")
'''.replace("@@CODE@@", code)
open("patchD101.py", "w").write(P); print(len(lines))
