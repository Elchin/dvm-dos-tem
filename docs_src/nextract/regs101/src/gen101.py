#!/usr/bin/env python3
"""§101 item 2 (box): parse data-member names of a class body (depth 1, no methods) from a header -> C++ lines M(OBJ, name) for the debug dump index."""
import re, sys
def members(txt, cls):
    i = re.search(r"\n(class|struct)\s+%s\b[^;{]*\{" % cls, txt).end(); d = 1; buf = ""; out = []
    j = i
    while d > 0:
        c = txt[j]
        if c == "{": d += 1
        elif c == "}": d -= 1
        if d == 1 and c not in "{}": buf += c
        elif d == 1 and c == "}": buf += ";"   # end of nested body (method or initializer list)
        j += 1
    buf = re.sub(r"//[^\n]*", "", buf); buf = re.sub(r"/\*.*?\*/", "", buf, flags=re.S)
    for st in buf.split(";"):
        s = " ".join(st.split())
        s = re.sub(r"^(public|private|protected)\s*:\s*", "", s)
        if not s or "(" in s or s.startswith(("enum", "typedef", "friend", "static", "using", "template", "class ", "struct ")) or "operator" in s: continue
        s = re.sub(r"=\s*\{[^}]*\}", "", s); s = re.sub(r"=\s*[^,]*", "", s)
        parts = [p.strip() for p in s.split(",")]
        first = parts[0].split()
        if len(first) < 2: continue
        names = [first[-1]] + parts[1:]
        for n in names:
            n = n.lstrip("*&").strip(); n = re.sub(r"\[.*", "", n)
            if re.fullmatch(r"[A-Za-z_]\w*", n): out.append(n)
    return out
if __name__ == "__main__":
    for f, cls in (("Cohort.h", "Cohort"), ("EnvData.h", "EnvData"), ("BgcData.h", "BgcData"), ("CohortData.h", "CohortData"), ("Layer.h", "Layer")):
        m = members(open("hdr/%s.txt" % f).read(), cls); print(cls, len(m), " ".join(m))
