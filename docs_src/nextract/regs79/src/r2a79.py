#!/usr/bin/env python3
"""§79 item 4 (0 core-h): config keys read by wt HEAD (binR78) vs the p71 tree (binP71): keys missing in p71, and defaults that differ; then which of them are absent from the TVC case config (so the default is live)."""
import re, json, sys
from pathlib import Path
H = Path.home() / "tem-dev/nextract"
def keys(tree):
    d = {}
    for f in list((H / tree / "src").glob("*.cpp")) + list((H / tree / "include").glob("*.h")):
        t = f.read_text(errors="ignore")
        for m in re.finditer(r'\.get\(\s*"(\w+)"\s*,\s*([^;]*?)\)\s*(?:\.\w+\(\))?\s*;', t): d.setdefault(m[1], set()).add(re.sub(r"\s+", " ", m[2]).strip()[:60])
        for m in re.finditer(r'\.get\(\s*"(\w+)"\s*,\s*([^;)]*(?:\([^)]*\))?[^;)]*)\)', t): d.setdefault(m[1], set()).add(re.sub(r"\s+", " ", m[2]).strip()[:60])
    return d
p, w = keys("p71"), keys("wt")
cfgf = Path(sys.argv[1]); cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", cfgf.read_text())); ms = cfg.get("model_settings", {})
out = {"new_in_wt": {}, "default_differs": {}}
for k, v in sorted(w.items()):
    if k not in p: out["new_in_wt"][k] = {"default": sorted(v), "in_case_config": ms.get(k, "<absent>")}
    elif v != p[k]: out["default_differs"][k] = {"p71": sorted(p[k]), "wt": sorted(v), "in_case_config": ms.get(k, "<absent>")}
nl = {k: v for k, v in out["new_in_wt"].items() if v["in_case_config"] == "<absent>" and any(x not in ("0", "false", "0.0", "\"\"", "{}") for x in v["default"])}
out["new_in_wt_nonlegacy_looking_default_and_absent_from_case"] = nl
json.dump(out, open(sys.argv[2], "w"), indent=1)
print("keys read: p71", len(p), "wt", len(w), "| new in wt", len(out["new_in_wt"]), "| default differs", len(out["default_differs"]))
print("-- new in wt with a default that is not 0/false and absent from the case config:"); [print("  ", k, v["default"]) for k, v in nl.items()]
print("-- default differs:"); [print("  ", k, v) for k, v in out["default_differs"].items()]
