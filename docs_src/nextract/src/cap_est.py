#!/usr/bin/env python3
"""NEXTRACT option (c) estimate (0 core-h): in the give-up months of the diag runs, the extraction above a shared
total cap 0.95 x month-start column AVLN (lower bound of what a shared vascular+moss cap would remove; event months only)."""
import csv, json
from pathlib import Path
T = Path.home() / "tem-dev/hg_t2"; R = json.loads((T / "dataNX/an_nx.json").read_text()); out = {}
runs = [(f"prod/{c}/{st}", T / f"out/NX_D/{c}/{'spin000' if st=='spin' else 'main'}/output", R["D"][c][st]) for c in R["D"] for st in ("spin", "main")]
runs.append(("tlk/D/sp", T / "sites2/NX_T_D/output", R["tlk"]["D"]["sp"]))
for k, o, s in runs:
    f = o / "integrator_giveup_diag.csv"
    if not f.exists(): continue
    rows = [r for r in csv.DictReader(open(f)) if r["giveup"] == "1"]
    cut = sum(max(0.0, float(r["sum_rtnextract"]) - 0.95 * float(r["sum_avln_monthstart"])) for r in rows) / s["nyr"]
    ex = sum(float(r["sum_rtnextract"]) for r in rows) / s["nyr"]
    out[k] = dict(n=len(rows), cut_per_yr=cut, event_extract_per_yr=ex, uptake_per_yr=s.get("uptake_per_yr"),
                  cut_share_of_uptake=cut / s["uptake_per_yr"] if s.get("uptake_per_yr") else None)
    print(k, {a: (round(b, 4) if isinstance(b, float) else b) for a, b in out[k].items()})
(T / "dataNX/cap_est.json").write_text(json.dumps(out, indent=1))
