#!/usr/bin/env python3
"""§95 item 1 (read-only): confirm the deep frozen mineral ORGN gain mechanism from per-layer monthly output (diag_layer_nstate.csv) of a 75-yr CK-config run.
Per layer: dN and dC over 75 yr (first month start -> last month), per m, dC/dN, months with ts>0 or thawshare>0, sum netnmin, sum nextract. usage: deep95.py SITE OUT.json"""
import sys, csv, json, collections
from pathlib import Path
S = Path.home() / "tem-dev/hg_t2/sites2" / sys.argv[1] / "output/diag_layer_nstate.csv"
first, last, thaw, nm, nx, nrow = {}, {}, collections.Counter(), collections.defaultdict(float), collections.defaultdict(float), collections.Counter()
for r in csv.DictReader(open(S)):
    il = int(r["il"]); c = sum(float(r[k]) for k in ("rawc", "soma", "sompr", "somcr")); n = float(r["orgn"])
    rec = dict(yr=int(r["yr"]), m=int(r["m"]), type=int(r["type"]), z=float(r["z"]), dz=float(r["dz"]), C=c, N=n)
    if il not in first: first[il] = rec
    last[il] = rec; nrow[il] += 1
    thaw[il] += (float(r["ts"]) > 0 or float(r["thawshare"]) > 0); nm[il] += float(r["netnmin"]); nx[il] += float(r["nextract"]) + float(r["nextract_org"])
L = []
ny = (last[0]["yr"] - first[0]["yr"] + 1)
for il in sorted(first):
    a, b = first[il], last[il]; dN, dC = b["N"] - a["N"], b["C"] - a["C"]
    L.append(dict(il=il, type=b["type"], z=b["z"], dz=b["dz"], geom_same=(a["dz"] == b["dz"] and a["type"] == b["type"]), dN=dN, dC=dC, dN_per_m_yr=dN / b["dz"] / ny if b["dz"] > 0 else None,
                  dC_per_m_yr=dC / b["dz"] / ny if b["dz"] > 0 else None, dC_over_dN=dC / dN if dN else None, thaw_months=thaw[il], months=nrow[il], netnmin_sum=nm[il], nextract_sum=nx[il]))
for l in L: print("%2d t%d z %.3f dz %.3f geo %d dN %8.4f dC %9.3f dN/m/yr %.5f dC/m/yr %.4f dC/dN %7.1f thaw %4d/%d netnmin %.4f nx %.4f" % (l["il"], l["type"], l["z"], l["dz"], l["geom_same"], l["dN"], l["dC"], l["dN_per_m_yr"] or 0, l["dC_per_m_yr"] or 0, l["dC_over_dN"] or 0, l["thaw_months"], l["months"], l["netnmin_sum"], l["nextract_sum"]))
json.dump(dict(site=sys.argv[1], years=ny, layers=L), open(sys.argv[2], "w"), indent=1)
