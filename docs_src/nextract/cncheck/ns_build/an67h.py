import numpy as np, os, json
T = os.path.expanduser("~/tem-dev/hg_t2/"); Z = np.load(T + "dataN2/an67b_series.npz")
W = {"B5": (231, 266, 276, 316), "B6": (546, 581, 596, 636), "B7": (680, 713, 726, 766)}
rows = {}
for k, (a0, a1, b0, b1) in W.items():
    f = lambda v, s, e: float(np.nanmean(Z[f"{k}_{v}"][s:e]))
    u = lambda j, s, e: float(np.nanmean(Z[f"{k}_UP"][s:e, j].sum(1) if hasattr(j, "__len__") else Z[f"{k}_UP"][s:e, j]))
    o = lambda j, s, e: float(np.nanmean(Z[f"{k}_UPORG"][s:e, j].sum(1) if hasattr(j, "__len__") else Z[f"{k}_UPORG"][s:e, j]))
    r = {}
    for n, fn in [("GPP", lambda s, e: f("GPP", s, e)), ("NPP", lambda s, e: f("NPP", s, e)), ("LAI", lambda s, e: f("LAI", s, e)), ("AVLN", lambda s, e: f("AVLN", s, e)), ("NETNMIN", lambda s, e: f("NETNMIN", s, e)), ("NIMMOB", lambda s, e: f("NIMMOB", s, e)), ("RHSOM", lambda s, e: f("RHSOM", s, e)), ("SHLWC", lambda s, e: f("SHLWC", s, e)),
                  ("upSedge", lambda s, e: u(1, s, e)), ("upGrass", lambda s, e: u(2, s, e)), ("upForb", lambda s, e: u(3, s, e)), ("upDecid", lambda s, e: u(0, s, e)), ("upMoss", lambda s, e: u([4, 5, 6], s, e)), ("upVasc", lambda s, e: u([0, 1, 2, 3], s, e)), ("orgVasc", lambda s, e: o([0, 1, 2, 3], s, e))]:
        r[n] = (fn(a0, a1), fn(b0, b1))
    rows[k] = r
    print(k, "windows", W[k])
    for n, (b, a) in r.items(): print(f"   {n:8s} {b:9.3f} -> {a:9.3f}  ({(a/b-1)*100:+6.1f} %)")
json.dump(rows, open(T + "dataN2/an67h.json", "w"))
