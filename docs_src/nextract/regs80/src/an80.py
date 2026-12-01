#!/usr/bin/env python3
"""§80 BAGEQ scoring (read-only on the run dirs; efficient: one pandas read per CSV, NETNMIN read once). usage: an80.py OUT.json
Aug-Aug windows: wy = stage year of the August (0-based) = 20..38 (sp y21-40 as in ALDGAP). L1-5 = layer indices 0-4 (as the standard NETNMIN scorer).
Types: 0 moss, 1 fibric, 2 humic, 3 mineral (CohortData m_soil.type)."""
import sys, json, numpy as np, pandas as pd, netCDF4
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path.home() / "tem-dev/hg_t2/src/init"))
import an78b as m
S2 = m.S2; W0, W1 = 20, 38
Q = ["gross_plain", "immob_plain", "gross_eff", "immob_eff", "net_raw", "net_post", "rh"]
ARMS = {"F1": ("FA", "FB"), "INITA": ("IA", "IB"), "B6": ("BA", "BB")}
def site(n): return f"N2_T_R80_{n}"
def load(n):
    d = pd.read_csv(S2 / site(n) / "output/bageq_layer.csv"); d["wy"] = np.where(d.m >= 7, d.yr, d.yr - 1); return d[(d.wy >= W0) & (d.wy <= W1)]
def agg(d):
    out = {}
    def win(sel):  # mean over windows of the window sum
        s = d[sel].groupby("wy")[Q].sum(); return {q: [float(s[q].mean()), float(s[q].std(ddof=1))] for q in Q}
    out["L1_5"] = win(d.il < 5)
    for t, nm in ((0, "moss"), (1, "fibric"), (2, "humic")): out[f"L1_5_{nm}"] = win((d.il < 5) & (d.type == t))
    for t, nm in ((1, "fibric"), (2, "humic"), (3, "mineral")): out[f"all_{nm}"] = win(d.type == t)
    out["all_layers"] = win(d.il >= 0)
    g = d[d.il < 5].groupby(["wy", "m", "type"]).size().unstack(fill_value=0).mean(); out["L1_5_mean_layer_types_per_month"] = {int(k): float(v) for k, v in g.items()}
    s = d[d.il < 5].groupby("wy")[["net_raw", "net_post"]].sum(); out["L1_5_rescale_post_minus_raw"] = float((s.net_post - s.net_raw).mean()); out["L1_5_raw_abs"] = float(d[d.il < 5].assign(a=lambda x: x.net_raw.abs()).groupby("wy").a.sum().mean())
    s = d.groupby("wy")[["net_raw", "net_post"]].sum(); out["all_rescale_post_minus_raw"] = float((s.net_post - s.net_raw).mean())
    out["blackhole_month_rows_pct"] = float(100 * d.groupby(["yr", "m"]).blackhole.max().mean())
    return out
def std_netnmin(n, nl=5):  # the standard NETNMIN output, same windows as the §79 scorer (organic L1-5, Aug-Aug)
    a = np.nan_to_num(m.rd(site(n), "NETNMIN", "monthly", "sp")[:, :nl]); ys = range(W0, W1 + 1)
    win = np.array([a[y * 12 + 7: y * 12 + 19].sum(0) for y in ys]); return dict(mean=float(win.sum(1).mean()), sd=float(win.sum(1).std(ddof=1)), by_layer=[float(x) for x in win.mean(0)])
def ident(a, b):
    skip = {"bageq_layer.csv", "diag_layer_nstate.csv", "config_record.js", "run.log"}; A, B = S2 / site(a) / "output", S2 / site(b) / "output"; diffs, n = [], 0
    for f in sorted(set(p.name for p in A.iterdir()) | set(p.name for p in B.iterdir())):
        if f in skip: continue
        fa, fb = A / f, B / f; n += 1
        if not (fa.exists() and fb.exists()): diffs.append(f + ": missing"); continue
        if f.endswith(".nc"):
            with netCDF4.Dataset(fa) as x, netCDF4.Dataset(fb) as y:
                bad = [v for v in x.variables if v != "total_runtime" and (v not in y.variables or np.ma.getdata(x.variables[v][:]).tobytes() != np.ma.getdata(y.variables[v][:]).tobytes())]
                if bad: diffs.append(f"{f}: {bad[:3]}")
        elif fa.read_bytes() != fb.read_bytes(): diffs.append(f + ": bytes differ")
    return dict(files=n, differing=diffs, identical=not diffs)
def csv_validate(n):
    d = pd.read_csv(S2 / site(n) / "output/diag_layer_nstate.csv"); d = d[(d.yr >= W0) & (d.yr <= W1 + 1)].copy(); b = pd.read_csv(S2 / site(n) / "output/bageq_layer.csv")
    d = d.merge(b[["yr", "m", "il", "gross_plain", "immob_plain", "net_post", "rh"]], on=["yr", "m", "il"], how="inner"); d["wy"] = np.where(d.m >= 7, d.yr, d.yr - 1); d = d[(d.wy >= W0) & (d.wy <= W1)]
    c = d.rawc + d.soma + d.sompr + d.somcr; rh = d.rh_raw + d.rh_soma + d.rh_sompr + d.rh_somcr
    d["g_est"] = np.where(c > 0, d.orgn / c, 0) * rh * d.thawshare; d["i_est"] = d.micbnup * d.decay * d.nimmob * rh * d.thawshare; d["rh_est"] = rh * d.thawshare
    L = d[d.il < 5]; res = {"rows_matched": int(len(d)), "net_csv_vs_net_post_max_abs": float((d.netnmin - d.net_post).abs().max()), "net_csv_vs_net_post_max_rel_to_rowsum": float((d.netnmin - d.net_post).abs().max() / d.net_post.abs().max())}
    for ex, es in (("gross_plain", "g_est"), ("immob_plain", "i_est"), ("rh", "rh_est")):
        s = L.groupby("wy")[[ex, es]].sum(); res[ex] = dict(exact=float(s[ex].mean()), csv_estimate=float(s[es].mean()), ratio_est_over_exact=float(s[es].mean() / s[ex].mean()))
        r = (L[es] - L[ex]).abs().sum() / L[ex].abs().sum(); res[ex]["rowwise_abs_dev_pct"] = float(100 * r)
    s = L.groupby("wy")[["net_post", "netnmin"]].sum(); res["net_L1_5"] = dict(bageq_net_post=float(s.net_post.mean()), csv_netnmin=float(s.netnmin.mean())); return res
R = {"window_aug_to_jul_wy": [W0, W1]}
for k, (a, b) in ARMS.items():
    R[k] = {}
    for tag, n in (("A_off", a), ("B_on", b)):
        d = load(n + "M"); R[k][tag] = dict(bageq=agg(d), std_netnmin_L1_5=std_netnmin(n + "M"), std_netnmin_control_L1_5=std_netnmin(n + "C"))
    R[k]["identity_M_vs_C"] = {"A": ident(a + "M", a + "C"), "B": ident(b + "M", b + "C")}
for n in ("FA0b", "BA0b"):
    R.setdefault("identity_off_key_absent", {})[n] = ident(n, n[:2] + "C")
R["identity_pass1_N_vs_C"] = {a: ident(a + "N", a + "C") for a in ("FA", "FB", "IA", "IB", "BA", "BB")}
R["csv_validation_B6"] = {"A_off": csv_validate("BAM"), "B_on": csv_validate("BBM")}
json.dump(R, open(sys.argv[1], "w"), indent=1)
print(json.dumps({k: R[k] for k in R if k.startswith("identity")}, indent=1)[:3000])
