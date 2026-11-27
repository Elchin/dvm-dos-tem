#!/usr/bin/env python3
"""NEXTRACT2 analysis (read-only on outputs): n_uptake_shared_cap v2 (V2, actual-uptake post-hoc scaling) and V2 + G2 vs base and vs v1 (SC).
prod (29f26b5d + patch, binP29SC): base = regress/out/e0_neutral_base_prod/A (bin_base; bit-identical to NE_OFF),
  arms out/NE_SC, out/NE_SCG2; Toolik-prod sp200: base sites2/NX_T_D (bin_base, diag 1, negpool 1), NE_T_SC, NE_T_SCG2.
Uses the section-34 stage statistics (an_nx.py defs) + regression closure (closure.py n budget) + the shared-cap summary line.
Writes dataN2/an_ne2.json."""
import json, re, sys
from pathlib import Path
import numpy as np
H = Path.home() / "tem-dev"; T = H / "hg_t2"
src = (T / "src/nextract/an_nx.py").read_text(); exec(src[: src.index("R = {")])   # defs only
sys.path.insert(0, str(T / "wt/tests/regression")); import closure as CL
NF = ["HPC_Warming_nfeed", "HPC_NoWarming_nfeed", "TVC_Warming_nfeed", "TVC_NoWarming_nfeed"]
SCL = re.compile(r"NEXTRACT shared-cap summary: (?:mode=\d+ )?stage=(\S+) months=(\d+) bound_months=(\d+) demand_gm2=(\S+) allocated_gm2=(\S+)")
def scsum(log):
    m = SCL.findall(Path(log).read_text(errors="ignore"))
    return [dict(stage=a, months=int(b), bound=int(c), demand=float(d), alloc=float(e)) for a, b, c, d, e in m]
def nclos(o, kind):
    """yearly N residual d(VEGNTOT+ORGN+AVLN+DEADN+DWDN) - (NINPUT + BNF_VEG - NLOST)"""
    xs = [stock_yearly(o, v) for v in ("VEGNTOT", "ORGN", "AVLN")]
    st = None if any(x is None for x in xs) else sum(xs)
    for v in ("DEADN", "DWDN"):
        x = stock_yearly(o, v)
        if x is not None and st is not None: st = st + x
    nin, nl = yearly(o, "NINPUT"), yearly(o, "NLOST"); bv = yearly(o, "BNF_VEG")
    if nin is None or nl is None or st is None: return dict(N_resid_mean=float("nan"), N_resid_max_abs=float("nan"))
    if bv is not None: nin = nin + bv
    res = np.diff(st) - (nin - nl)[1:]
    return dict(N_resid_mean=float(res.mean()), N_resid_max_abs=float(np.abs(res).max()))
R = {"prod": {}, "tlk": {}}
for c in NF:
    for arm, d in (("base", H / "regress/out/e0_neutral_base_prod/A" / c), ("SC", T / "out/NE_SC" / c), ("V2", T / "out/N2_V2" / c), ("V2G2", T / "out/N2_V2G2" / c)):
        if not (d / "meta.json").exists(): continue
        x = run_dir(d, f"{arm}/{c}")
        for st in ("spin", "main"):
            sd = d / ("spin000" if st == "spin" else "main"); x[st]["closure"] = nclos(sd / "output", "sc"); x[st]["scsum"] = scsum(sd / "run.log")
        try: x["closure_py"] = {k: v for k, v in CL.closure(d).items() if k.startswith(("N_", "C_resid", "W_resid"))}
        except Exception as e: x["closure_py"] = {"error": str(e)}
        R["prod"].setdefault(c, {})[arm] = x
for arm, d in (("base", T / "sites2/NX_T_D"), ("SC", T / "sites2/NE_T_SC"), ("V2", T / "sites2/N2_T_V2"), ("V2G2", T / "sites2/N2_T_V2G2")):
    if (d / "run.log").exists():
        x = run_dir(d, "tlk/" + arm, "tlk"); x["sp"]["closure"] = nclos(d / "output", "sp"); x["sp"]["scsum"] = scsum(d / "run.log"); R["tlk"][arm] = x
(T / "dataN2").mkdir(exist_ok=True); (T / "dataN2/an_ne2.json").write_text(json.dumps(R, indent=1, default=float))
K = ["events_per_yr", "skipped_month_frac_per_yr", "debit_per_yr", "uptake_per_yr", "safetynet_share_of_uptake", "NPP", "NPP_last10", "GPP", "GPP_last10",
     "NETNMIN", "NETNMIN_last10", "AVLN", "AVLN_end", "VEGNTOT", "VEGNTOT_end", "ORGN_end", "SOC", "SOC_end", "retries", "retry_failures"]
def f(v): return "-" if v is None else (f"{v:.4g}" if isinstance(v, float) else str(v))
for c, A in R["prod"].items():
    for st in ("spin", "main"):
        for arm, x in A.items():
            s = x[st]; print("prod", c, st, arm, *(f"{k}={f(s.get(k))}" for k in K), "Nres=%.2e/%.2e" % (s["closure"]["N_resid_mean"], s["closure"]["N_resid_max_abs"]), "sc=" + json.dumps(s["scsum"]))
    for arm, x in A.items(): print("closure_py", c, arm, json.dumps(x["closure_py"]))
for arm, x in R["tlk"].items():
    s = x["sp"]; print("tlk", arm, x["status"], *(f"{k}={f(s.get(k))}" for k in K), "Nres=%.2e/%.2e" % (s["closure"]["N_resid_mean"], s["closure"]["N_resid_max_abs"]), "sc=" + json.dumps(s["scsum"]))
