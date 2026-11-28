#!/usr/bin/env python3
"""Section 55 NMDIAG (read-only, 0 core-h): what controls N immobilisation vs gross mineralisation in the section 53/54
runs. OFFLINE FIRST-ORDER analysis from the code equations (Soil_Bgc::deltan / getNimmob / getNetmin, kdc scaling) and
EXISTING outputs only: an54.json (monthly column means years 150-199 of RHSOM, NETNMIN, NIMMOB, pools) and the December
year-200 layer snapshot in restart-sp.nc. NOT model runs. -> dataN2/an55.json
Layer model (per layer l, per thawed-season month m):  rh_l = E_m * pot_l ,  E_m = RHSOM_m / sum_l pot_l  (pot_l = sum_p kd_p,l C_p,l)
  net_l = rh_l * w_l * (a_l - kappa*imm_l) ,  a = orgn/C,  kappa = micbnup*decay,  w_l = a_l*nmincnsoil if (a_l-kappa*imm_l) >= 0 else 1/(a_l*nmincnsoil)
  gross term G_l = rh_l w_l a_l ,  immobilisation term I_l = rh_l w_l kappa imm_l ,  net = G - I (exact in both branches)
  imm_l = x_l/(kn2+x_l); the common level c_m of imm is calibrated per month so that sum_l net_l = measured NETNMIN_m (two layer distributions of imm).
Months May-Oct are decomposed (thawed, gate open); Nov-Apr (1.9 % of net) kept as the measured constant."""
import json, numpy as np, netCDF4 as nc
T = "/home/ejafarov/tem-dev/hg_t2/"; S2 = T + "sites2/"
P = json.load(open(T + "dataN2/an54.json")); P53 = json.load(open(T + "dataN2/an53.json"))
KDC = dict(raw=5.858717e-02, soma=1.814192e-02, sompr=0.0008735214, somcr=1.294781e-06)   # CMT06 (parameter copy of N2_T_RHF_A)
LCC, TCN, KN2, NUP, PROPFTOS = 41.3, 29.73, 0.0042, 2.9876472, 0.2
dec = lambda pf: 0.26299 + 1.14757 * pf - 0.42956 * pf ** 2
DECAY = dec(PROPFTOS); KAP = NUP * DECAY; EXP = 0.784; TARGET = 0.42; WIN = [10, 11, 0, 1, 2, 3]; THAW = [4, 5, 6, 7, 8, 9]
POOLS = ("raw", "soma", "sompr", "somcr")
def snapshot(d):
    x = nc.Dataset(S2 + d + "/output/restart-sp.nc"); g = lambda k: np.asarray(x.variables[k][:], float)[0, 0]
    n = int(g("numsl")); C = {p: g(q)[:n] for p, q in zip(POOLS, ("rawc", "soma", "sompr", "somcr"))}
    orgn = g("orgn")[:n]; q = g("prvltrfcnA")[:, :n]; totc = sum(C.values())
    ok = (totc > 0) & (orgn > 0) & (orgn / np.maximum(totc, 1e-9) < 0.2)       # bottom layer (C:N 0.8) excluded, flagged
    a = np.where(ok, orgn / np.maximum(totc, 1e-9), 0.0); ltr = q.sum(0) / q.shape[0]
    return dict(n=n, ok=ok, type=g("TYPEsoil")[:n], dz=g("DZsoil")[:n], C=C, orgn=orgn, avln=g("avln")[:n], a=a, ltr=ltr, litter=ltr > 0)
def potential(S, scale_litter=1.0, kscale=None, lcc=LCC):
    ks = dict(KDC) if kscale is None else {p: KDC[p] * kscale.get(p, 1.0) for p in KDC}
    f = np.where(S["ltr"] > 0, (np.maximum(S["ltr"], 1e-9) * scale_litter / lcc) ** -EXP, 1.0)
    return {p: ks[p] * f * S["C"][p] * S["ok"] for p in POOLS}
def layer_net(E, pot, a, imm, kap, tcn):
    rh = {p: E * pot[p] for p in POOLS}; rhT = sum(rh.values())
    br = (a - kap * imm) >= 0; w = np.where(br, a * tcn, 1.0 / np.maximum(a * tcn, 1e-12)); w = np.where(a > 0, w, 0.0)
    G = rhT * w * a; I = rhT * w * kap * imm
    return G, I, G - I, br, w, rh
def calibrate(E, pot, a, u, net_m):
    """common level c of imm_l = c*u_l (<1) with sum_l net_l = net_m; None if net_m outside the attainable range (gate-limited month)"""
    f = lambda c: layer_net(E, pot, a, np.minimum(c * u, 0.999), KAP, TCN)[2].sum() - net_m
    if f(0.0) < 0: return 0.0, "net above ungated max (gate-limited): imm=0"
    lo, hi = 0.0, 1.0
    while f(hi) > 0 and hi < 1e6: hi *= 4
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi), "ok"
def model(key, dist):
    X = P[key]; S = snapshot("N2_T_RHF_" + key); R = np.array(X["RHSOM_monthly"]); nm = np.array(X["NETNMIN_monthly"]); nim = np.array(X["NIMMOB_monthly"])
    pot = potential(S); potT = sum(pot.values()); a = S["a"]; idx = np.arange(S["n"])
    u = np.where(S["ok"], 1.0, 0.0) if dist == "uni" else np.where(S["ok"], S["avln"] / S["dz"], 0.0)
    if dist == "avln": u = u / u.max()
    floor = float(R[[0, 1, 2]].mean())                      # frozen-column RH floor (Jan-Mar mean), not part of the thawed-gate N cycle
    c = np.zeros(12); flag = [""] * 12; imm = np.zeros((12, S["n"])); masks = np.zeros((12, S["n"]), bool); E = np.zeros(12); kk = np.zeros(12, int); nimm_err = np.zeros(12)
    cum = np.cumsum(S["dz"])
    for m in THAW:
        best = None
        for k in range(2, S["n"] + 1):
            mk = (idx < k) & S["ok"]
            if mk.sum() == 0 or potT[mk].sum() <= 0: continue
            Ek = max(R[m] - floor, 1e-9) / potT[mk].sum(); pm = {p: pot[p] * mk for p in POOLS}
            ck, fl = calibrate(Ek, pm, a, u * mk, nm[m]); npred = float(np.minimum(ck * u * mk, 0.999).sum()); err = abs(npred - nim[m]) / max(nim[m], 1e-9)
            if best is None or err < best[0]: best = (err, k, ck, fl, Ek, mk)
        nimm_err[m], kk[m], c[m], flag[m], E[m], masks[m] = best; imm[m] = np.minimum(c[m] * u * masks[m], 0.999)
    x = np.where(imm > 0, imm * KN2 / (1 - imm), 0.0)
    net_w = float(nm[WIN].sum())
    def total(tcn=TCN, kap=KAP, kn2=KN2, pot_=None, s_lit=1.0, ksc=None, lcc=LCC, xs=1.0, asc=1.0):
        pt = potential(S, s_lit, ksc, lcc) if pot_ is None else pot_
        t = 0.0
        for m in THAW:
            im = (x[m] * xs) / (kn2 + x[m] * xs) if True else imm[m]
            im = np.where(x[m] > 0, im, 0.0)
            t += layer_net(E[m], {p: pt[p] * masks[m] for p in POOLS}, a * asc, im, kap, tcn)[2].sum()
        return t + net_w
    base = total(); out = dict(dist=dist, c=c.tolist(), thaw_layers_k=kk.tolist(), thaw_depth_m=[float(cum[k - 1]) if k > 0 else 0.0 for k in kk], nimmob_rel_err=nimm_err.tolist(), E=E.tolist(), rh_floor=floor, flag=flag, base_net=base, measured_net=float(nm.sum()), net_w=net_w)
    # exact decomposition (thawed months)
    Gm = np.zeros(12); Im = np.zeros(12); Gp = {p: np.zeros(12) for p in POOLS}; Ip = {p: np.zeros(12) for p in POOLS}; Gl = np.zeros(S["n"]); Il = np.zeros(S["n"]); Nl = np.zeros(S["n"]); nneg = np.zeros(12)
    for m in THAW:
        pmk = {p: pot[p] * masks[m] for p in POOLS}; pmT = sum(pmk.values()); G, I, N, br, w, rh = layer_net(E[m], pmk, a, imm[m], KAP, TCN); Gm[m] = G.sum(); Im[m] = I.sum(); Gl += G; Il += I; Nl += N; nneg[m] = int((~br & masks[m]).sum())
        for p in POOLS:
            fr = np.where(pmT > 0, pmk[p] / np.maximum(pmT, 1e-12), 0.0); Gp[p][m] = (G * fr).sum(); Ip[p][m] = (I * fr).sum()
    out.update(G_m=Gm.tolist(), I_m=Im.tolist(), net_m_model=(Gm - Im).tolist(), G_pool={p: Gp[p].tolist() for p in POOLS}, I_pool={p: Ip[p].tolist() for p in POOLS},
               G_layer=Gl.tolist(), I_layer=Il.tolist(), net_layer=Nl.tolist(), n_immobilising_layers=nneg.tolist(),
               G_thaw=float(Gm.sum()), I_thaw=float(Im.sum()), I_over_G=float(Im.sum() / Gm.sum()), imm_mean_thawed=float(np.mean([imm[m][masks[m]].mean() for m in THAW])),
               critical_cn_at_imm=[float(1 / (KAP * v)) if v > 0 else None for v in c[THAW] * (np.max(u) if dist == "uni" else 1.0)], nimmob_pred=[float(imm[m].sum()) for m in range(12)], nimmob_meas=nim.tolist())
    # elasticities by central finite difference on the same total (first-order, states fixed)
    h = 1e-3; el = {}
    def lnd(fn):  # d net / d ln(param) ; fn(s) returns total net for the parameter scaled by s
        return (fn(1 + h) - fn(1 - h)) / (np.log(1 + h) - np.log(1 - h))
    lev = {"nmincnsoil": lambda s: total(tcn=TCN * s), "micbnup": lambda s: total(kap=KAP * s), "propftos(decay)": lambda s: total(kap=NUP * dec(PROPFTOS * s)),
           "kn2": lambda s: total(kn2=KN2 * s), "kdc_all": lambda s: total(ksc={p: s for p in POOLS}),
           "litter_cn": lambda s: total(s_lit=s), "lcclnc": lambda s: total(lcc=LCC * s), "avln_stock(state)": lambda s: total(xs=s), "soil_N:C(state)": lambda s: total(asc=s)}
    for p in POOLS: lev["kdc_" + p] = (lambda p: lambda s: total(ksc={p: s}))(p)
    for k, fn in lev.items(): el[k] = float(lnd(fn) / base)
    out["elasticity"] = el
    # required single-lever scale to reach TARGET (net_w held), first-order, states fixed; scan for a root
    req = {}
    for k, fn in lev.items():
        grid = np.exp(np.linspace(np.log(1e-2), np.log(1e2), 801)); v = np.array([fn(s) for s in grid]) - TARGET
        idx = [i for i in range(len(grid) - 1) if v[i] * v[i + 1] <= 0]
        if not idx: req[k] = dict(scale=None, note="no root in 1e-2..1e2 (max net %.3f, min %.3f)" % (v.max() + TARGET, v.min() + TARGET)); continue
        i = min(idx, key=lambda j: abs(np.log(grid[j]))); lo, hi = grid[i], grid[i + 1]
        for _ in range(100):
            mid = np.sqrt(lo * hi)
            if (fn(mid) - TARGET) * (fn(lo) - TARGET) <= 0: hi = mid
            else: lo = mid
        req[k] = dict(scale=float(np.sqrt(lo * hi)))
    out["required"] = req
    out["net_limit_kn2_inf"] = float(total(kn2=1e9)); out["net_limit_micbnup_0"] = float(total(kap=0.0))
    out["pool_share_pot"] = {p: float(pot[p].sum() / potT.sum()) for p in POOLS}
    out["litter_layer_share"] = float(potT[S["litter"]].sum() / potT.sum()); out["organic_layers_0_4_share"] = float(potT[:5].sum() / potT.sum())
    out["snapshot"] = dict(n=S["n"], type=S["type"].tolist(), dz=S["dz"].tolist(), a=S["a"].tolist(), cn=[float(1 / v) if v > 0 else None for v in S["a"]], avln=S["avln"].tolist(),
                           ltrcn=S["ltr"].tolist(), ok=S["ok"].tolist(), C={p: S["C"][p].tolist() for p in POOLS}, orgn=S["orgn"].tolist(), pot={p: pot[p].tolist() for p in POOLS})
    return out
O = {k: {d: model(k, d) for d in ("uni", "avln")} for k in ("A", "B")}
# organic-uptake share if (TARGET - net) of extra inorganic N is partly taken up (eps), fixed total uptake
for k in ("A", "B"):
    X = P[k]; up = X["uptake"]; org = X["NUPTAKEORG"]; inorg = up - org; net = X["NETNMIN"]; den = org / X["org_share_gram"]; gi = den - org   # graminoid (NORG-eligible) denominator
    O[k]["org_share"] = dict(total_now=org / up, total_inorg_uptake=inorg, uptake=up, total_after={str(e): float(1 - (inorg + e * (TARGET - net)) / up) for e in (0.3, 0.5, 1.0)},
                             gram_now=X["org_share_gram"], gram_den=den, gram_inorg_uptake=gi, gram_after={str(e): float(1 - (gi + e * (TARGET - net)) / den) for e in (0.3, 0.5, 1.0)},
                             gram_eps1_net_min_needed_for_80pct=float(net + max(0.0, 0.2 * den - gi)), delta_net=TARGET - net)
# ---- mean-field variants (single effective layer, positive branch): fewest assumptions ----
def meanfield(key, which):
    X = P[key]; S = snapshot("N2_T_RHF_" + key); R = np.array(X["RHSOM_monthly"]); nm = np.array(X["NETNMIN_monthly"]); pot = potential(S); potT = sum(pot.values()); a = S["a"]; ok = S["ok"]
    if which == "pot": s1 = float((potT * a).sum() / potT[ok].sum()); s2 = float((potT * a ** 2).sum() / potT[ok].sum())
    else: s1 = float(S["orgn"][ok].sum() / sum(S["C"][p][ok].sum() for p in POOLS)); s2 = s1 ** 2
    G = R * TCN * s2; I = G - nm; imm = np.where(R > 0, I / (R * TCN * KAP * s1), 0.0); x = imm * KN2 / (1 - imm); net_w = float(nm[WIN].sum()); sh = {p: float(pot[p].sum() / potT.sum()) for p in POOLS}
    shl = float(potT[S["litter"]].sum() / potT.sum())
    def total(tcn=TCN, kap=KAP, kn2=KN2, fm=1.0, xs=1.0, asc=1.0):
        t = 0.0
        for m in THAW: t += fm * R[m] * tcn * (s2 * asc ** 2 - kap * s1 * asc * x[m] * xs / (kn2 + x[m] * xs))
        return t + net_w
    base = total(); h = 1e-3; lnd = lambda fn: (fn(1 + h) - fn(1 - h)) / (np.log(1 + h) - np.log(1 - h))
    fmk = lambda p, s: 1 + (s - 1) * sh[p]; fmall = lambda s: s
    lev = {"nmincnsoil": lambda s: total(tcn=TCN * s), "micbnup": lambda s: total(kap=KAP * s), "propftos(decay)": lambda s: total(kap=NUP * dec(PROPFTOS * s)), "kn2": lambda s: total(kn2=KN2 * s),
           "kdc_all": lambda s: total(fm=s), "litter_cn": lambda s: total(fm=1 + shl * (s ** -EXP - 1)), "lcclnc": lambda s: total(fm=1 + shl * (s ** EXP - 1)), "avln_stock(state)": lambda s: total(xs=s), "soil_N:C(state)": lambda s: total(asc=s)}
    for p in POOLS: lev["kdc_" + p] = (lambda p: lambda s: total(fm=fmk(p, s)))(p)
    el = {k: float(lnd(fn) / base) for k, fn in lev.items()}; req = {}
    for k, fn in lev.items():
        grid = np.exp(np.linspace(np.log(1e-2), np.log(1e2), 801)); v = np.array([fn(g) for g in grid]) - TARGET; idx = [i for i in range(len(grid) - 1) if v[i] * v[i + 1] <= 0]
        if not idx: req[k] = dict(scale=None); continue
        i = min(idx, key=lambda j: abs(np.log(grid[j]))); lo, hi = grid[i], grid[i + 1]
        for _ in range(100):
            mid = np.sqrt(lo * hi)
            if (fn(mid) - TARGET) * (fn(lo) - TARGET) <= 0: hi = mid
            else: lo = mid
        req[k] = dict(scale=float(np.sqrt(lo * hi)))
    return dict(s1=s1, s2=s2, base_net=base, measured_net=float(nm.sum()), G_m=G.tolist(), I_m=I.tolist(), imm_eff=imm.tolist(), G_thaw=float(G[THAW].sum()), I_thaw=float(I[THAW].sum()), I_over_G=float(I[THAW].sum() / G[THAW].sum()),
                elasticity=el, required=req, net_limit_kn2_inf=float(total(kn2=1e9)), net_limit_micbnup_0=float(total(kap=0.0)), pool_share_pot=sh, litter_layer_share=shl)
for k in ("A", "B"):
    for w in ("pot", "col"): O[k]["mf_" + w] = meanfield(k, w)
# ---- summary: elasticity and required-scale ranges over the four structural variants per run ----
LEV = ["micbnup", "kn2", "nmincnsoil", "propftos(decay)", "kdc_all", "kdc_sompr", "kdc_raw", "litter_cn", "lcclnc", "kdc_soma", "kdc_somcr", "avln_stock(state)", "soil_N:C(state)"]
VARS = ["mf_pot", "mf_col", "uni", "avln"]; SUM = {}
for k in ("A", "B"):
    SUM[k] = {}
    for l in LEV:
        e = [O[k][v]["elasticity"][l] for v in VARS]; r = [O[k][v]["required"][l]["scale"] for v in VARS]
        SUM[k][l] = dict(e_min=min(e), e_max=max(e), e_by_variant=dict(zip(VARS, e)), req_by_variant=dict(zip(VARS, r)), req_min=min([x for x in r if x is not None], default=None), req_max=max([x for x in r if x is not None], default=None), n_noroot=sum(1 for x in r if x is None))
O["summary"] = SUM
O["param_ranges_34_CMTs"] = dict(kn2=[0.0042, 0.0042], nmincnsoil=[11.26, 30.32], lcclnc=[16.7, 115.0], micbnup=[0.167, 5.995], kdcrawc=[0.004857, 0.93], kdcsoma=[0.000925, 0.93], kdcsompr=[2.9e-05, 0.91], kdcsomcr=[0.0, 0.000709], propftos=[0.0, 0.2],
                                 CMT06=dict(kn2=0.0042, nmincnsoil=29.73, lcclnc=41.3, micbnup=2.9876472, kdcrawc=5.858717e-02, kdcsoma=1.814192e-02, kdcsompr=8.735214e-04, kdcsomcr=1.294781e-06, propftos=0.2))
Rr = np.array(P["B"]["RHSOM_monthly"]) / np.array(P["A"]["RHSOM_monthly"]); nA = np.array(P["A"]["NETNMIN_monthly"]); nB = np.array(P["B"]["NETNMIN_monthly"])
O["natexp_A_to_B"] = dict(RH_ratio=Rr.tolist(), net_A=nA.tolist(), net_B=nB.tolist(), fixed_state_pred_net_B=(nA * Rr).tolist(), thaw_A=float(nA[THAW].sum()), thaw_pred=float((nA * Rr)[THAW].sum()),
                          thaw_real=float(nB[THAW].sum()), NIMMOB_ratio=(np.array(P["B"]["NIMMOB_monthly"]) / np.maximum(np.array(P["A"]["NIMMOB_monthly"]), 1e-12)).tolist(),
                          AVLN_A=P["A"]["soil"]["AVLN"], AVLN_B=P["B"]["soil"]["AVLN"], RH_thaw_A=float(np.array(P["A"]["RHSOM_monthly"])[THAW].sum()), RH_thaw_B=float(np.array(P["B"]["RHSOM_monthly"])[THAW].sum()))
O["natexp_tfd"] = dict(net_A=P53["A"]["NETNMIN"], net_B=P53["B"]["NETNMIN"], RH_A=P53["A"]["RH"], RH_B=P53["B"]["RH"])
O["consts"] = dict(decay=DECAY, kappa=KAP, tcn=TCN, kn2=KN2, micbnup=NUP, lcclnc=LCC, propftos=PROPFTOS, kdc=KDC, target=TARGET, thaw_months=THAW, exp=EXP,
                   NIMMOB_note="NIMMOB output = month-mean (time=1) of the dimensionless fraction sum_l nimmob_l, NOT an N flux")
json.dump(O, open(T + "dataN2/an55.json", "w"), indent=1)
f3 = lambda v: np.round(np.array(v, dtype=float), 3)
for k in ("A", "B"):
    for d in ("uni", "avln"):
        M = O[k][d]; print("=====", k, d, "base %.4f vs measured %.4f" % (M["base_net"], M["measured_net"]), "flags", [f for f in M["flag"] if f])
        print(" G_m", f3(M["G_m"])[4:10], "I_m", f3(M["I_m"])[4:10], "G_thaw %.3f I_thaw %.3f I/G %.2f" % (M["G_thaw"], M["I_thaw"], M["I_over_G"]), "mean imm %.4f" % M["imm_mean_thawed"]); print(" thaw layers k", M["thaw_layers_k"][4:10], "depth", np.round(M["thaw_depth_m"][4:10], 2), "NIMMOB pred", f3(M["nimmob_pred"])[4:10], "meas", f3(M["nimmob_meas"])[4:10])
        print(" n_immobilising_layers", M["n_immobilising_layers"][4:10], "rh floor %.2f" % M["rh_floor"])
        print(" elasticity", {a: round(b, 2) for a, b in M["elasticity"].items()})
        print(" required", {a: (None if b["scale"] is None else round(b["scale"], 3)) for a, b in M["required"].items()}, [b.get("note") for b in M["required"].values() if b.get("note")])
        print(" limits kn2->inf %.3f micbnup->0 %.3f" % (M["net_limit_kn2_inf"], M["net_limit_micbnup_0"]), "pool share", {a: round(b, 3) for a, b in M["pool_share_pot"].items()}, "litter-layer share %.2f" % M["litter_layer_share"])
    print(" org share", O[k]["org_share"])
N = O["natexp_A_to_B"]; print("A->B thawed net: A %.4f fixed-state prediction %.4f realised %.4f; RH thawed A %.1f B %.1f" % (N["thaw_A"], N["thaw_pred"], N["thaw_real"], N["RH_thaw_A"], N["RH_thaw_B"]))

for k in ("A", "B"):
    for w in ("mf_pot", "mf_col"):
        M = O[k][w]; print("=====", k, w, "s1 %.4f s2 %.2e G_thaw %.3f I_thaw %.3f I/G %.2f limit(kn2->inf) %.3f" % (M["s1"], M["s2"], M["G_thaw"], M["I_thaw"], M["I_over_G"], M["net_limit_kn2_inf"]))
        print(" elasticity", {a: round(b, 2) for a, b in M["elasticity"].items()}); print(" required", {a: (None if b["scale"] is None else round(b["scale"], 3)) for a, b in M["required"].items()})
print("SUMMARY (elasticity range over mf_pot, mf_col, uni, avln | required-scale range)")
for k in ("A", "B"):
    for l in LEV: q = SUM[k][l]; print(k, l.ljust(16), "e [%.2f, %.2f]" % (q["e_min"], q["e_max"]), "req", None if q["req_min"] is None else "[%.3f, %.3f]" % (q["req_min"], q["req_max"]), "noroot", q["n_noroot"])
