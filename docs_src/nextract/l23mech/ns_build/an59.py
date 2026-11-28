#!/usr/bin/env python3
"""Section 59 L23MECH (read-only, 0 core-h): why do root-litter-fed fibric layers 2-3 become N-poor?  Code trace (see notes) +
numbers from EXISTING outputs/restarts only.  Each quantity is tagged  [EXACT] (read from a restart/output),  [DERIVED] (algebra on exact data, assumptions listed),
[OFFLINE] (model of a code rule, not a run).  -> /workspace/hg/nloss/data/l23mech/an59.json
Layer indices follow the restart: idx0 = live/dead moss (type 0), idx1..3 = fibric L1..L3 (type 1), idx4.. = humic (type 2).
"""
import json, numpy as np, netCDF4 as nc, os
T = "/home/ejafarov/tem-dev/hg_t2/"; S2 = T + "sites2/"
POOLS = ("rawc", "soma", "sompr", "somcr")
A_, B_ = 0.0652, 0.708          # coefshlwa/b CMT06 (parameters/cmt_dimground.txt)
DEC = lambda pf: 0.26299 + 1.14757 * pf - 0.42956 * pf ** 2
KAP = 2.9876472 * DEC(0.2); TCN = 29.73; KN2 = 0.0042
Cf = lambda z: A_ * (100 * z) ** B_ * 1e4                    # Ground::carbonFromThickness (shallow organic)
Tf = lambda c: (c / 1e4 / A_) ** (1 / B_) / 100              # thicknessFromCarbon
def snap(path):
    x = nc.Dataset(path); g = lambda k: np.asarray(x.variables[k][:], float)[0, 0]
    n = int(g("numsl")); d = dict(n=n, type=g("TYPEsoil")[:n], dz=g("DZsoil")[:n], orgn=g("orgn")[:n], avln=g("avln")[:n], rootfrac=g("rootfrac"), ts=g("TSsoil")[:n])
    for p in POOLS: d[p] = g(p)[:n]
    for k_ in ("type", "dz", "orgn", "avln", "ts") + POOLS:
        d[k_] = np.concatenate([d[k_], np.zeros(22 - n) + (-1 if k_ == "type" else 0)])
    d["C"] = sum(d[p] for p in POOLS); d["CN"] = np.where(d["orgn"] > 0, d["C"] / np.maximum(d["orgn"], 1e-12), np.nan); return d
EQ = snap(S2 + "N2_T_RHF_A/restart_in/restart-eq.nc"); SA = snap(S2 + "N2_T_RHF_A/output/restart-sp.nc"); SB = snap(S2 + "N2_T_RHF_B/output/restart-sp.nc")
R = {}
# ---------------------------------------------------------------- 1 geometry: layer C vs thickness-C profile  [EXACT snapshot, DERIVED comparison]
def geom(S, name):
    f = np.where(S["type"] == 1)[0]; i1 = f[0]; Cst = S["C"][f].sum(); Tst = S["dz"][f].sum()
    assert len(f) == 3, (name, len(f))
    dz = S["dz"][f]
    prof = [Cf(dz[0]), Cf(dz[0] + dz[1]) - Cf(dz[0]), Cst - Cf(dz[0] + dz[1])]            # lower pieces take the profile, L1 = remainder (Ground::redivideShlwLayers/splitOneSoilLayer)
    prof_L1_remainder = Cst - prof[1] - prof[2]
    dec = np.array([S["C"][f[k]] - prof[k] for k in range(3)])                              # Dec C - January-reset C = net in-year change of the layer's own C (litter - RH - burial)
    F12 = dec[0]; F23 = dec[1] + F12                                                         # C pushed down the stack by the January reset (N-free in legacy)
    return dict(name=name, idx=f.tolist(), dz=dz.tolist(), C_dec=S["C"][f].tolist(), N_dec=S["orgn"][f].tolist(), CN_dec=S["CN"][f].tolist(), stack_C=float(Cst), stack_T=float(Tst),
                T_from_C=float(Tf(Cst)), prof_C=[float(x) for x in prof], C_minus_profile=[float(x) for x in dec], F12=float(F12), F23=float(F23), sum_check=float(dec.sum()))
R["geom"] = {k: geom(S, k) for k, S in (("eq", EQ), ("A", SA), ("B", SB))}
R["layers"] = {k: dict(type=S["type"].tolist(), dz=S["dz"].tolist(), C=S["C"].tolist(), N=S["orgn"].tolist(), CN=[None if not np.isfinite(v) else float(v) for v in S["CN"]], avln=S["avln"].tolist(),
               pools={p: S[p].tolist() for p in POOLS}) for k, S in (("eq", EQ), ("A", SA), ("B", SB))}
# ---------------------------------------------------------------- 2 layered monthly NETNMIN/NIMMOB (MICB_B baseline rerun, years 124-173)  [EXACT]
YA, YB = 124, 174
def lay(v, run="N2_T_MICB_B"):
    a = np.asarray(nc.Dataset(S2 + run + "/output/%s_monthly_sp.nc" % v).variables[v][:], float)[:, :, 0, 0]
    return a.reshape(-1, 12, a.shape[1])[YA:YB]
NET = lay("NETNMIN"); IMM = lay("NIMMOB"); RH_col = np.asarray(nc.Dataset(S2 + "N2_T_MICB_B/output/RHSOM_monthly_sp.nc").variables["RHSOM"][:], float)[:, 0, 0].reshape(-1, 12)[YA:YB]
net_ann = NET.sum(1).mean(0); imm_ann = IMM.sum(1).mean(0)
R["netmin"] = dict(window=[YA, YB], net_layer_annual=net_ann.tolist(), imm_layer_annual_fracsum=imm_ann.tolist(), net_monthly_L=[NET.mean(0)[:, i].tolist() for i in (1, 2, 3, 4)],
                   imm_monthly_L=[IMM.mean(0)[:, i].tolist() for i in (1, 2, 3, 4)], pos_month_frac_L=[float((NET[:, :, i] > 1e-12).mean()) for i in (1, 2, 3, 4)],
                   neg_month_frac_L=[float((NET[:, :, i] < -1e-12).mean()) for i in (1, 2, 3, 4)], rh_col_annual=float(RH_col.sum(1).mean()), rh_col_thaw=float(RH_col[:, 4:10].sum(1).mean()),
                   rh_col_winter=float(RH_col[:, [10, 11, 0, 1, 2, 3]].sum(1).mean()))
# ---------------------------------------------------------------- 3 invert RH_l from net_l = rh w (a - kap imm)  [DERIVED: a = N/C of a snapshot; both eq and year-200 given as bounds]
def invert(a):
    out = {}
    for l in range(0, 8):
        rh = np.zeros(12); okm = 0
        for m in range(12):
            net = NET[:, m, l].mean(); im = IMM[:, m, l].mean(); den = a[l] - KAP * im
            if abs(net) < 1e-12: continue
            w = a[l] * TCN if den >= 0 else 1.0 / (a[l] * TCN)
            if abs(den) < 0.05 * a[l]: continue                        # ill-conditioned (a ~ kap*imm)
            rh[m] = net / (w * den); okm += 1
        out[l] = (rh.sum(), rh.tolist(), okm)
    return out
a_eq = np.where(EQ["C"] > 0, EQ["orgn"] / np.maximum(EQ["C"], 1e-9), 0); a_end = np.where(SA["C"] > 0, SA["orgn"] / np.maximum(SA["C"], 1e-9), 0)
a_mid = 0.5 * (a_eq + a_end)
RHinv = {k: invert(a) for k, a in (("eq", a_eq), ("mid", a_mid), ("end", a_end))}
R["rh_derived"] = {k: {str(l): dict(thaw_RH_gC=v[0], monthly=v[1], n_months=v[2]) for l, v in d.items()} for k, d in RHinv.items()}
# independent layer RH (OFFLINE, section-55 potential model): rh_l = (RH_col_thaw - 6*floor) * pot_l / sum pot, pot_l = f_l * sum_p kd_p C_p  (f_l = (ltr_cn/41.3)^-0.784 for litter-fed layers)
KDC = dict(rawc=5.858717e-02, soma=1.814192e-02, sompr=0.0008735214, somcr=1.294781e-06)
def pot_layers(S, run="N2_T_RHF_A"):
    x = nc.Dataset(S2 + run + "/output/restart-sp.nc"); q = np.asarray(x.variables["prvltrfcnA"][:], float)[0, 0]            # [12, layer]
    ltr = np.zeros(22); ltr[:q.shape[1]] = q.sum(0) / q.shape[0]
    f = np.where(ltr > 0, (np.maximum(ltr, 1e-9) / 41.3) ** -0.784, 1.0)
    ok = (S["C"] > 0) & (S["orgn"] > 0) & (S["orgn"] / np.maximum(S["C"], 1e-9) < 0.2) & (S["type"] >= 0)
    return np.array([f[l] * sum(KDC[p] * S[p][l] for p in POOLS) * ok[l] for l in range(22)])
floor = float(RH_col[:, [0, 1, 2]].mean()); rh_thaw_net = float(RH_col[:, 4:10].sum(1).mean()) - 6 * floor
potA = pot_layers(SA); potE = pot_layers(EQ, "N2_T_RHF_A")  # eq restart has no prvltrfcnA copy in a different file: reuse A's litter-CN history for both (labelled)
rhP = rh_thaw_net * potA / potA.sum(); rhP_eq = rh_thaw_net * potE / potE.sum()
R["rh_potential"] = dict(floor_gC_per_month=floor, thaw_net_of_floor=rh_thaw_net, end=rhP.tolist(), eq=rhP_eq.tolist(), pot_end=potA.tolist())
# validation: predicted layer net min from rh_potential with measured imm  vs measured net
pred = {}
for l in range(1, 6):
    a = a_end[l]; rr = []
    for m in range(4, 10):
        im = IMM[:, m, l].mean(); den = a - KAP * im; w = a * TCN if den >= 0 else 1 / (a * TCN)
        rr.append(rhP[l] / 6.0 * w * den)
    pred[str(l)] = dict(pred=float(np.sum(rr)), meas_thaw=float(NET[:, 4:10, l].sum(1).mean()), meas_annual=float(net_ann[l]))
R["rh_potential"]["net_check"] = pred
R["rh_derived_sum_L0_7_mid"] = float(sum(v[0] for v in RHinv["mid"].values())); R["rh_col_thaw_check"] = R["netmin"]["rh_col_thaw"]
# per-layer release stoichiometry: N released per C respired (thawed, positive branch) w*a  vs stored N:C = a
stoich = {}
for l in (1, 2, 3, 4):
    a = a_mid[l]; im = IMM[:, 4:10, l].mean(); den = a - KAP * im
    stoich[str(l)] = dict(a_NC=float(a), CN=float(1 / a) if a > 0 else None, w=float(a * TCN), N_released_per_C=float(a * TCN * den), ratio_to_stored=float(TCN * den), imm_thaw_mean=float(im), kap_imm=float(KAP * im))
R["stoich"] = stoich
# ---------------------------------------------------------------- 4 C and N budgets for L1-L3 (run A, years ~0-200, December snapshot as annual steady cycle)
an56 = json.load(open(os.path.expanduser("~/tem-dev/nextract/wt/docs_src/nextract/l23diag/data/an56.json")))
rows = an56["A"]["rows"]; rowsB = an56["B"]["rows"]
Cin = [rows[i]["Cin"] for i in range(3)]; Nin = [rows[i]["Nin"] for i in range(3)]
G = R["geom"]["A"]; RHm = [float(rhP[i]) for i in (1, 2, 3)]   # budget uses the potential-model RH (the net-min inversion is ill-conditioned, see rh_derived)
dCy = [G["C_minus_profile"][i] for i in range(3)]            # litter - RH - burial (own C change inside a year)
Bur = [Cin[i] - RHm[i] - dCy[i] for i in range(3)]            # DERIVED: burial (C moved to humic with N at layer bulk C:N), residual of the C budget
bulk_a = [SA["orgn"][1 + i] / SA["C"][1 + i] for i in range(3)]; bulk_a_eq = [EQ["orgn"][1 + i] / EQ["C"][1 + i] for i in range(3)]
# NORG per layer (OFFLINE): column NUPTAKEORG per PFT (RHF_A, years 150-199) split per layer by pftCap rule b_l*s[p,l], b_l = LON_l, s = a_p*froot/sum
ap = np.array([0.8, 1.0, 1.0, 0.3, 0, 0, 0, 0, 0, 0])
U = np.asarray(nc.Dataset(S2 + "N2_T_RHF_A/output/NUPTAKEORG_yearly_sp.nc").variables["NUPTAKEORG"][:], float)[150:200, :, 0, 0].mean(0)
def norg_split(S):
    n = 22; rf = np.zeros((22, 10)); rf[:10, :] = S["rootfrac"]                       # [layer, pft]
    f = np.maximum(S["rawc"], 0) + np.maximum(S["soma"], 0); tot = np.maximum(S["C"], 1e-9); LON = np.maximum(S["orgn"], 0) * f / tot
    out = np.zeros(n); thaw = np.ones(n)
    for p in range(10):
        if U[p] <= 0: continue
        s = np.zeros(n)
        for l in range(n):
            den = sum(ap[q] * rf[l, q] for q in range(10) if ap[q] > 0 and rf[l, q] > 0)
            if den > 0 and ap[p] * rf[l, p] > 0: s[l] = ap[p] * rf[l, p] / den
        w = LON * s * thaw
        if w.sum() > 0: out += U[p] * w / w.sum()
    return out, LON
NORG_A, LON_A = norg_split(SA); NORG_eq, LON_eq = norg_split(EQ)
R["norg"] = dict(U_pft=U.tolist(), U_total=float(U.sum()), by_layer_end=NORG_A.tolist(), by_layer_eq=NORG_eq.tolist(), LON_end=LON_A.tolist(), LON_eq=LON_eq.tolist(), rootfrac_layer0_5=SA["rootfrac"][:6, :5].tolist(),
                 note="OFFLINE: all layers assumed thawed in the uptake months; per-PFT total from NUPTAKEORG; layer split by LON_l*a_p*froot share (pftCap rule); per-layer cap/phi not applied")
NL = [float(NORG_A[1 + i]) for i in range(3)]
NetN = [float(net_ann[1 + i]) for i in range(3)]
BurN = [Bur[i] * bulk_a[i] for i in range(3)]
dNy = [(SA["orgn"][1 + i] - EQ["orgn"][1 + i]) / 200.0 for i in range(3)]; dCy200 = [(SA["C"][1 + i] - EQ["C"][1 + i]) / 200.0 for i in range(3)]
# N residual per layer (legacy: no N follows the geometric C shift): dN = Nin - netmin - NORG - burialN + resid
Nres = [dNy[i] - (Nin[i] - NetN[i] - NL[i] - BurN[i]) for i in range(3)]
R["budget"] = dict(Cin=Cin, Nin=Nin, ltr_cn=[rows[i]["ltr_cn"] for i in range(3)], RH_derived_mid=RHm, RH_derived_eq=[RHinv["eq"][i][0] for i in (1, 2, 3)], RH_derived_end=[RHinv["end"][i][0] for i in (1, 2, 3)],
                   dC_in_year=dCy, burial_C_resid=Bur, bulk_NC_end=bulk_a, bulk_NC_eq=bulk_a_eq, burial_N=BurN, netmin=NetN, norg_offline=NL, dN_per_yr_eq_to_end=dNy, dC_per_yr_eq_to_end=dCy200, N_resid_unexplained=Nres,
                   F12_gC=G["F12"], F23_gC=G["F23"], F12_eq=R["geom"]["eq"]["F12"], F23_eq=R["geom"]["eq"]["F23"])
# counterfactual N flux if N followed the shifted C (layer_n_remap_fix=1 rule: orgn * C_moved/C_layer): OFFLINE, not a run
fixN12 = G["F12"] / SA["C"][1] * SA["orgn"][1]; fixN23 = G["F23"] / SA["C"][2] * SA["orgn"][2]
fixN12_eq = R["geom"]["eq"]["F12"] / EQ["C"][1] * EQ["orgn"][1]; fixN23_eq = R["geom"]["eq"]["F23"] / EQ["C"][2] * EQ["orgn"][2]
# first-order steady state: N* = N_in_total / k_N with k_N = N loss rate (netmin+norg+burialN)/N (loss linear in N at fixed C); L2 and L3 sequentially
def kN(i, S): return (NetN[i] + NL[i] + BurN[i]) / S["orgn"][1 + i]
k = [kN(i, SA) for i in range(3)]
Nstar2 = (Nin[1] + fixN12) / (k[1] + fixN23 / SA["orgn"][2] * 0 + (fixN23 / SA["orgn"][2]))   # carry-out N in the fixed scheme leaves L2 at rate F23/C2
Nstar3 = (Nin[2] + fixN23_eq * 0 + (F23N := (G["F23"] * Nstar2 / SA["C"][2]))) / k[2]
R["fixcf"] = dict(N_follow_C_L1_to_L2_end=fixN12, N_follow_C_L2_to_L3_end=fixN23, same_eq=[fixN12_eq, fixN23_eq], k_N_per_yr=k, Nstar_L2=float(Nstar2), Nstar_L3=float(Nstar3),
                  CN_star_L2=float(SA["C"][2] / Nstar2), CN_star_L3=float(SA["C"][3] / Nstar3), note="OFFLINE first-order (linear loss at fixed C, geometry-set C); counterfactual for layer_n_remap_fix=1, NOT a model run")
# decomposition-only effect on C:N (thawed): d ln(C/N)/dt from respiration alone = -(RH/C) * (1 - N-released-per-C / (N/C))
dec_only = {}
for i, l in enumerate((1, 2, 3)):
    a = a_mid[l]; st = stoich[str(l)]; rh = RHm[i]; c = 0.5 * (EQ["C"][l] + SA["C"][l])
    dec_only[str(l)] = dict(rh_gC=rh, dlnCN_per_yr=float(-(rh / c) * (1 - st["N_released_per_C"] / a)), note="negative = C:N falls from respiration (net min releases N slower than C)")
R["decomp_only"] = dec_only
# effective input stoichiometry of the C that enters each layer in a year (legacy: geometry-shifted C carries no N); steady-state C:N ~ this when C and N leave in proportion  [DERIVED / OFFLINE interpretation]
def effin(rws, g, S):
    Ci = [rws[i]["Cin"] for i in range(3)]; Ni = [rws[i]["Nin"] for i in range(3)]
    F12, F23 = g["F12"], g["F23"]; c12 = S["C"][1] / S["orgn"][1]; c23 = S["C"][2] / S["orgn"][2]
    out = {}
    out["L2_legacy"] = (Ci[1] + F12) / Ni[1]; out["L2_N_follows_C"] = (Ci[1] + F12) / (Ni[1] + F12 / c12); out["L2_litter_only"] = Ci[1] / Ni[1]
    out["L3_legacy"] = (Ci[2] + F23) / Ni[2]; out["L3_N_follows_C"] = (Ci[2] + F23) / (Ni[2] + F23 / c23); out["L3_litter_only"] = Ci[2] / Ni[2]
    out["share_Cin_Nfree_L2"] = F12 / (Ci[1] + F12); out["share_Cin_Nfree_L3"] = F23 / (Ci[2] + F23)
    out["obs_CN_L2"] = float(c23 * 0 + S["C"][2] / S["orgn"][2]); out["obs_CN_L3"] = float(S["C"][3] / S["orgn"][3])
    return out
R["effin"] = dict(eq=effin(rows, R["geom"]["eq"], EQ), A=effin(rows, R["geom"]["A"], SA), B=effin(rowsB, R["geom"]["B"], SB))
# burial / RH ranges (thaw-only RH from the potential model = lower bound; all-year RH = thaw x RH_col_annual/(thaw net of floor+...) upper bound scale)
scale_up = R["netmin"]["rh_col_annual"] / R["rh_potential"]["thaw_net_of_floor"]
R["burial_range"] = {str(i + 1): dict(RH_lo=float(rhP[1 + i]), RH_hi=float(rhP[1 + i] * scale_up), B_hi=float(Cin[i] - dCy[i] - rhP[1 + i]), B_lo=float(max(0.0, Cin[i] - dCy[i] - rhP[1 + i] * scale_up)),
               BN_lo=float(max(0.0, Cin[i] - dCy[i] - rhP[1 + i] * scale_up) * bulk_a[i]), BN_hi=float((Cin[i] - dCy[i] - rhP[1 + i]) * bulk_a[i])) for i in range(3)}
R["rh_scale_up"] = float(scale_up)
# humic receivers
R["humic"] = dict(CN_eq=[None if not np.isfinite(EQ["CN"][i]) else float(EQ["CN"][i]) for i in range(4, 8)], CN_end=[None if not np.isfinite(SA["CN"][i]) else float(SA["CN"][i]) for i in range(4, 8)],
                  burial_N_into_humic=float(sum(BurN)), burial_C_into_humic=float(sum(Bur)), burial_bulk_CN=float(sum(Bur) / sum(BurN)), N_L4_eq_end=[float(EQ["orgn"][4]), float(SA["orgn"][4])])
json.dump(R, open(T + "dataN2/an59.json", "w"), indent=1, default=float)
P = lambda *a: print(*a)
for k in ("eq", "A", "B"):
    g = R["geom"][k]; P(k, "dz", np.round(g["dz"], 4), "C", np.round(g["C_dec"], 0), "prof", np.round(g["prof_C"], 0), "C-prof", np.round(g["C_minus_profile"], 1), "F12 %.1f F23 %.1f" % (g["F12"], g["F23"]), "T %.4f Tfc %.4f" % (g["stack_T"], g["T_from_C"]))
P("netmin L0-7", np.round(net_ann[:8], 4), "imm", np.round(imm_ann[:8], 4), "pos frac L1-4", np.round(R["netmin"]["pos_month_frac_L"], 2), "neg", np.round(R["netmin"]["neg_month_frac_L"], 2))
P("RH derived thaw (eq/mid/end) L0..7:"); [P(k, [round(RHinv[k][l][0], 1) for l in range(8)], [RHinv[k][l][2] for l in range(8)]) for k in RHinv]
P("sum RH derived mid", R["rh_derived_sum_L0_7_mid"], "col thaw", R["rh_col_thaw_check"], "winter", R["netmin"]["rh_col_winter"])
for k_, v in R["budget"].items(): P(k_, np.round(v, 4) if isinstance(v, list) else v)
P("stoich", json.dumps(R["stoich"], default=float)); P("norg", np.round(NORG_A[:6], 4), "U", U.sum(), "LON", np.round(LON_A[:6], 2)); P("fix", json.dumps(R["fixcf"], default=float)); P("dec", R["decomp_only"]); P("humic", R["humic"]); P(json.dumps(R["effin"], default=float, indent=0)); P(json.dumps(R["burial_range"], default=float))
