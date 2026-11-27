import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D="/workspace/hg/nloss/data/"; F="/workspace/hg/nloss/figs/"
R=json.load(open(D+"nstarve/an_ns.json"))
def L(p): t=open(p).read(); return json.loads(t[t.index("{"):])
HA=L(D+"nextract3/dataN3/an_ne3_hg.txt"); HB=L(D+"nstarve/an_ns_hg.txt")
PFT=["Decid","Sedges","Grasses","Forbs","Lichens","Feather","Sphag"]; col=plt.cm.tab10.colors  # CMT06
# fig80 debt trajectories
fig,ax=plt.subplots(1,2,figsize=(12,4.5))
d=R["tlk"]["NS3"]["sp"]["debt"]; fl=R["tlk"]["NS3"]["sp"]["flagged_pft"]
for ip in sorted(d,key=int):
    a=np.array(d[ip]); i=int(ip)
    if a.max()>0: ax[0].plot(np.arange(1,len(a)+1),a,color=col[i],label=f"{PFT[i]}"+(" (flagged y10)" if fl[i] else ""))
ax[0].set(title="Toolik-prod, mode 3, sp200: N debt per PFT",xlabel="spin-up year",ylabel="ndebt (g N m$^{-2}$)"); ax[0].legend(); ax[0].grid(alpha=.3)
dS=R["hg"]["ns3"]["debt_S"]; dC=R["hg"]["ns3"]["debt_C"]
for ip in sorted(dS,key=int):
    a=np.array(dS[ip]); c=np.array(dC.get(ip,[])); i=int(ip)
    if a.max()>0 or (len(c) and c.max()>0):
        ax[1].plot(np.arange(1,len(a)+1),a,color=col[i],label=PFT[i])
        if len(c): ax[1].plot(np.arange(len(a)+1,len(a)+len(c)+1),c,color=col[i],ls="--")
ax[1].axvline(len(a)+.5,color="k",lw=.8); ax[1].text(len(a)+3,0.1,"transient (dashed)")
ax[1].set(title="Hg Toolik, mode 3: N debt per PFT (sp200 + tr)",xlabel="year",ylabel="ndebt (g N m$^{-2}$)"); ax[1].legend(); ax[1].grid(alpha=.3)
fig.suptitle("§40 NSTARVE: debt is never repaid for Decid/Grasses/Forbs (0 yrs with decrease); linear growth 0.012-0.022 g/yr (Toolik-prod)")
fig.tight_layout(); fig.savefig(F+"hg_t2_fig80_nstarve_debt.png",dpi=120)
# fig81 give-ups per PFT + closure
v3pft=[964,586,2206,2202,0,0,148]  # §39 diag, Toolik-prod v3 sp200
ns3pft=R["tlk"]["NS3"]["sp"]["veg_giveups_pft"]
fig,ax=plt.subplots(1,2,figsize=(12,4.5)); x=np.arange(7); w=.38
ax[0].bar(x-w/2,v3pft,w,label=f"v3 (total {R['tlk']['V3']['sp']['veg_giveups']})",color="tab:red")
ax[0].bar(x+w/2,ns3pft,w,label=f"mode 3 (total {R['tlk']['NS3']['sp']['veg_giveups']})",color="tab:blue")
ax[0].set_yscale("symlog",linthresh=10); ax[0].set_xticks(x); ax[0].set_xticklabels(PFT)
ax[0].set(title=f"Toolik-prod sp200 veg give-ups per PFT (base total {R['tlk']['base']['sp']['veg_giveups']})",ylabel="give-ups"); ax[0].legend()
for a,lab,c in [("base","base","gray"),("V3","v3","tab:red")]:
    s=np.array(R["tlk"][a]["sp"]["closure"]["N_resid_series"]); ax[1].plot(np.abs(s)+1e-9,color=c,lw=.8,label=lab)
s=np.array(R["tlk"]["NS3"]["sp"]["closure"]["N_resid_series"]); ax[1].plot(np.abs(s)+1e-9,color="tab:orange",lw=.8,label="mode 3 uncorrected (= debt growth)")
s=np.array(R["tlk"]["NS3"]["sp"]["closure"]["N_resid_series_corr"]); ax[1].plot(np.abs(s)+1e-9,color="tab:blue",lw=.8,label="mode 3 debt-corrected")
ax[1].set_yscale("log"); ax[1].set(title="Toolik-prod yearly |N residual|",xlabel="spin-up year",ylabel="g N m$^{-2}$ yr$^{-1}$"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(F+"hg_t2_fig81_nstarve_giveups_closure.png",dpi=120)
# fig82 changes vs base
def tl(a,k): return R["tlk"][a]["sp"][k]
vars_=["NPP","GPP","uptake","AVLN","VEGN","SOC/ORGN","LAI"]
def tvals(a):
    s=R["tlk"][a]["sp"]; return [np.mean(s["NPP"][-50:]) if isinstance(s["NPP"],list) else s["NPP"], None,None,None,None,None,None]
import re
txt=open(D+"nstarve/an_ns_print.txt").read()
def grab(site,arm):
    m=re.search(rf"^{site} {arm} (.*)$",txt,re.M).group(1); g=lambda k: float(re.search(rf"{k}=([-\d.e+]+)",m).group(1))
    return [g("NPP"),g("GPP"),g("uptake_per_yr"),g("AVLN"),g("VEGNTOT_end"),(g("SOC_end") if "HPC" in site or "TVC" in site else g("ORGN_end")),(g("LAI_tot_last50") if site=="tlk" else g("LEAFC_annmax"))]
def hg(v): C=v["C"];N=v["N"]; return [C["NPP"],C["GPP"],N["up_vasc"]+N["up_nonvasc"],C["AVLN"],C["VEGC"],C["SOC"],C["LAI"]]
sets={"Toolik-prod":[grab("tlk",a) for a in ("base","V3","NS3")],
      "Hg Toolik":[hg(HB["off2"]),hg(HA["v3"]),hg(HB["ns3"])],
      "HPC Warming":[grab("prod HPC_Warming_nfeed",a) for a in ("base","V3","NS3")],
      "TVC Warming":[grab("prod TVC_Warming_nfeed",a) for a in ("base","V3","NS3")]}
fig,ax=plt.subplots(1,4,figsize=(17,4.5),sharey=True)
for k,(nm,(b,v,n)) in enumerate(sets.items()):
    lab=list(vars_); 
    if nm=="Hg Toolik": lab[4]="VEGC"
    if nm.startswith(("HPC","TVC")): lab[6]="LEAFCmax"
    if nm=="Toolik-prod": lab[5]="ORGN"
    pv=[100*(v[i]/b[i]-1) for i in range(7)]; pn=[100*(n[i]/b[i]-1) for i in range(7)]
    ax[k].bar(x-w/2,pv,w,color="tab:red",label="v3"); ax[k].bar(x+w/2,pn,w,color="tab:blue",label="mode 3")
    ax[k].set_xticks(x); ax[k].set_xticklabels(lab,rotation=45); ax[k].axhline(0,color="k",lw=.6); ax[k].set_title(nm); ax[k].grid(alpha=.3,axis="y")
ax[0].set_ylabel("% change vs base"); ax[0].legend(); ax[0].set_ylim(-100,270)
fig.suptitle("§40: v3 and mode 3 vs base (Toolik LAI: v3 +77% is frozen-PFT artefact; HPC/TVC: mode 3 ≈ v3)")
fig.tight_layout(); fig.savefig(F+"hg_t2_fig82_nstarve_vs_base.png",dpi=120)
print("done")
