# §41 NORG design figure from existing data only (no runs): gate feasibility + required organic-N rate.
import json, re, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D="/workspace/hg/nloss/data/"; F="/workspace/hg/nloss/figs/"
T={"Decid":0.041,"Sedges":1.758,"Grasses":0.382,"Forbs":0.089,"Lichens":0.01,"Feather":0.033,"Sphag":0.012}  # pyddt CMT06 Nuptake
gram=T["Sedges"]+T["Grasses"]; nonv=T["Lichens"]+T["Feather"]+T["Sphag"]
I_net=0.15-0.08   # BNF+dep (bnf_asym 0.15) minus leaching (~0.08, Hg NLOST)
def share(nm, a_forb=0.3, a_dec=0.8):
    M=nm+I_net; other=T["Forbs"]*(1-a_forb)+T["Decid"]*(1-a_dec)+nonv
    return 1-(M-other)/gram
nm=np.linspace(0.0,1.6,200)
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
ax[0].plot(nm,100*np.clip(share(nm),0,1),"k",lw=2,label="graminoid organic share needed for total uptake 2.33")
ax[0].axhspan(30,70,color="tab:green",alpha=.15,label="gate: organic share 30-70%")
ax[0].axvspan(0.2,1.0,color="tab:blue",alpha=.10,label="gate: net min 0.2-1.0")
ax[0].axvline(0.425,color="tab:blue",ls="--",label="obs net min ~0.42 (Shaver 2014; Giblin 1991)")
txt=open(D+"nstarve/an_ns_print.txt").read()
g=lambda s,a,k: float(re.search(rf"^{s} {a} .*?{k}=([-\d.e+]+)",txt,re.M).group(1))
def L(p): t=open(p).read(); return json.loads(t[t.index("{"):])
H=L(D+"nstarve/an_ns_hg.txt")
pts=[("Toolik-prod base",g("tlk","base","NETNMIN")),("Toolik-prod mode 3",g("tlk","NS3","NETNMIN")),("Hg base",H["off2"]["N"]["NETNMIN"]),("Hg mode 3",H["ns3"]["N"]["NETNMIN"])]
for i,(lab,x) in enumerate(pts): ax[0].plot(x,100*min(1,share(x)),"o",ms=7,label=f"{lab}: net min {x:.3f}")
ax[0].set(xlabel="net N mineralisation (g N m$^{-2}$ yr$^{-1}$)",ylabel="organic share of graminoid uptake (%)",ylim=(0,105),
          title="Gate feasibility (steady state, mineral uptake ≤ net min + inputs − leaching)")
ax[0].legend(fontsize=7,loc="lower left")
# panel b: labile organic N (from existing restarts, read-only) and the k_org needed
lon={"Toolik-prod (sp200 end)":24.7,"Hg Toolik (tr end)":10.1}
need=np.array([0.05,0.5,1.0,1.7])
x=np.arange(len(need)); w=.38
for j,(k,v) in enumerate(lon.items()):
    ax[1].bar(x+(j-.5)*w,100*need/v,w,label=f"{k}: LON = {v} g N m$^{{-2}}$")
ax[1].set_xticks(x); ax[1].set_xticklabels(["0.05\n(mode-3 debt\nborrow, Toolik)","0.5","1.0","1.7\n(2.33 − mineral)"])
ax[1].set(xlabel="organic N uptake to supply (g N m$^{-2}$ yr$^{-1}$)",ylabel="required LON turnover to plants (% yr$^{-1}$)",
          title="LON = ORGN·(RAWC+SOMA)/SOC per layer; k_org needed")
ax[1].axhline(100*0.10*4,color="k",ls=":",lw=1); ax[1].set_ylim(0,48); ax[1].text(0.6,100*0.10*4+1.2,"φ_max 0.10/month × 4 thawed months",fontsize=8)
ax[1].legend(fontsize=8); ax[1].grid(alpha=.3,axis="y")
n70=nm[np.argmin(abs(share(nm)-0.70))]
fig.suptitle(f"§41 NORG design: the uptake-2.33 and organic-share-≤70% gates together need net min ≥ {n70:.2f}; the Toolik models sit at 0.03-0.17")
fig.tight_layout(); fig.savefig(F+"hg_t2_fig83_norg_gate_feasibility.png",dpi=120)
for v in (0.2,0.425,0.7,1.0): print("netmin",v,"needed share %.2f"%share(v))
print("netmin for share 0.70: %.3f"%(nm[np.argmin(abs(share(nm)-0.70))]),"for 0.30: %.3f"%(nm[np.argmin(abs(share(nm)-0.30))]))
