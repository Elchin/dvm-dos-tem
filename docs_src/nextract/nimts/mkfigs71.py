import json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, os
T=os.path.expanduser("~/tem-dev/hg_t2/"); O=T+"figs71/"
b69=json.load(open(T+"dataN2/an69b.json")); b71=json.load(open(T+"dataN2/an71b.json")); c69=json.load(open(T+"dataN2/an69c.json")); c71=json.load(open(T+"dataN2/an71c.json"))
B={"F1 (initsoln 2206)":b69["F1"],"P1 (3500)":b69["P1"],"A (7600)":b71["A1"]}; C={"F1 (initsoln 2206)":c69["F1"],"P1 (3500)":c69["P1"],"A (7600)":c71["A1"]}
col={"F1 (initsoln 2206)":"#888","P1 (3500)":"#1f77b4","A (7600)":"#d62728"}
# ---------- fig134
f,ax=plt.subplots(1,4,figsize=(17,4.2))
for k,b in B.items():
    ys=sorted(int(y) for y in b["cn_series"]); ax[0].plot(ys,[b["cn_series"][str(y)]["deep"] for y in ys],"-o",ms=3,c=col[k],label=k); ax[0].plot(ys,[b["cn_series"][str(y)]["shallow"] for y in ys],"--s",ms=3,c=col[k])
ax[0].axhspan(18,32,color="g",alpha=.08); ax[0].set_xscale("symlog",linthresh=10); ax[0].set_xlabel("eq year"); ax[0].set_ylabel("layer C:N (solid deep, dashed shallow)"); ax[0].set_title("a  C:N drift in eq"); ax[0].legend(fontsize=7)
x=np.arange(3); w=.2
for i,(nm,key) in enumerate((("L0 moss","L0"),("rooted soil","rooted_soil"),("unrooted","unrooted"))):
    ax[1].bar(x+(i-1)*w*1.3,[B[k]["avln_sp"][key] for k in B],w*1.2,label=nm)
ax[1].set_xticks(x); ax[1].set_xticklabels(["F1","P1","A"]); ax[1].axhline(0.48,c="k",ls=":",lw=1); ax[1].set_ylabel("AVLN (g N m-2, sp yrs 150-199)"); ax[1].set_title("b  AVLN 3-part (target ~0.48 total)"); ax[1].legend(fontsize=7)
ax[2].bar(x-.17,[C[k]["net_aug_aug"] for k in B],.3,label="net min (all)",color="#2ca02c"); ax[2].bar(x+.17,[C[k]["net_organic_aug_aug"] for k in B],.3,label="organic horizon",color="#9467bd")
ax[2].axhspan(0.3,0.9,color="g",alpha=.1); ax[2].set_xticks(x); ax[2].set_xticklabels(["F1","P1","A"]); ax[2].set_ylabel("net min Aug-Aug (g N m-2 yr-1)"); ax[2].set_title("c  net mineralisation (band 0.3-0.9)"); ax[2].legend(fontsize=7)
ax[3].bar(x-.17,[C[k]["eq"]["dORGN_dt"] for k in B],.3,label="dORGN/dt eq 900-999",color="#ff7f0e"); ax[3].bar(x+.17,[C[k]["eq"]["NIN_minus_NLOST"] for k in B],.3,label="NINPUT-NLOST",color="#8c564b")
ax[3].set_xticks(x); ax[3].set_xticklabels(["F1","P1","A"]); ax[3].set_ylabel("g N m-2 yr-1"); ax[3].set_title("d  ORGN slope still = N input"); ax[3].legend(fontsize=7)
plt.tight_layout(); plt.savefig(O+"hg_t2_fig134_inita_cn_avln_netmin.png",dpi=130); plt.close()
# ---------- fig135
d=pd.read_csv(T+"sites2/N2_T_DP1_R/output/diag_layer_nstate.csv"); d=d[d.il>0]
u=d[(d.froot<=0)&(d.m==11)].groupby("yr").avln.sum(); nl=d.groupby("yr").numsl.first()
P=pd.read_csv(T+"dataN2/dp1_poollayer.csv",index_col=0)
f,ax=plt.subplots(1,3,figsize=(16,4.4))
ax[0].plot(u.index,u.values,c="#d62728",label="unrooted AVLN (Dec)"); ax[0].plot(P.index,P.orgn-P.orgn.iloc[100],c="#1f77b4",ls="--",label="ORGN of pool layer (- value at y100)")
ax[0].set_xlabel("eq year"); ax[0].set_ylabel("g N m-2"); ax[0].set_title("a  ~0.85 g N stranded in the 0.69-0.89 m layer by y500"); ax[0].legend(fontsize=7); ax[0].axvline(586,c="k",ls=":")
a2=ax[1]; a2.bar(P.index[:150],P.thaw_mo[:150],color="#ccc",label="months with liquid water"); a2.set_ylabel("months/yr with liq>0"); a2.set_xlabel("eq year"); b2=a2.twinx(); b2.semilogy(P.index[:150],P.kn.clip(lower=1e-6)[:150],c="#2ca02c",label="knmoist max"); b2.set_ylabel("knmoist (sws^3)",color="#2ca02c")
a2.set_title("b  the layer sits at the thaw front: thaw, tiny knmoist"); 
z=P.loc[575:600]; ax[2].plot(z.index,z.avln_end,"-o",ms=3,c="#d62728",label="AVLN of pool layer (Dec)"); ax[2].set_ylabel("g N m-2"); ax[2].set_xlabel("eq year")
b3=ax[2].twinx(); b3.step(nl.loc[575:600].index,nl.loc[575:600].values,where="mid",c="k",label="numsl"); b3.set_ylabel("numsl (20 <-> 21 = humic split)")
ax[2].set_title("c  y586: humic layer splits, thaw reaches the pool, AVLN drains"); ax[2].legend(fontsize=7,loc="center left")
plt.tight_layout(); plt.savefig(O+"hg_t2_fig135_diagp1_pool_build_split.png",dpi=130); plt.close()
# ---------- fig136
A=json.load(open(T+"dataN2/anV1.json"))
dd={}; 
for k,s in (("OFF","DP1_R"),("M1","NT_V1")):
    x=pd.read_csv(T+"sites2/N2_T_%s/output/diag_layer_nstate.csv"%s); x=x[(x.il>0)]; dd[k]=x
f,ax=plt.subplots(1,3,figsize=(16,4.4))
for k,c in (("OFF","#d62728"),("M1","#1f77b4")):
    x=dd[k]; u=x[(x.froot<=0)&(x.m==11)].groupby("yr").avln.sum(); ax[0].plot(u.index,u.values,c=c,label=k+" unrooted AVLN")
ax[0].set_xlabel("eq year"); ax[0].set_ylabel("g N m-2"); ax[0].set_title("a  stranded AVLN: mode 1 removes the pool"); ax[0].legend(fontsize=7)
for k,c,o in (("OFF","#d62728",-.2),("M1","#1f77b4",.2)):
    x=dd[k]; ly=x[(x.froot<=0)&(x.yr<45)].groupby(["yr","il"]).netnmin.sum(); ax[1].bar(np.arange(len(ly))+0*o,ly.values,color=c,alpha=.6) if False else None
    ly=x[(x.froot<=0)].groupby(["yr","il"]).netnmin.sum().reset_index(); ax[1].scatter(ly.yr,ly.netnmin,s=6,c=c,alpha=.6,label=k)
ax[1].set_xlabel("eq year"); ax[1].set_ylabel("yearly NETNMIN per unrooted layer (g N m-2)"); ax[1].set_title("b  NETNMIN per layer-year: OFF to -0.23, mode 1 within +-0.002"); ax[1].legend(fontsize=7); ax[1].set_yscale("symlog",linthresh=1e-3)
labs=["net min all","net min organic","ORGN slope x10","NINPUT-NLOST x10"]; ov=[A["OFF"]["netmin_all_AA_600_698"],A["OFF"]["netmin_org_AA_600_698"],10*A["OFF"]["dORGN_dt_600_699"],10*A["OFF"]["NIN_minus_NLOST_600_699"]]; mv=[A["M1"]["netmin_all_AA_600_698"],A["M1"]["netmin_org_AA_600_698"],10*A["M1"]["dORGN_dt_600_699"],10*A["M1"]["NIN_minus_NLOST_600_699"]]
xx=np.arange(4); ax[2].bar(xx-.2,ov,.38,color="#d62728",label="OFF"); ax[2].bar(xx+.2,mv,.38,color="#1f77b4",label="mode 1"); ax[2].set_xticks(xx); ax[2].set_xticklabels(labs,fontsize=7); ax[2].set_title("c  B6 eq y600-699 (g N m-2 yr-1)"); ax[2].legend(fontsize=7)
plt.tight_layout(); plt.savefig(O+"hg_t2_fig136_nimmob_thawshare_effect.png",dpi=130); plt.close()
print("ok")
