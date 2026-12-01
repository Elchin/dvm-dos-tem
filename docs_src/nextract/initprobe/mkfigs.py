import json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
b=json.load(open("an69b.json")); c=json.load(open("an69c.json"))
# FIG 130 INITPROBE
fig,ax=plt.subplots(1,3,figsize=(15,4.4))
ys=sorted(int(k) for k in b["F1"]["cn_series"])
for arm,col in (("F1","#888"),("P1","#c0392b")):
    s=b[arm]["cn_series"]
    ax[0].plot(ys,[s[str(y)]["deep"] for y in ys],"-o",ms=3,color=col,label=arm+" deep")
    ax[0].plot(ys,[s[str(y)]["shallow"] for y in ys],"--s",ms=3,color=col,label=arm+" shallow")
ax[0].axhspan(25,45,color="g",alpha=.12,label="deep band 25-45"); ax[0].axhline(60,color="k",ls=":",lw=1,label="shallow <=60"); ax[0].axhline(36,color="b",ls=":",lw=1,label="target 36")
ax[0].set_xlabel("eq year"); ax[0].set_ylabel("layer C:N"); ax[0].set_title("Deep / shallow organic C:N over eq (initsoln 2206 -> 3500)"); ax[0].legend(fontsize=7)
lay=range(1,10)
for arm,col in (("F1","#888"),("P1","#c0392b")):
    ax[1].plot(lay,b[arm]["cn_eq_end"]["layers"],"-o",color=col,label=arm+" eq end"); ax[1].plot(lay,b[arm]["cn_eq_y0"]["layers"],":",color=col,label=arm+" eq start")
ax[1].axhspan(25,45,color="g",alpha=.12); ax[1].set_xlabel("layer index (1..9)"); ax[1].set_title("Per-layer C:N, start vs end of eq"); ax[1].legend(fontsize=7)
lab=["net min org\nAug-Aug","AVLN total","AVLN rooted\nsoil","AVLN L0\n(moss)"]
f=[c["F1"]["net_organic_aug_aug"],b["F1"]["avln_sp"]["total"],b["F1"]["avln_sp"]["rooted_soil"],b["F1"]["avln_sp"]["L0"]]
p=[c["P1"]["net_organic_aug_aug"],b["P1"]["avln_sp"]["total"],b["P1"]["avln_sp"]["rooted_soil"],b["P1"]["avln_sp"]["L0"]]
t=[0.42,0.48,np.nan,np.nan]; x=np.arange(4)
ax[2].bar(x-.27,f,.27,color="#888",label="F1"); ax[2].bar(x,p,.27,color="#c0392b",label="P1 (sp200)"); ax[2].bar(x+.27,t,.27,color="#2e7d32",label="target")
ax[2].set_xticks(x); ax[2].set_xticklabels(lab,fontsize=8); ax[2].set_ylabel("g N m-2 yr-1 / g N m-2"); ax[2].set_title("Net min and AVLN vs target"); ax[2].legend(fontsize=8)
plt.tight_layout(); plt.savefig("hg_t2_fig130_initprobe_cn_netmin.png",dpi=110); plt.close()
# FIG 131 DIAGP0
L=pd.read_csv("diag_L066.csv"); L["t"]=L.yr+L.m/12
fig,ax=plt.subplots(4,1,figsize=(13,9.5),sharex=True)
ax[0].plot(L.t,L.ice,color="c"); ax[0].set_ylabel("ice (kg m-2)"); ax[0].set_title("Layer at z=0.66 m (dz 0.2), monthly, B6 config pr100+eq45 (diag_layer_nstate)")
ax[1].plot(L.t,L.liq,color="b"); ax[1].set_ylabel("liq (kg m-2)")
ax[2].semilogy(L.t,L.knmoist,color="m"); ax[2].set_ylabel("knmoist")
ax2=ax[3]; ax2.plot(L.t,L.avln,color="k",label="AVLN"); ax2.set_ylabel("AVLN (g N m-2)")
a3=ax2.twinx(); a3.plot(L.t,L.nimmob,color="r",lw=1,label="NIMMOB"); a3.plot(L.t,L.netnmin,color="g",lw=1,label="NETNMIN"); a3.set_ylabel("g N m-2 mo-1")
a3.legend(loc="upper left",fontsize=8); ax2.legend(loc="upper right",fontsize=8)
ns=pd.read_csv("diag_numsl.csv")
for a in ax:
    for _,r in ns[ns.numsl!=19].iterrows(): a.axvspan(r.yr,r.yr+1,color="orange",alpha=.2)
    for y in (6,12,15,27,32,38): a.axvline(y+7.5/12,color="r",ls=":",lw=.8)
ax[3].set_xlabel("eq year (orange = 21-layer discretisation, y36-38; red dotted = thaw pulses)"); plt.tight_layout(); plt.savefig("hg_t2_fig131_diag_thawpulse.png",dpi=110); plt.close()
