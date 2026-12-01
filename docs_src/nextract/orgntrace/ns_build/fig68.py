import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
a=json.load(open("an68a.json")); b=json.load(open("an68b.json")); c=json.load(open("an68c.json")); g=json.load(open("an67g.json"))
# ---------------- fig 128: AVLN by depth ----------------
fig,ax=plt.subplots(1,2,figsize=(14,5.2),gridspec_kw=dict(width_ratios=[1.6,1]))
lab=[];L0=[];RS=[];UR=[]
for k in ["F1","B1","B5","B6","B7","B8"]:
    for st,nm in (("sp","sp"),("eq","eq end")):
        d=a[k][st]; lab.append(f"{k}\n{nm}"); L0.append(d["L0"]); RS.append(d["rooted_soil"]); UR.append(d["unrooted_soil"])
for k in ["B5","B6","B7","B8"]:
    d=a[k]["eq_14layer"]; lab.append(f"{k}\n14-lay\n{d['win'][0]}-{d['win'][1]-1}"); L0.append(d["L0"]); RS.append(d["rooted_soil"]); UR.append(d["unrooted_soil"])
x=np.arange(len(lab)); L0=np.array(L0);RS=np.array(RS);UR=np.array(UR)
ax[0].bar(x,L0,zorder=3,color="#7fb3d5",label="layer 0 (moss layer, N input port)")
ax[0].bar(x,RS,zorder=3,bottom=L0,color="#2e8b57",label="rooted soil layers (frootfrac > 0)")
ax[0].bar(x,UR,zorder=3,bottom=L0+RS,color="#c0392b",label="unrooted soil layers (stranded)")
ax[0].axhspan(0.336,0.624,zorder=0,color="gold",alpha=0.25,label="expert gate 0.336-0.624")
ax[0].axhline(0.48,color="k",ls="--",lw=1.2,label="pyddt target 0.48 (CMT06; whole-profile sum)")
ax[0].set_xticks(x); ax[0].set_xticklabels(lab,fontsize=7); ax[0].set_ylabel("AVLN, g N m-2 (mean of window)")
ax[0].set_title("pyddt AvailableNitrogenSum = sum over all layers (BgcData.cpp 520-529); split by where the N sits",fontsize=9)
ax[0].legend(fontsize=7,loc="upper left")
for i,(l,r,u) in enumerate(zip(L0,RS,UR)): ax[0].text(i,l+r+u+0.02,f"{l+r+u:.2f}",ha="center",fontsize=7)
ys=sorted(int(y) for y in c); Y=np.array(ys)
av=np.array([c[str(y)]["avln"] for y in ys]); 
ax[1].plot(Y,[c[str(y)]["total"] for y in ys],"k-o",ms=3,label="total")
ax[1].plot(Y,av[:,9]+av[:,10],"r-s",ms=3,label="layers 9+10 (the stranded layer, index moves 9 <-> 10)")
ax[1].plot(Y,av[:,1:9].sum(1),"g-^",ms=3,label="layers 1-8")
ax2=ax[1].twinx(); ax2.step(Y,[c[str(y)]["nl"] for y in ys],where="mid",color="gray",lw=1); ax2.set_ylabel("layers with ORGN (14 / 15)",color="gray"); ax2.set_ylim(13,16)
ax[1].set_xlabel("B6 eq year"); ax[1].set_ylabel("AVLN, g N m-2"); ax[1].legend(fontsize=7,loc="center right"); ax[1].set_title("B6 around the first 14->15 switch (y586): the pool follows its layer",fontsize=9)
plt.tight_layout(); plt.savefig("hg_t2_fig128_orgntrace_avln.png",dpi=130); plt.close()
# ---------------- fig 129: C:N ----------------
fig,ax=plt.subplots(1,2,figsize=(14,5.2),gridspec_kw=dict(width_ratios=[1.3,1]))
L=np.arange(1,10)
ax[0].axhspan(25,45,color="gold",alpha=0.12,label="working target band 25-45 (deep organic; target 36)")
ax[0].axhline(36,color="goldenrod",lw=1.2); ax[0].axhline(60,color="r",ls=":",lw=1.2,label="shallow fibric sanity limit <= 60")
ax[0].axhline(84.2,color="k",ls="--",lw=1,label="pr100 initial C:N, every layer = (3079+7703+175000)/2206 = 84.2")
for k,col in (("F1","#1f77b4"),("B1","#2ca02c"),("B6","#d62728")):
    key={"F1":"F1","B1":"B1","B6":"B6_post"}[k]; cn=np.array(g[key]["cn_layers"])[1:10]
    ax[0].plot(L,cn,"-o",color=col,label=f"{k} eq end (layers 1-9)")
ax[0].axvspan(0.5,3.5,color="#dddddd",alpha=0.3); ax[0].text(2,5,"shallow fibric (1-3)",ha="center",fontsize=8)
ax[0].axvspan(3.5,5.5,color="#bbbbee",alpha=0.3); ax[0].text(4.5,5,"deep humic (4-5)",ha="center",fontsize=8)
ax[0].text(7.5,5,"mineral (6+)",ha="center",fontsize=8)
ax[0].set_xlabel("layer index"); ax[0].set_ylabel("layer C:N (SOM C / ORGN)"); ax[0].set_ylim(0,115); ax[0].legend(fontsize=7,loc="upper right"); ax[0].set_title("ORGN initial C:N is uniform (84); eq drives deep layers to 52-65",fontsize=9)
names=["Shaver\nstanding litter\n(measured)","model fresh\nlitterfall C:N\nF1 / B1","model fresh\nlitterfall\nB5-B8","model raw-C pool\n(N pro rata)\nF1 / B1","model raw-C pool\nB5-B8","model layers 1-3\ntotal SOM\nF1","model layers 1-3\nB5-B8"]
vals=[41.7,np.mean([b["F1"]["cn_fresh_input"],b["B1"]["cn_fresh_input"]]),np.mean([b[k]["cn_fresh_input"] for k in ("B5","B6","B7","B8")]),
      np.mean([b["F1"]["cn_raw_prorata"],b["B1"]["cn_raw_prorata"]]),np.mean([b[k]["cn_raw_prorata"] for k in ("B5","B6","B7","B8")]),b["F1"]["cn_layers1_3_total"],np.mean([b[k]["cn_layers1_3_total"] for k in ("B5","B6","B7","B8")])]
cols=["k","#999","#999","#4a90d9","#4a90d9","#e08a2c","#e08a2c"]
ax[1].bar(range(7),vals,color=cols)
for i,v in enumerate(vals): ax[1].text(i,v+1,f"{v:.0f}",ha="center",fontsize=8)
ax[1].axhline(41.7,color="k",ls="--",lw=1); ax[1].set_xticks(range(7)); ax[1].set_xticklabels(names,fontsize=6.5); ax[1].set_ylabel("C:N"); ax[1].set_title("Litter-pool C:N: model vs Shaver 41.7 (sp 150-199 means)",fontsize=9)
plt.tight_layout(); plt.savefig("hg_t2_fig129_orgntrace_cn.png",dpi=130); plt.close()
print(vals)
