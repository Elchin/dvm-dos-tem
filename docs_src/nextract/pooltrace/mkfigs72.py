import json, os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
exec(open(os.path.expanduser("~/tem-dev/hg_t2/src/pooltrace/pt1.py")).read().split("np.set_printoptions")[0])
H=os.path.expanduser("~/tem-dev/hg_t2/"); O_=H+"figs72/"; os.makedirs(O_,exist_ok=True)
pi=lambda n:{13:8,14:9,15:10}[int(n)]
def pool(s):
    A,NM,O,C=arm(s); nl=(O>0.01).sum(1); return np.array([A[y,pi(nl[y])] for y in range(1000)]),nl,A,NM,O,C
# fig137
P={}
for lab,s,c in (("A (7600)","INITA_P1","#d62728"),("P1 (3500)","INIT_P1","#1f77b4"),("B6","GRID_B6","#2ca02c"),("F1 (2206)","RBLD_F1","#888")): P[lab]=(pool(s),c)
f,ax=plt.subplots(1,3,figsize=(16,4.5))
for lab,((pa,nl,*_),c) in P.items():
    ax[0].plot(pa,c=c,label=lab)
    for y in np.flatnonzero(np.diff(nl)!=0)[1:]+1: ax[0].plot([y],[pa[y]],"v",c=c,ms=5)
ax[0].set_xlabel("eq year"); ax[0].set_ylabel("AVLN of the 0.7-0.9 m layer (g N m-2)"); ax[0].set_title("a  one layer, same build and drain (v = 14<->15 switch)"); ax[0].legend(fontsize=7)
(pa,nl,A,NM,O,C),_=P["A (7600)"]; (pb,nlb,Ab,NMb,Ob,Cb),_=P["B6"]
x=np.arange(1,13); w=.38
ax[1].bar(x-w/2,np.nanmean(A[950:1000],0)[1:13]+1e-4,w,color="#d62728",label="A  AVLN"); ax[1].bar(x+w/2,np.nanmean(Ab[950:1000],0)[1:13]+1e-4,w,color="#2ca02c",label="B6 AVLN"); ax[1].set_yscale("log")
cn=np.nanmean(C[950:1000],0)/np.nanmean(O[950:1000],0)
for i in range(1,13): ax[1].text(i-w/2,3.8,"%.0f"%cn[i],fontsize=6,ha="center",color="#d62728")
ax[1].set_xticks(x); ax[1].set_xlabel("layer index (15-layer state; 10 = 0.72-0.92 m); numbers: C:N of A"); ax[1].set_ylabel("AVLN eq y950-999 (g N m-2)"); ax[1].set_title("b  the stock is one layer"); ax[1].legend(fontsize=7)
R=json.load(open(H+"dataN2/pooltrace_pt2.json")); xs=[];ys=[];cs=[]
for lab,c in (("A","#d62728"),("P1","#1f77b4"),("B6","#2ca02c"),("F1","#888")):
    for w_ in R[lab]["closure_windows"]: xs.append(w_["sum_netnmin"]); ys.append(w_["dAVLN"]); cs.append(c)
ax[2].scatter(xs,ys,c=cs,s=40); m=max(xs+ys)*1.05; ax[2].plot([-0.2,m],[-0.2,m],"k:"); ax[2].set_xlabel("sum of the layer NETNMIN over the window (g N m-2)"); ax[2].set_ylabel("change of the layer AVLN (g N m-2)"); ax[2].set_title("c  per-layer budget closes to 1e-6 g N")
plt.tight_layout(); plt.savefig(O_+"hg_t2_fig137_pooltrace_one_layer_no_sink.png",dpi=130); plt.close()
# fig138
pm,nlm,Am,NMm,Om,Cm=pool("INITM_P1"); pa,nla,Aa,NMa,Oa,Ca=pool("INITA_P1")
b69=json.load(open(H+"dataN2/an69b.json")); b71=json.load(open(H+"dataN2/an71b.json")); b72=json.load(open(H+"dataN2/an72b.json")); c69=json.load(open(H+"dataN2/an69c.json")); c71=json.load(open(H+"dataN2/an71c.json")); c72=json.load(open(H+"dataN2/an72c.json"))
f,ax=plt.subplots(1,4,figsize=(18,4.3))
ax[0].plot(pa,c="#d62728",label="INITA"); ax[0].plot(pm,c="#1f77b4",label="INITA + mode 1"); ax[0].set_xlabel("eq year"); ax[0].set_ylabel("AVLN 0.7-0.9 m layer (g N m-2)"); ax[0].set_title("a  mode 1 prevents the pool"); ax[0].legend(fontsize=7)
x=np.arange(1,11); ax[1].bar(x-.2,np.nanmean(NMa[950:1000],0)[1:11],.4,color="#d62728",label="INITA"); ax[1].bar(x+.2,np.nanmean(NMm[950:1000],0)[1:11],.4,color="#1f77b4",label="+ mode 1"); ax[1].set_xticks(x); ax[1].set_xlabel("layer index"); ax[1].set_ylabel("NETNMIN eq y950-999 (g N m-2 yr-1)"); ax[1].set_title("b  but net min falls in every shoulder-season layer"); ax[1].legend(fontsize=7)
arms=[("F1",b69["F1"],c69["F1"]),("A",b71["A1"],c71["A1"]),("A+M1",b72["M1"],c72["M1"])]; xx=np.arange(3)
bot=np.zeros(3)
for key,lab,col in (("L0","moss layer 0","#1f77b4"),("rooted_soil","rooted soil","#ff7f0e"),("unrooted","unrooted","#2ca02c")):
    v=np.array([b["avln_sp"][key] for _,b,_ in arms]); ax[2].bar(xx,v,.5,bottom=bot,label=lab,color=col); bot+=v
ax[2].axhspan(0.34,0.62,color="g",alpha=.1); ax[2].set_xticks(xx); ax[2].set_xticklabels([a for a,_,_ in arms]); ax[2].set_ylabel("AVLN sp (g N m-2)"); ax[2].set_title("c  3-part AVLN (band 0.34-0.62)"); ax[2].legend(fontsize=7)
ax[3].bar(xx-.27,[c["net_aug_aug"] for _,_,c in arms],.25,label="net min",color="#2ca02c"); ax[3].bar(xx,[c["net_organic_aug_aug"] for _,_,c in arms],.25,label="organic",color="#9467bd"); ax[3].bar(xx+.27,[c["eq"]["dORGN_dt"] for _,_,c in arms],.25,label="ORGN slope eq",color="#ff7f0e")
ax[3].axhline(0.3,c="k",ls=":",lw=1); ax[3].set_xticks(xx); ax[3].set_xticklabels([a for a,_,_ in arms]); ax[3].set_ylabel("g N m-2 yr-1"); ax[3].set_title("d  net min below 0.3 again, slope back to F1"); ax[3].legend(fontsize=7)
plt.tight_layout(); plt.savefig(O_+"hg_t2_fig138_inita_plus_mode1.png",dpi=130); plt.close(); print("ok")
