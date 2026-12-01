import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
j=json.load(open("/workspace/hg/nloss/data/fg73.json"))
dz=np.array(j["dz"]); z=np.concatenate([[0],np.cumsum(dz)[:-1]]); n=12
prof=np.array([30,50,10,5,5,0,0,0,0,0])/100.; cum=np.concatenate([[0],np.cumsum(prof)]); moss=0.01
cf=lambda t: np.interp(max(t,0),np.arange(11)*0.1,cum)
yy=np.arange(1,n); fr=np.array([cf(z[i]+dz[i]-moss)-cf(z[i]-moss) for i in yy])
lab=["L%d  %.2f-%.2f m"%(i,z[i],z[i]+dz[i]) for i in yy]
col={"F1":"#888","A":"#d62728","M1":"#1f77b4"}; nm={"F1":"F1","A":"INITA","M1":"INITA + mode 1"}
f,ax=plt.subplots(1,3,figsize=(16,5.8),sharey=True)
def shade(a):
    a.axhspan(0.5,7.5,color="#2ca02c",alpha=.07); a.axhspan(7.5,11.5,color="#d62728",alpha=.06)
a=ax[0]; shade(a); a.barh(yy,fr,0.6,color="#2ca02c"); a.set_xlabel("fine-root fraction of the layer (sum over layers = 1)")
for i,v in zip(yy,fr): a.text(v+0.005,i,"%.2f"%v if v>0 else "0",fontsize=7,va="center")
a.axhline(7.5,c="#2ca02c",ls="--"); a.text(0.34,7.4,"CMT06 root profile ends\nat 0.5 m below the moss",fontsize=7,color="#2ca02c",va="bottom",ha="right")
a.plot([0.0],[10],"v",c="#1f77b4"); a.annotate("thaw front sits in L10 (partly thawed;\nmax thaw 0.68-0.88 m in pulse years, sec. 70)\nL8-L9 thawed in late summer, no roots",xy=(0.0,10),xytext=(0.04,10.4),fontsize=7,color="#1f77b4",va="center",arrowprops=dict(arrowstyle="-",color="#1f77b4"))
a.set_xlim(0,0.36); a.set_yticks(yy); a.set_yticklabels(lab,fontsize=7); a.set_ylim(11.6,0.4); a.set_title("a  roots end above the thaw front (INITA 15-layer state)",fontsize=9)
b=ax[1]; shade(b)
for k,o in (("F1",-.27),("A",0),("M1",.27)): b.barh(yy+o,np.maximum(np.array(j["avln_"+k][1:n]),1e-4),0.26,color=col[k],label=nm[k])
b.set_xscale("log"); b.set_xlabel("AVLN eq y950-999 (g N m-2, log)"); b.set_title("b  L10 holds 3.45 g in INITA; mode 1 leaves 0.002",fontsize=9); b.legend(fontsize=7,loc="lower right")
c=ax[2]; shade(c)
for k,o in (("F1",-.27),("A",0),("M1",.27)): c.barh(yy+o,np.array(j["nm_"+k][1:n]),0.26,color=col[k],label=nm[k])
c.text(0.03,9.6,"unrooted layers: net min ~0.01 g\n(PLANU would apply mode 1 only here)",fontsize=7,va="center",color="#a00")
c.text(0.06,7.0,"layers 1-7 (rooted):\nINITA 0.40, + mode 1 0.25,\nF1 0.19 g N m-2 yr-1",fontsize=7,va="center")
c.set_xlabel("NETNMIN eq y950-999 (g N m-2 yr-1)"); c.set_title("c  mode 1 lowers net min where roots are",fontsize=9); c.legend(fontsize=7,loc="lower right")
plt.tight_layout(); plt.savefig("/workspace/hg/nloss/figs/hg_t2_fig139_layers_roots_thawfront_mode1.png",dpi=130); print("ok")
