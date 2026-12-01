import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P=pd.read_csv("pulse_series.csv",index_col=0); L=pd.read_csv("diag_L066.csv")
pulse=[6,12,15,27,32,38]
# FIG 132: thaw depth plausibility
fig,ax=plt.subplots(1,2,figsize=(13,4.6),gridspec_kw={"width_ratios":[1.4,1]})
a=ax[0]; a.axhspan(0.50,0.70,color="orange",alpha=.18,label="observed transition zone 50-70 cm (Imnavait WS)")
a.axhspan(0.563-0.057,0.563+0.057,color="g",alpha=.3,label="obs mean Aug thaw 56.3 +/- 5.7 cm (Imnavait WS 2003-18)")
a.axhline(0.70,color="k",ls=":",lw=1)
a.plot(P.index,P.depth,"-o",ms=3,color="#555",label="model thaw-depth proxy (eq, B6 config, monthly max)")
a.plot(pulse,P.depth.loc[pulse],"o",color="r",ms=7,label="thaw-pulse years (layer 0.66-0.86 m reached)")
a.axhline(0.66,color="b",ls="--",lw=.8); a.text(0.5,0.665,"top of the layer holding the stranded AVLN pool (0.66 m)",fontsize=7,color="b")
a.set_ylim(0.90,0.46); a.set_xlabel("eq year"); a.set_ylabel("depth (m)"); a.set_title("Thaw depth: model vs observed wet sedge"); a.legend(fontsize=7,loc="lower left")
b=ax[1]
for y,c,lab in ((20,"#1f77b4","y20 (no pulse)"),(15,"#d62728","y15 (pulse)")):
    pass
# profile from diag for yr 20 and 15, Aug (m=8)
d=pd.read_csv("diag_prof.csv")
for y,c,lab,off in ((20,"#1f77b4","y20 (no pulse)",-0.012),(15,"#d62728","y15 (pulse)",0.012)):
    g=d[(d.yr==y)&(d.z<1.3)].sort_values("z"); b.barh(g.z+g.dz/2+off,g.liq/(g.liq+g.ice),height=g.dz*0.4,color=c,label=lab+": liquid fraction, Aug",alpha=.85)
b.axhline(0.66,color="b",ls="--",lw=.8); b.axhline(0.86,color="b",ls="--",lw=.8); b.set_ylim(1.5,0); b.set_xlabel("liquid / (liquid + ice), Aug"); b.set_ylabel("depth (m)"); b.set_title("Layer 0.66-0.86 m: frozen in y20, half thawed in y15"); b.legend(fontsize=7)
plt.tight_layout(); plt.savefig("hg_t2_fig132_thawdepth_check.png",dpi=110); plt.close()
# FIG 133: knmoist response + pulse N budget
fig,ax=plt.subplots(1,3,figsize=(15,4.4))
a=ax[0]; s=np.linspace(0.02,1,200); poro=0.428; kn2=0.0042
for av,ls in ((0.03,"-"),(0.01,"--")):
    liq=s*poro*200; x=av*s**3/liq; a.semilogy(s,x/(kn2+x),ls,color="r",label=f"nimmob fraction, AVLN {av}")
a.semilogy(s,s**3,color="m",label="knmoist = sws^3 (getKnsoilmoist)")
Lp=L[L.avln>0]; a.semilogy(Lp.sws,Lp.nimmob.clip(lower=1e-5)*0+Lp.knmoist,".",color="m",alpha=.35,ms=4)
a.axvline(0.05,color="c",lw=.8); a.text(0.06,2e-5,"frozen: unfrozen water only\n(sws 0.05, knmoist 1.3e-4)",fontsize=7,color="c")
a.axvline(1.0,color="k",lw=.8); a.text(0.55,4e-3,"thawed layers: sws 1",fontsize=7)
a.set_xlabel("sws = VolLiq / porosity"); a.set_ylabel("factor"); a.set_title("Moisture function: cubic, no optimum, no saturation"); a.legend(fontsize=7,loc="lower right"); a.set_ylim(1e-5,1.5)
b=ax[1]; c=["#d62728" if y in pulse else "#777" for y in P.index]
b.bar(P.index,P.net_unrooted,color=c); b.axhline(0.112,color="k",ls=":"); b.text(1,0.1,"+0.112 g N/yr (ORGN slope, 1000-yr runs)",fontsize=7)
b.set_xlabel("eq year (red = thaw pulse)"); b.set_ylabel("NETNMIN, unrooted layers (g N m-2 yr-1)"); b.set_ylim(-0.03,0.13); b.set_title("Net N exchange of all unrooted layers")
c2=ax[2]; c2.plot(P.index,P.avln_unrooted,color="k",label="AVLN, unrooted layers (Dec)"); 
for y in pulse: c2.axvline(y,color="r",ls=":",lw=.8)
c2.set_xlabel("eq year (dotted = thaw pulse)"); c2.set_ylabel("g N m-2"); c2.set_title("Stranded AVLN (all unrooted layers): 0.006-0.046"); c2.legend(fontsize=8)
plt.tight_layout(); plt.savefig("hg_t2_fig133_knmoist_pulse_budget.png",dpi=110); plt.close()
