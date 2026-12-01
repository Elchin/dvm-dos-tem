import pandas as pd, numpy as np
d=pd.read_csv("/home/ejafarov/tem-dev/hg_t2/sites2/N2_T_DP1_R/output/diag_layer_nstate.csv"); d=d[(d.il>0)&(d.yr>=100)&(d.yr<500)]
print(d.groupby("il")[["z","dz"]].first().T.round(3).to_string())
kn2=None
d["rhs"]=d.rh_raw+d.rh_soma+d.rh_sompr+d.rh_somcr
# partial-thaw proxy f = liq/(liq+ice) when both >0 and ts within +-0.5C
d["f"]=d.liq/(d.liq+d.ice)
part=(d.liq>0)&(d.ice>0)
print("rows partly thawed (proxy):",part.mean().round(3))
# nimmob = x/(kn2+x), x=avln*ksoil/liq -> recover kn2 from rows with nimmob>0
r=d[(d.nimmob>0)&(d.knmoist>0)&(d.avln>0)&(d.liq>0)]
x=r.avln*r.knmoist/r.liq; kn2s=(x/r.nimmob - x); print("kn2 recovered median",kn2s.median(), kn2s.std())
kn2=kn2s.median()
def nim(av,k,liq): 
    x=np.where((av>0)&(liq>0),av*k/np.where(liq>0,liq,1),0.0); return x/(kn2+x)
res=[]
for il,g in d.groupby("il"):
    p=g[(g.liq>0)&(g.ice>0)&(g.knmoist>0)].copy()
    if len(p)==0: continue
    s=np.minimum(1.0,p.sws/p.f); k1=s**3
    p["nim1"]=nim(p.avln.values,k1.values,p.liq.values)
    nup_decay=p.term2_micb_nimmob_decay/p.nimmob.replace(0,np.nan)
    # netnmin = (term1 - nup*decay*nimmob)*rh*[term1*tcn] ; term2 = nup*decay*nimmob
    tcn=p.nmincnsoil
    def net(nm):
        t2=nup_decay*nm; v=(p.term1_orgn_over_c-t2)*p.rhs*p.thawshare  # thawshare gating, as thawfrac_decomp 1
        return np.where(v>=0, v*p.term1_orgn_over_c*tcn, v/p.term1_orgn_over_c/tcn)
    n0=net(p.nimmob); n1=net(p.nim1)
    res.append(dict(il=il,z=g.z.iloc[0],n_rows=len(p)/400,ratio_k=float((k1/p.knmoist).median()),nimmob0=p.nimmob.mean(),nimmob1=p.nim1.mean(),
      net_recomp_mode0=np.nansum(n0)/400,net_logged=p.netnmin.sum()/400,net_cf_mode1=np.nansum(n1)/400))
print(pd.DataFrame(res).round(4).to_string(index=False))
