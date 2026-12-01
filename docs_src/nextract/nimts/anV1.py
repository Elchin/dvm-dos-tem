import pandas as pd, numpy as np, json, netCDF4 as nc
S={"OFF":"DP1_R","M1":"NT_V1"}; R={}; 
def yr(s,v):
    d=nc.Dataset("sites2/N2_T_%s/output/%s_yearly_eq.nc"%(s,v)); a=np.ma.filled(d[v][:],np.nan).astype(float); a=a.reshape(a.shape[0],-1); return np.nansum(np.where(np.abs(a)<1e20,a,0),1)
for k,s in S.items():
    d=pd.read_csv("sites2/N2_T_%s/output/diag_layer_nstate.csv"%s); d=d[d.il>0]
    nl=d.groupby("yr").numsl.first(); ch=[int(y) for y in nl.index[1:] if nl[y]!=nl[y-1]]
    u=d[d.froot<=0]; ly=u.groupby(["yr","il"]).agg(nm=("netnmin","sum"),ni=("nimmob","sum")).reset_index(); yu=ly.groupby("yr").agg(nm=("nm","sum"),ni=("ni","sum"))
    av=u[u.m==11].groupby("yr").avln.sum(); avr=d[(d.froot>0)&(d.m==11)].groupby("yr").avln.sum()
    tot=d.groupby("yr").netnmin.sum(); org=d[d.type<=2].groupby("yr").netnmin.sum()
    # Aug-Aug: months index m 0..11 = Jan..Dec ; year Y Aug (m=7) .. Y+1 Jul
    d["ay"]=np.where(d.m>=7,d.yr,d.yr-1); aa=d.groupby("ay").netnmin.sum(); aao=d[d.type<=2].groupby("ay").netnmin.sum()
    O=yr(s,"ORGN"); A=yr(s,"AVLN"); NI=yr(s,"NINPUT"); NL=yr(s,"NLOST"); G=yr(s,"GPP"); NP=yr(s,"NPP")
    sl=lambda x,a,b: float(np.polyfit(np.arange(a,b),x[a:b],1)[0])
    pul=ly[ly.nm<-0.01]; pos=ly[ly.nm>0.01]
    R[k]=dict(numsl_changes=ch, last_switch=ch[-1] if ch else -1,
      unr_avln={int(y):float(av[y]) for y in (5,10,20,50,100,200,300,400,500,585,586,590,600,650,699)}, rooted_avln_mean_600_699=float(avr.loc[600:699].mean()),
      unr_avln_mean_0_44=float(av.loc[0:44].mean()), unr_avln_mean_600_699=float(av.loc[600:699].mean()),
      neg_pulse_layeryears=int(len(pul)), pos_pulse_layeryears=int(len(pos)), neg_pulse_years=sorted(pul.yr.unique().tolist())[:40], n_neg_pulse_years=int(pul.yr.nunique()), min_layer_nm=float(ly.nm.min()), max_layer_nm=float(ly.nm.max()),
      unr_nm_sum_0_699=float(yu.nm.sum()), unr_nm_sum_0_44=float(yu.nm.loc[0:44].sum()),
      netmin_all_cal_mean_600_699=float(tot.loc[600:699].mean()), netmin_org_cal_mean_600_699=float(org.loc[600:699].mean()), netmin_all_AA_600_698=float(aa.loc[600:698].mean()), netmin_org_AA_600_698=float(aao.loc[600:698].mean()),
      netmin_all_cal_0_44=float(tot.loc[0:44].mean()), netmin_all_cal_mean_0_699=float(tot.mean()),
      ORGN_y0=float(O[0]),ORGN_y699=float(O[699]),dORGN_dt_600_699=sl(O,600,700), dORGN_dt_300_699=sl(O,300,700), dORGN_dt_0_99=sl(O,0,100), AVLN_y699=float(A[699]), NIN_minus_NLOST_600_699=float((NI-NL)[600:700].mean()),
      GPP_600_699=float(G[600:700].mean()), NPP_600_699=float(NP[600:700].mean()), GPP_0_44=float(G[0:45].mean()))
    print(k,json.dumps({a:(round(b,4) if isinstance(b,float) else b) for a,b in R[k].items() if a not in ("unr_avln","neg_pulse_years")}),"\n  unr_avln",{a:round(b,3) for a,b in R[k]["unr_avln"].items()},"\n  neg_pulse_years",R[k]["neg_pulse_years"][:30])
json.dump(R,open("dataN2/anV1.json","w"),indent=1,default=float)
