import json
exec(open("src/pooltrace/pt1.py").read().split("np.set_printoptions")[0])
import pandas as pd
np.set_printoptions(linewidth=220,precision=4,suppress=True)
out={}
# (a) per-layer table, nl = 15 windows (A y235-999, B6 y590-999, F1 y141-999): sum netnmin, dAVLN, dORGN, end AVLN, C:N
for lab,s,y0 in (("A","INITA_P1",235),("B6","GRID_B6",590),("F1","RBLD_F1",141)):
    A,NM,O,C=arm(s); nl=(O>0.01).sum(1); assert (nl[y0:]==15).all(), (lab,set(nl[y0:]))
    rows=[]
    for i in range(1,15):
        rows.append(dict(idx=i,AVLN_end=float(np.nanmean(A[950:1000,i])),ORGN=float(np.nanmean(O[950:1000,i])),CN=float(np.nanmean(C[950:1000,i])/np.nanmean(O[950:1000,i])),netnmin_per_yr=float(np.nanmean(NM[950:1000,i])),sum_netnmin=float(np.nansum(NM[y0+1:1000,i])),dAVLN=float(A[999,i]-A[y0,i]),dORGN=float(O[999,i]-O[y0,i])))
    out[lab]=rows; print("==",lab,"window y%d-999 (15 layers)"%y0); print(pd.DataFrame(rows).round(4).to_string(index=False))
# (b) B6 gross budget of the pool layer from the diag CSV
d=pd.read_csv("sites2/N2_T_DP1_R/output/diag_layer_nstate.csv"); d=d[d.il>0]
p=d[(d.z<=0.75)&(d.z+d.dz>0.75)].copy(); p["rhs"]=p.rh_raw+p.rh_soma+p.rh_sompr+p.rh_somcr; C=p.rawc+p.soma+p.sompr+p.somcr
pos=(p.term1_orgn_over_c-p.term2_micb_nimmob_decay)>=0
p["s"]=np.where(pos,p.orgn/C*p.nmincnsoil,C/p.orgn/p.nmincnsoil); k=p.thawshare>0
p["net_chk"]=np.where(k,(p.term1_orgn_over_c-p.term2_micb_nimmob_decay)*p.rhs*p.thawshare*p.s,0.0)
bad=(p.net_chk-p.netnmin).abs().sort_values(ascending=False).head(3); print(p.loc[bad.index,["yr","m","il","z","thawshare","netnmin","net_chk","s"]].to_string()); err=(p.net_chk-p.netnmin).abs(); print("rows thawshare>0: %d ; |err|>1e-4: %d ; of which netnmin==0: %d"%(k.sum(),(k&(err>1e-4)).sum(),(k&(err>1e-4)&(p.netnmin==0)).sum())); print("formula check: max|net_chk-netnmin| over rows with thawshare>0 = %.2e (max |netnmin| %.3f)"%((p.net_chk-p.netnmin)[k].abs().max(),p.netnmin.abs().max()))
k2=k&(p.netnmin!=0)&(err<1e-4)
p["gmin"]=np.where(k2,p.term1_orgn_over_c*p.rhs*p.thawshare*p.s,0.0); p["imm"]=np.where(k2,p.term2_micb_nimmob_decay*p.rhs*p.thawshare*p.s,0.0)
g=p.groupby("yr").agg(gross_min=("gmin","sum"),immob=("imm","sum"),net=("netnmin","sum"),nimmob_frac_sum=("nimmob","sum"),thaw_mo=("liq",lambda x:int((x>0).sum())),liq_max=("liq","max"),kn_max=("knmoist","max"),th_max=("thawshare","max"),avln=("avln","last"))
bl={}
for a,b,l in ((25,100,"y25-99"),(100,300,"y100-299"),(300,500,"y300-499"),(500,585,"y500-585"),(586,587,"y586"),(589,594,"y589-593")):
    x=g.loc[a:b-1]; bl[l]=dict(gross_min_per_yr=float(x.gross_min.mean()),immob_per_yr=float(x.immob.mean()),net_per_yr=float(x.net.mean()),thaw_months=float(x.thaw_mo.mean()),knmoist_max=float(x.kn_max.mean()),thawshare_max=float(x.th_max.mean()),sum_net=float(x.net.sum()))
print(pd.DataFrame(bl).T.round(5).to_string()); out["B6_gross"]=bl
p2=p[p.yr==100]; ms=p2[p2.liq>0]; print("y100 thawed months: avln",ms.avln.mean(),"liq",ms.liq.mean(),"knmoist",ms.knmoist.mean(),"term1",ms.term1_orgn_over_c.mean(),"micbnup*decay",(ms.term2_micb_nimmob_decay/ms.nimmob).mean())
# equilibrium AVLN* with term2=term1: n*=term1/(micbnup*decay) ; x=kn2*n*/(1-n*); AVLN*=x*liq/knmoist  (kn2 0.0042)
def eq(term1,mbd,liq,kn,kn2=0.0042): n=term1/mbd; return kn2*n/(1-n)*liq/kn
mbd=(ms.term2_micb_nimmob_decay/ms.nimmob).mean()
print("B6 y100 thaw-front equilibrium AVLN* = %.2f g (actual 0.36)"%eq(ms.term1_orgn_over_c.mean(),mbd,ms.liq.mean(),ms.knmoist.mean()))
f=p[p.yr==590]; print("B6 y590 (after split) months with liq:",f[f.liq>0][["m","liq","knmoist","thawshare"]].round(4).to_string(index=False))
A_term1=1/13.575; print("A end: term1 ORGN/C = %.4f ; n* = %.4f ; AVLN* at liq 3.06 kg/m2 and sws=liq/(0.2*1000*0.45)=%.4f -> knmoist %.2e : AVLN* = %.1f g (pool 3.7 and still growing)"%(A_term1,A_term1/mbd,3.06/90,(3.06/90)**3,eq(A_term1,mbd,3.06,(3.06/90)**3)))
json.dump(out,open("dataN2/pooltrace_pt3.json","w"),indent=1,default=float); g.to_csv("dataN2/pooltrace_B6_poollayer_gross.csv")
