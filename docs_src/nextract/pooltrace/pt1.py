import netCDF4 as nc, numpy as np, os, sys
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
def L(site,v,st="eq",fr="yearly"):
    d=nc.Dataset(T+"N2_T_%s/output/%s_%s_%s.nc"%(site,v,fr,st)); a=np.ma.filled(d[v][:],np.nan).astype(float); a=a[...,0,0]; a[a<-1e30]=np.nan; return a
def arm(site):
    A=L(site,"AVLN"); NM=L(site,"NETNMIN"); O=L(site,"ORGN"); C=sum(L(site,v) for v in ("SOMRAWC","SOMA","SOMPR","SOMCR"))
    return A,NM,O,C
np.set_printoptions(linewidth=220,precision=3,suppress=True)
for s in sys.argv[1:]:
    A,NM,O,C=arm(s); nl=(O>0.01).sum(1); r=nc.Dataset(T+"N2_T_%s/output/restart-eq.nc"%s)
    g=lambda v: np.ma.filled(r[v][:].astype(float),np.nan).reshape(-1)
    print("==",s,"nl y0,10,50,300,999:",nl[[0,10,50,300,999]]); n=nl[-1]
    print(" DZ ",g("DZsoil")[:n]); print(" TYPE",g("TYPEsoil")[:n]); print(" rootfrac",g("rootfrac")[:n]); print(" ts(end eq)",g("TSsoil")[:n]); print(" liq",g("LIQsoil")[:n]); print(" ice",g("ICEsoil")[:n]); print(" frozenfrac",g("FROZENFRACsoil")[:n])
    sl=slice(950,1000)
    print(" AVLN y950-999",np.nanmean(A[sl],0)[:n]); print(" ORGN",np.nanmean(O[sl],0)[:n]); print(" C:N",(np.nanmean(C[sl],0)/np.nanmean(O[sl],0))[:n]); print(" NETNMIN/yr",np.nanmean(NM[sl],0)[:n])
