import netCDF4 as nc, numpy as np, os
T=os.path.expanduser("~/tem-dev/hg_t2/sites2/")
def store(f):
    r=nc.Dataset(f); s={}
    for v in ("orgn","avln","strn","labn","deadn","wdebrisn"):
        a=np.ma.filled(r[v][:].astype(float),np.nan); a[(a<-1e30)|(a>1e30)]=np.nan; s[v]=np.nansum(a)
    return s
def Y(site,v):
    d=nc.Dataset(T+"N2_T_%s/output/%s_yearly_eq.nc"%(site,v)); a=np.ma.filled(d[v][:],np.nan).astype(float); a[a<-1e30]=np.nan; return np.nansum(a.reshape(a.shape[0],-1),axis=1)
for s in ("RBLD_F1","INITA_P1","INITM_P1"):
    try:
        a=store(T+"N2_T_%s/output/restart-pr.nc"%s); b=store(T+"N2_T_%s/output/restart-eq.nc"%s)
    except Exception as e: print(s,"err",e); continue
    dN=sum(b.values())-sum(a.values()); ni=Y(s,"NINPUT"); nl=Y(s,"NLOST")
    fl=(ni-nl).sum()
    print(s,"double restart dN_store(eq 1000y) = %.6f ; sum(NINPUT-NLOST) float32 yearly = %.6f ; diff = %.2e g N over 1000 yr (%.1e per yr); components dORGN %.4f dAVLN %.5f dveg %.4f"%(dN,fl,dN-fl,(dN-fl)/1000,b['orgn']-a['orgn'],b['avln']-a['avln'],sum(b[k]-a[k] for k in ('strn','labn','deadn','wdebrisn'))))
