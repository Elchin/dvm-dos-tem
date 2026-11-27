import netCDF4 as nc, numpy as np, glob, sys
for f in sys.argv[1:]:
    d=nc.Dataset(f,"r")
    g=lambda v: np.array(d.variables[v][:]).squeeze()
    names=d.variables.keys()
    raw,soma,sompr,somcr,orgn,avln,dz,typ=[g(v) for v in ("rawc","soma","sompr","somcr","orgn","avln","DZsoil","TYPEsoil")]
    ff=g("frootfrac") if "frootfrac" in names else None
    m=(dz>0)&(typ>=0)
    tot=raw+soma+sompr+somcr
    w=np.where(tot>0,(raw+soma)/np.where(tot>0,tot,1),0)
    org=m&(typ<=2)
    print(f); print(" layers",m.sum(),"organic",org.sum(), "ORGN tot %.0f org-layers %.0f"%(orgn[m].sum(),orgn[org].sum()))
    print(" LON (raw+soma share) all %.1f organic %.1f ; share raw %.3f soma %.3f sompr %.3f somcr %.3f (org layers)"%((orgn*w)[m].sum(),(orgn*w)[org].sum(),*(x[org].sum()/tot[org].sum() for x in (raw,soma,sompr,somcr))))
    print(" AVLN %.3f"%avln[m].sum())
    if ff is not None:
        ff=np.array(ff); print(" frootfrac shape",ff.shape)
        for p in range(min(7,ff.shape[0] if ff.ndim>1 else 0)):
            fr=ff[p][:len(orgn)] if ff.shape[0]<=10 else ff[:len(orgn),p]
            print("  pft",p,"root-weighted LON-ish %.1f"%np.nansum(fr[m[:len(fr)]]*(orgn*w)[:len(fr)][m[:len(fr)]]))
    d.close()
