
import json, numpy as np, netCDF4 as nc
from pathlib import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=Path.home()/'tem-dev/recal_fixes_work/tests/runs5'; F=Path.home()/'tem-dev/recal_fixes_work/figs5'; F.mkdir(exist_ok=True)
CELLS=[0,41,34,78,79]; LAB={0:'x0 CMT71',41:'x41 CMT71',34:'x34 CMT20',78:'x78 CMT65',79:'x79 CMT3'}
def cmp(a,b):
    A=R/a/'output'; B=R/b/'output'
    fa={p.name for p in A.glob('*.nc')}; fb={p.name for p in B.glob('*.nc')}
    nd=0; nv=0; first=[]
    for f in sorted(fa&fb):
        da=nc.Dataset(A/f); db=nc.Dataset(B/f)
        for v in da.variables:
            if v=='total_runtime' or da[v].dtype.kind not in 'fiu': continue
            x=np.ma.filled(da[v][:].astype(float),np.nan); y=np.ma.filled(db[v][:].astype(float),np.nan); nv+=1
            if x.shape!=y.shape or not np.array_equal(x,y,equal_nan=True):
                nd+=1; first.append((f,v,float(np.nanmax(np.abs(x-y))) if x.shape==y.shape else 'shape'))
    return dict(pair=a+' vs '+b,files=len(fa&fb),only_a=sorted(fa-fb),only_b=sorted(fb-fa),vars=nv,n_diff=nd,first=first[:5])
def g(run,v,st):
    return np.ma.filled(nc.Dataset(R/run/'output'/f'{v}_monthly_{st}.nc')[v][:].astype(float),np.nan)[:,0,:]
def closure(run,st):
    gpp=g(run,'GPP',st); ny=gpp.shape[0]//12; reco=g(run,'RECO',st)
    Cst=sum(g(run,v,st) for v in ('SOC','VEGC','DEADC','DWDC')); Nst=sum(g(run,v,st) for v in ('VEGNTOT','ORGN','AVLN','DEADN','DWDN'))
    nin=g(run,'NINPUT',st); nl=g(run,'NLOST',st); cm=0; nm=0
    for x in CELLS:
        nee=(reco[:,x]-gpp[:,x]).reshape(ny,12).sum(1)
        rc=np.diff(Cst[11::12,x])+nee[1:]; rn=np.diff(Nst[11::12,x])-(nin[:,x].reshape(ny,12).sum(1)[1:]-nl[:,x].reshape(ny,12).sum(1)[1:])
        cm=max(cm,float(np.abs(rc).max())); nm=max(nm,float(np.abs(rn).max()))
    return cm,nm
out={'bit_identity':[cmp(a,b) for a,b in [('G0_pin_dc1','G1_new_dc1_off'),('G0_pin_dc1','G2_new_dc1_explicit_off'),('G3_pin_dc0','G4_new_dc0'),('H2_new_params_on_thick','H2_new_params_on_thick')]][:3]}
out['closure']={r:{st:closure(r,st) for st in ('eq','sp','tr')} for r in ('G1_new_dc1_off','H1_new_params_on','H2_new_params_on_thick','H3_new_thick_only')}
# end-of-tr pools
pools={}
for r in ('G1_new_dc1_off','H1_new_params_on','H2_new_params_on_thick','H3_new_thick_only'):
    pools[r]={v:[float(g(r,v,'tr')[-1,x]) for x in CELLS] for v in ('SOC','SHLWC','DEEPC','MINEC','ORGN','AVLN')}
out['pools']=pools
json.dump(out,open(R.parent/'results5.json','w'),indent=1)
for k in out['bit_identity']: print(json.dumps(k))
for r,v in out['closure'].items(): print(r,'max|C resid| %.2e max|N resid| %.2e'%(max(a for a,b in v.values()),max(b for a,b in v.values())))
for r,v in pools.items(): print(r,{k:[round(a,1) for a in vv] for k,vv in v.items()})
# fig: soil C by horizon + profile
fig,ax=plt.subplots(1,3,figsize=(15,4.3))
labs=[('G1_new_dc1_off','params off (hard-coded)'),('H1_new_params_on','params from CMT files'),('H2_new_params_on_thick','CMT params + xtopml 2.0 m, seed 3.0 m'),('H3_new_thick_only','hard-coded + xtopml 2.0 m, seed 3.0 m')]
xs=np.arange(5); w=0.2
for j,v in enumerate(('SHLWC','DEEPC','MINEC')):
    for i,(r,l) in enumerate(labs): ax[j].bar(xs+(i-1.5)*w,pools[r][v],w,label=l)
    ax[j].set_xticks(xs); ax[j].set_xticklabels([LAB[x] for x in CELLS],rotation=20,fontsize=8); ax[j].set_title(v+' end of tr (g C/m2)')
ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(F/'fig_item5_horizons.png',dpi=110)
fig,ax=plt.subplots(1,5,figsize=(16,4.5),sharey=True)
for k,x in enumerate(CELLS):
    for r,l in labs:
        d=nc.Dataset(R/r/'output/restart-tr.nc'); dz=np.ma.filled(d['DZsoil'][:,x],np.nan); c=sum(np.ma.filled(d[v][:,x],np.nan) for v in ('rawc','soma','sompr','somcr'))
        ok=(dz>0)&(dz<50)&(c>-1); z=np.cumsum(np.where(ok,dz,0))-np.where(ok,dz,0)/2
        ax[k].plot(np.where(ok,c/np.where(ok,dz,1),np.nan),z,marker='.',label=l)
    ax[k].set_title(LAB[x]); ax[k].set_xlabel('SOC g C/m3'); ax[k].set_xscale('symlog',linthresh=100)
ax[0].invert_yaxis(); ax[0].set_ylabel('depth m'); ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(F/'fig_item5_profile.png',dpi=110)
