
import json, numpy as np, netCDF4 as nc
from pathlib import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=Path.home()/'tem-dev/recal_fixes_work/tests/runs'; F=Path.home()/'tem-dev/recal_fixes_work/figs'; F.mkdir(exist_ok=True)
CELLS=[0,41,34,78,79]; LAB={0:'x0 CMT71',41:'x41 CMT71',34:'x34 CMT20',78:'x78 CMT65',79:'x79 CMT3'}
def g(run,v,st,f='monthly'):
    p=R/run/'output'/f'{v}_{f}_{st}.nc'
    a=np.ma.filled(nc.Dataset(p)[v][:].astype(float),np.nan)
    return a[:,0,:]  # (time, x)
def closure(run,st):
    out={}
    gpp=g(run,'GPP',st); nm=gpp.shape[0]; ny=nm//12
    reco=g(run,'RECO',st)
    Cst=sum(g(run,v,st) for v in ('SOC','VEGC','DEADC','DWDC'))
    Nst=sum(g(run,v,st) for v in ('VEGNTOT','ORGN','AVLN','DEADN','DWDN'))
    nin=g(run,'NINPUT',st); nl=g(run,'NLOST',st)
    for x in CELLS:
        cs=Cst[11::12,x]; ns=Nst[11::12,x]
        nee=(reco[:,x]-gpp[:,x]).reshape(ny,12).sum(1)
        rc=np.diff(cs)+nee[1:]
        rn=np.diff(ns)-(nin[:,x].reshape(ny,12).sum(1)[1:]-nl[:,x].reshape(ny,12).sum(1)[1:])
        out[x]=dict(C_resid_max=float(np.abs(rc).max()),C_resid_mean=float(rc.mean()),N_resid_max=float(np.abs(rn).max()),N_resid_mean=float(rn.mean()))
    return out
def means(run,st,last=10):
    r={}
    for v in ('GPP','EET','TRANSPIRATION','NLOST','NLOSTBR'):
        a=g(run,v,st); ny=a.shape[0]//12; y=a.reshape(ny,12,-1).sum(1)[-last:]
        r[v]={x:float(y[:,x].mean()) for x in CELLS}
    for v in ('AVLN','VEGC','SOC'):
        a=g(run,v,st); r[v]={x:float(a[-1,x]) for x in CELLS}
    return r
runs=['A_old_def','B_new_def','C_rev_def','C_new_tranleg','D_new_brx','D2_new_brx_dc0_cmt','E_new_both','A_old_sci','B_new_sci']
res={}
for run in runs:
    res[run]=dict(means_tr=means(run,'tr'),closure={st:closure(run,st) for st in ('eq','sp','tr')})
json.dump(res,open(Path.home()/'tem-dev/recal_fixes_work/tests/results.json','w'),indent=1)
# compact print
for run in runs:
    m=res[run]['means_tr']; c=res[run]['closure']
    cm=max(c[s][x]['C_resid_max'] for s in c for x in CELLS); nmx=max(c[s][x]['N_resid_max'] for s in c for x in CELLS)
    print(run,'| GPP',[round(m['GPP'][x]) for x in CELLS],'| EET',[round(m['EET'][x]) for x in CELLS],'| AVLN',[round(m['AVLN'][x],1) for x in CELLS],'| NLOST',[round(m['NLOST'][x],3) for x in CELLS],'| NLOSTBR',[round(m['NLOSTBR'][x],3) for x in CELLS],'| maxC %.2e maxN %.2e'%(cm,nmx))
# fig1: EET and GPP tr-mean bars
fig,ax=plt.subplots(1,2,figsize=(11,4))
w=0.25; xs=np.arange(len(CELLS))
for i,(run,lab) in enumerate([('B_new_def','switches off (= d72bf3c4)'),('C_new_tranleg','tran_fpc_legacy 1'),('C_rev_def','diag revert build')]):
    for j,v in enumerate(('EET','GPP')):
        ax[j].bar(xs+(i-1)*w,[res[run]['means_tr'][v][x] for x in CELLS],w,label=lab)
for j,(v,u) in enumerate((('EET','mm/yr'),('GPP','g C/m2/yr'))):
    ax[j].set_xticks(xs); ax[j].set_xticklabels([LAB[x] for x in CELLS],rotation=20,fontsize=8); ax[j].set_ylabel(f'{v} {u}, last 10 tr yrs'); ax[j].set_title(v)
ax[0].legend(fontsize=8); fig.suptitle('tran_fpc_legacy: batch_13 test cells, -p10 -e30 -s10 -t20, default config'); fig.tight_layout(); fig.savefig(F/'fig1_tran_fpc_legacy_EET_GPP.png',dpi=110)
# fig2: total AVLN and cumulative NLOSTBR time series over eq+sp+tr
fig,ax=plt.subplots(2,5,figsize=(16,6),sharex=True)
for k,x in enumerate(CELLS):
    for run,lab in [('B_new_def','off'),('D_new_brx','exit k=0.1/yr'),('D2_new_brx_dc0_cmt','exit, deep_carbon 0, CMT65 k=0.5')]:
        av=np.concatenate([g(run,'AVLN',s)[:,x] for s in ('eq','sp','tr')])
        nb=np.concatenate([g(run,'NLOSTBR',s)[:,x] for s in ('eq','sp','tr')])
        t=np.arange(len(av))/12.
        ax[0,k].plot(t,av,label=lab); ax[1,k].plot(t,np.cumsum(nb),label=lab)
    ax[0,k].set_title(LAB[x]); ax[1,k].set_xlabel('years from eq start (eq30+sp10+tr20)')
ax[0,0].set_ylabel('AVLN g N/m2'); ax[1,0].set_ylabel('cumulative NLOSTBR g N/m2'); ax[0,0].legend(fontsize=7)
fig.tight_layout(); fig.savefig(F/'fig2_belowroot_exit_AVLN.png',dpi=110)
# fig3: AVLN profile end of tr from restart files
fig,ax=plt.subplots(1,5,figsize=(16,4.5),sharey=True)
for k,x in enumerate(CELLS):
    for run,lab in [('B_new_def','off'),('D_new_brx','exit k=0.1/yr')]:
        d=nc.Dataset(R/run/'output/restart-tr.nc')
        dz=np.ma.filled(d['DZsoil'][0,x].astype(float),np.nan)
        av=np.ma.filled(d['avln'][0,x].astype(float),np.nan)
        if dz is None or av is None: continue
        ok=(dz>0)&(dz<50); z=np.cumsum(np.where(ok,dz,0))-np.where(ok,dz,0)/2
        ax[k].plot(np.where(ok,av/np.where(ok,dz,1),np.nan),z,marker='.',label=lab)
    ax[k].set_title(LAB[x]); ax[k].set_xlabel('AVLN g N/m3'); ax[k].set_xscale('symlog',linthresh=0.1); ax[k].set_ylim(5.5,0)
ax[0].set_ylabel('depth m'); ax[0].legend(fontsize=8)
fig.tight_layout(); fig.savefig(F/'fig3_AVLN_profile_end_tr.png',dpi=110)
