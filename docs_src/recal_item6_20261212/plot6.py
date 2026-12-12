
import json, numpy as np, netCDF4 as nc
from pathlib import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=Path.home(); R=H/'tem-dev/recal_fixes_work/item6_runs'; F=H/'tem-dev/recal_fixes_20261212/docs_src/recal_item6_20261212'; F.mkdir(exist_ok=True)
res=json.load(open(R/'results_item6.json'))
S=('CMT67','CMT06','CMT55','CMT82','CMT74'); V=('V0_off','G1G3','F1','F3','F1F3','F1F3_BNF'); VL=('baseline','G1+G3','F1','F3','F1+F3','F1+F3+BNF')
def g(d,v,st):
    a=np.ma.filled(nc.Dataset(d/'output'/f'{v}_monthly_{st}.nc')[v][:].astype(float),np.nan); return np.nansum(a.reshape(a.shape[0],-1),1)  # sum over all PFT x part (and any other non-time dims); fixed 2026-12-12, was [:,0]
# fig1: events
fig,ax=plt.subplots(1,2,figsize=(15,4.6)); w=0.13
for j,(key,title) in enumerate((('soil','Soil safety-net events (eq+sp+tr, log y; +1)'),('veg','Vegetation integrator give-ups (eq+sp+tr, log y; +1)'))):
    for i,(v,l) in enumerate(zip(V,VL)):
        vals=[sum(res[f'{v}_{s}']['events'][st][0 if key=='soil' else 1] for st in ('eq','sp','tr')) for s in S]
        ax[j].bar(np.arange(len(S))+(i-2.5)*w,np.array(vals)+1,w,label=l)
    ax[j].set_yscale('log'); ax[j].set_xticks(range(len(S))); ax[j].set_xticklabels(S); ax[j].set_title(title)
ax[0].legend(fontsize=8); fig.tight_layout(); fig.savefig(F/'fig1_events.png',dpi=110)
# fig2: N accumulation for BNF vs not (eq stage, total N and cumulative NINPUT-NLOST)
fig,ax=plt.subplots(1,4,figsize=(17,4)); 
for a,s in zip(ax,('CMT67','CMT82','CMT74','CMT55')):
    for v,l,c in (('F1F3','F1+F3','C0'),('F1F3_BNF','F1+F3+BNF','C3')):
        d=R/f'{v}_{s}'; N=sum(g(d,x,'eq') for x in ('VEGNTOT','ORGN','AVLN','DEADN','DWDN'))[11::12]
        nin=g(d,'NINPUT','eq').reshape(-1,12).sum(1); nl=g(d,'NLOST','eq').reshape(-1,12).sum(1)
        a.plot(N-N[0],c,label=l+' dN(total N)'); a.plot(np.cumsum(nin-nl)-(nin[0]-nl[0]),c+'--',label=l+' cum (NINPUT-NLOST)',lw=1)
    a.set_title(s+' eq'); a.set_xlabel('eq year'); a.set_ylabel('g N/m2')
ax[0].legend(fontsize=7); fig.suptitle('Total N change vs booked net input (solid on dashed = N closed; BNF is real accumulation, NLOST = 0)'); fig.tight_layout(); fig.savefig(F/'fig2_n_accumulation_bnf.png',dpi=110)
# fig3: C residual by year, baseline vs F1F3, CMT67 and CMT82
fig,ax=plt.subplots(1,3,figsize=(16,4))
for a,st in zip(ax,('eq','sp','tr')):
    for s,c in (('CMT67','C0'),('CMT82','C1')):
        for v,ls in (('V0_off','-'),('F1F3','--')):
            d=R/f'{v}_{s}'; gpp=g(d,'GPP',st); reco=g(d,'RECO',st); ny=len(gpp)//12
            C=sum(g(d,x,st) for x in ('SOC','VEGC','DEADC','DWDC'))[11::12]; rc=np.diff(C)+(reco-gpp).reshape(ny,12).sum(1)[1:]
            a.plot(np.arange(1,ny),np.abs(rc)+1e-6,c+ls,label=f'{s} {v}',lw=1)
            if v=='F1F3': a.axhline(max(3.1e-3,1e-7*C.mean()),color=c,lw=.6,ls='-.')
    a.set_yscale('log'); a.set_title(f'|C residual| per year, {st} (corrected loader)'); a.set_xlabel('year in stage'); a.axhline(3.1e-3,color='k',lw=.5,ls=':')  # dotted: absolute 3.1e-3; dash-dot: relative gate max(3.1e-3, 1e-7 Ctot)
    if st=='eq': a.set_xscale('log')
ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(F/'fig3_c_residual.png',dpi=110)
print('ok')
