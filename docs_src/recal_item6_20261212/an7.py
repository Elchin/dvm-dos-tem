
import re, json, csv, numpy as np, netCDF4 as nc, collections
from pathlib import Path
R=Path.home()/'tem-dev/recal_fixes_work/item6_runs'
SITES=('CMT67','CMT06','CMT55','CMT82','CMT74'); VARS=('V0_off','G1G3','F1','F3','F1F3','F1F3_BNF')
def g(d,v,st):
    a=np.ma.filled(nc.Dataset(d/'output'/f'{v}_monthly_{st}.nc')[v][:].astype(float),np.nan); return np.nansum(a.reshape(a.shape[0],-1),1)  # sum over all PFT x part (and any other non-time dims); fixed 2026-12-12, was [:,0]
def yr(a): return a.reshape(len(a)//12,12).sum(1)
res={}
for v in VARS:
  for s in SITES:
    d=R/f'{v}_{s}'; r={}
    for ln in open(d/'run.log'):
        m=re.search(r'stage=(\w+)-run .*soil_safetynet_events=(\d+) veg_integrator_giveups=(\d+)',ln)
        if m: r.setdefault('events',{})[m.group(1)]=(int(m.group(2)),int(m.group(3)))
    cl={}
    for st in ('eq','sp','tr'):
        gpp=g(d,'GPP',st); reco=g(d,'RECO',st); ny=len(gpp)//12
        C=sum(g(d,x,st) for x in ('SOC','VEGC','DEADC','DWDC'))[11::12]
        N=sum(g(d,x,st) for x in ('VEGNTOT','ORGN','AVLN','DEADN','DWDN'))[11::12]
        nin=yr(g(d,'NINPUT',st)); nl=yr(g(d,'NLOST',st)); nee=yr(reco-gpp)
        rc=np.diff(C)+nee[1:]; rn=np.diff(N)-(nin[1:]-nl[1:])
        k=min(10,len(rc)-1)
        gate=max(3.1e-3,1e-7*float(np.mean(C)))
        cl[st]=dict(C_gate_rel=gate,C_n_over_rel=int((np.abs(rc)>gate).sum()),C_n_over_abs=int((np.abs(rc)>3.1e-3).sum()),C_mean=float(rc.mean()),C_sd=float(rc.std()),Ctot=float(np.mean(C)),C_max=float(np.abs(rc).max()),C_max_after10=float(np.abs(rc[10:]).max()),C_yr1=float(rc[0]),
            N_max=float(np.abs(rn).max()),N_cum=float(rn.sum()),n_years=len(rn),
            N_drift_pct_century=float(abs(rn.sum())/len(rn)*100/np.mean(N)*100),Nmean=float(np.mean(N)),
            Ntrend_pct_century=float(np.polyfit(np.arange(min(200,len(N))),N[-min(200,len(N)):],1)[0]*100/np.mean(N[-min(200,len(N)):])*100),
            Ntrend_gm2_yr=float(np.polyfit(np.arange(min(200,len(N))),N[-min(200,len(N)):],1)[0]),
            NINPUT_mean_last200=float(nin[-200:].mean()),NLOST_mean_last200=float(nl[-200:].mean()),N_end=float(N[-1]))
    r['closure']=cl
    p=d/'output/integrator_giveup_diag.csv'; r['resid']={}
    if p.exists():
        rows=list(csv.DictReader(open(p))); by=collections.defaultdict(list)
        for x in rows: by[x['stage']].append(x)
        for st,xs in by.items():
            kinds=collections.Counter(x['reason'] for x in xs); pl=collections.Counter((x['pool'],x['layer']) for x in xs).most_common(5)
            av=[x for x in xs if x['reason']=='negative_pool' and x['pool']=='AVLN']
            od=np.array([max(0.0,(float(x['rtnextract'])-float(x['netnmin']))*(1-float(x['t0']))-float(x['avln'])) for x in av]) if av else np.array([0.0])
            r['resid'][st]=dict(n=len(xs),kinds=dict(kinds),pool_layer=pl,od_med=float(np.median(od)),od_max=float(od.max()),n_neg_avln=len(av),
                                 t0_med=float(np.median([float(x['t0']) for x in xs])))
    sn=d/'output/integrator_safety_net.csv'; r['sn_N']={}
    if sn.exists():
        bs=collections.defaultdict(list)
        for x in csv.DictReader(open(sn)): bs[x['stage']].append(float(x['N_delivered_gm2']))
        r['sn_N']={k_:dict(n=len(v_),med=float(np.median(v_)),max=float(max(v_))) for k_,v_ in bs.items()}
    res[f'{v}_{s}']=r
json.dump(res,open(R/'results_item6.json','w'),indent=1)
print('EVENTS soil/veg (eq | sp | tr)')
for s in SITES:
  for v in VARS:
    e=res[f'{v}_{s}']['events']; print('%-6s %-9s %-14s %-14s %-14s'%(s,v,*[('%d/%d'%e[st]) for st in ('eq','sp','tr')]))
print('CLOSURE C_max(all) C_max(after 10 yr) | N_max | N cum drift %/century | N trend %/century (last200, abs gm2/yr) | NINPUT/NLOST last200 (eq)')
for s in SITES:
  for v in VARS:
    c=res[f'{v}_{s}']['closure']
    print('%-6s %-9s C %.3g/%.3g | Nmax %.2g | drift %.1e | trend %s | eq NIN %.4f NLOST %.4f'%(s,v,max(c[x]['C_max'] for x in c),max(c[x]['C_max_after10'] for x in c),max(c[x]['N_max'] for x in c),max(c[x]['N_drift_pct_century'] for x in c),
      ' '.join('%s %.3g (%.2g)'%(x,c[x]['Ntrend_pct_century'],c[x]['Ntrend_gm2_yr']) for x in ('eq','sp','tr')),c['eq']['NINPUT_mean_last200'],c['eq']['NLOST_mean_last200']))
print('RESIDUALS (nonzero soil events)')
for s in SITES:
  for v in VARS:
    r=res[f'{v}_{s}']
    for st,x in r['resid'].items():
        if x['n']>0 and r['events'].get(st,(0,))[0]>0: print(s,v,st,x['n'],x['kinds'],x['pool_layer'][:3],'od_med %.3g od_max %.3g'%(x['od_med'],x['od_max']),'SN N med/max',r['sn_N'].get(st+'-run',r['sn_N'].get(st)))
