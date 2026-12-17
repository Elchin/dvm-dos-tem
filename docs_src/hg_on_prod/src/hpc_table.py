
import re,json,ast
from pathlib import Path
P=Path.home()/'tem-dev/hg_on_prod/logs'
desc={'HC1':'HPC nfactor(s) 0.37->0.60','HC2':'HPC nfactor(s) 0.37->0.30','HC3':'HPC org_drain_rate 0.266->0.15','HC4':'HPC kdcsoma 0.097->0.1455, kdcsompr 0.0439->0.06585 (x1.5)','HC5':'HPC kdcrawc 0.201->0.3015 (x1.5)','HC6':'HPC org_drain_rate 0.266->0.08','HC7':'HPC org_drain_rate 0.266->0.04','HK1':'Hg: kdsplit 1, dlog_kd_hum +0.3','HK2':'Hg: kdsplit 1, dlog_kd_hum +0.6','HK3':'HC3 + Hg kdsplit 1, +0.6','HK4':'Hg: log_kd_org 3.296->3.40','HK5':'Hg: log_kd_org 3.50','HK6':'Hg: log_kd_org 3.60','HK7':'Hg: f_conn 0.582->0.45','HK8':'Hg: f_conn 0.30'}
rows=[]
def grab(n):
    s=(P/f'score9_{n}.txt').read_text(); m=(P/f'mehg7_{n}.txt').read_text()
    g=lambda k,t: float(re.search(re.escape(k)+r'=([0-9.]+)',t).group(1))
    sc=re.search(r'R score (\d)/9',s).group(1); pr=re.search(r'primary (\d)/7',m).group(1)
    ro=g('HPC:Ro',s); tro=g('TVC:Ro',s); ex=g('HPC:export',s); rm=g('HPC:Rm',s)
    pm=re.search(r'HPC %MeHg ([0-9.]+)',m).group(1)
    ald=None
    f=P/f'hpcspin_{n}.log'
    if f.exists():
        a=re.findall(r"ald_last5': ([0-9.]+)",f.read_text()); ald=float(a[-1]) if a else None
    return dict(n=n,d=desc.get(n,''),Ro_HPC=ro,Ro_TVC=tro,Rm_HPC=rm,exp_HPC=ex,pctMeHg_HPC=float(pm),s9=int(sc),p7=int(pr),ald_spin=ald)
for n in desc:
    try: rows.append(grab(n))
    except Exception as e: print('skip',n,e)
rows.insert(0,dict(n='HPX',d='baseline (T3K default, re-spun, thermal_solver 1)',**{k:v for k,v in grab('HPX').items() if k not in('n','d')}))
json.dump(rows,open(Path.home()/'tem-dev/hg_on_prod/logs/hpc_cands.json','w'),indent=1)
for r in rows: print(r['n'],r['Ro_HPC'],r['Ro_TVC'],r['Rm_HPC'],r['exp_HPC'],r['pctMeHg_HPC'],r['s9'],r['p7'],r['ald_spin'])
