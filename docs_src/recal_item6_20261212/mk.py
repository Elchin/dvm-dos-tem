
import json, shutil
from pathlib import Path
H=Path.home(); B=H/'tem-dev/recal_baseline_prod_20261212'; W=H/'tem-dev/recal_fixes_work'
BIN0=W/'item6_wip/dvmdostem'; RJ=W/'runjob.sh'
W.joinpath('item6_wip').mkdir(exist_ok=True); shutil.copy2(H/'tem-dev/recal_fixes_20261212/dvmdostem', BIN0)
R=W/'item6_runs'; R.mkdir()
setup={r['site']:r for r in json.load(open(B/'baseline_setup.json'))['runs']}
spec=[]
for ln in open(B/'_common/output_spec_baseline.csv'):
    f=ln.rstrip('\n').split(',')
    if f[0] in ('GPP','RECO','SOC','VEGC','DEADC','DWDC','VEGNTOT','ORGN','AVLN','DEADN','DWDN','NINPUT','NLOST','NETNMIN'): f[4]='m'
    spec.append(','.join(f))
(R/'spec_item6.csv').write_text('\n'.join(spec)+'\n')
V={'V0_off':{}, 'G1G3':{'n_extract_limiter':1,'n_netnmin_rescale_guard':1}, 'F1':{'n_netnmin_rescale_guard':2},
   'F3':{'n_extract_limiter':2}, 'F1F3':{'n_extract_limiter':2,'n_netnmin_rescale_guard':2},
   'F1F3_BNF':{'n_extract_limiter':2,'n_netnmin_rescale_guard':2,'bnf_scheme':1,'bnf_avln_cap':2,'n_rootless_fix':2}}
jobs=[]
for site in ('CMT74','CMT67','CMT82','CMT06','CMT55'):
    for v,ov in V.items():
        d=R/f'{v}_{site}'; (d/'output').mkdir(parents=True); shutil.copy(B/site/'run-mask.nc', d/'run-mask.nc')
        c=json.loads((B/site/'config.js').read_text()); io=c['IO']
        io.update(runmask_file=str(d/'run-mask.nc'), output_dir=str(d/'output')+'/', output_spec_file=str(R/'spec_item6.csv'),
                  output_nc_eq=1, output_nc_sp=1, output_nc_tr=1, output_nc_sc=0, output_monthly=1)
        c['model_settings']['soil_giveup_diag']=1
        c['model_settings'].update(ov); (d/'config.js').write_text(json.dumps(c,indent=2)+'\n')
        jobs.append(f"bash {RJ} {v}_{site} {BIN0} {d} {setup[site]['prod_args']}")
# bit-identity: 5 batch_13 cells, 70 yr
T=W/'item6_bitid'; SRC=W/'tests/runs5/G2_new_dc1_explicit_off'; P0=B/'_common/parameters_f4f66d4b'
bj=[]
for n,b in (('P_pin_1e82bdb5',W/'pin_1e82bdb5/dvmdostem'),('N_item6_off',BIN0)):
    d=T/n; (d/'output').mkdir(parents=True); shutil.copy(SRC/'spec.csv',d/'spec.csv')
    c=json.loads((SRC/'config.js').read_text()); io=c['IO']
    io.update(parameter_dir=str(P0)+'/', output_dir=str(d/'output')+'/', output_spec_file=str(d/'spec.csv'))
    (d/'config.js').write_text(json.dumps(c,indent=2)+'\n')
    bj.append(f'bash {RJ} {n} {b} {d} -p 10 -e 30 -s 10 -t 20 -n 0')
(R/'jobs.txt').write_text('\n'.join(bj+jobs)+'\n'); print(len(bj+jobs))
