
import json, re, shutil, sys, os
from pathlib import Path
H=Path.home(); WT=H/'tem-dev/recal_fixes_20261212'; T=H/'tem-dev/recal_fixes_work/tests'; R=T/'runs'; R.mkdir(parents=True, exist_ok=True)
INP=H/'tem-dev/wiemip_prod_default_diag_20261212/inputs5'
PB=H/'tem-dev/wiemip_prod_default_diag_20261212/cluster/overshoot_prod_default/batch_13'
OLD=H/'tem-dev/panarctic_ready/promote_20261210/src/dvmdostem'    # d72bf3c4 serial build
REV=H/'tem-dev/wiemip_prod_default_diag_20261212/builds/revert/dvmdostem'   # diag-only 28167031 revert build
NEW=T/'bin/dvmdostem_new'
PAR=T/'parameters_d72bf3c4'   # copy of repo parameters/
def L(p):
    t = re.sub(r"(?m)^\s*//[^\n]*", "", Path(p).read_text()); t = re.sub(r"(?<![:\"'])//[^\n]*", "", t); t = re.sub(r",(\s*[}\]])", r"\1", t); return json.loads(t)
MON=['GPP','NPP','RECO','RH','RG','RM','EET','PET','TRANSPIRATION','NLOST','NLOSTBR','NINPUT','VEGC','VEGNTOT','ORGN','AVLN','DEADC','DEADN','DWDC','DWDN','SOC','SHLWC','DEEPC','MINEC','LAI','QDRAINAGE','QRUNOFF','RAINFALL','SNOWFALL','NETNMIN']
LAY=['TLAYER','VWCLAYER','LWCLAYER','LAYERDZ','LAYERDEPTH']
YR=['ALD']
def spec(dst):
    out=[]; seen=set()
    for ln in open(WT/'config/output_spec.csv'):
        f=ln.rstrip('\n').split(','); n=f[0]
        if n in MON and f[4]!='invalid': f[4]='M'; seen.add(n)
        if n in LAY: f[4]='M'; f[8]='L' if f[8]!='invalid' and f[8]!='forced' else f[8]; seen.add(n)
        if n in YR: f[3]='Y'; seen.add(n)
        out.append(','.join(f))
    out.append('NLOSTBR,Below-root AVLN exit (n_belowroot_exit; part of NLOST),g/m2/time,,M,invalid,invalid,invalid,invalid,double,')
    open(dst,'w').write('\n'.join(out)+'\n')
def mk(name, b, overrides, cfgsrc='config.js', args='-p 10 -e 30 -s 10 -t 20 -n 0'):
    d=R/name; assert not d.exists(), d; (d/'output').mkdir(parents=True)
    c=L(WT/'config'/cfgsrc); io=c['IO']
    base=L(PB/'config/config.js')['IO']
    for k,v in base.items():
        if k.endswith('_file') and v and '/batch_13/input/' in v: io[k]=str(INP/Path(v).name)
    for k in list(io):
        if k.startswith('fire_') and k.endswith('_file') and io[k]: io[k]=str(WT/'external/Fireweed/Input_Files'/Path(io[k]).name)
    for k in ('hist_exp_thermokarst_file','proj_exp_thermokarst_file'):
        if k in io: io[k]=''
    spec(d/'spec.csv')
    io.update(parameter_dir=str(PAR)+'/', output_dir=str(d/'output')+'/', restart_from='', output_spec_file=str(d/'spec.csv'), output_monthly=1)
    for k in ('output_nc_eq','output_nc_sp','output_nc_tr','output_nc_sc'): io[k]=1 if k!='output_nc_sc' else 0
    ms=c['model_settings']; ms['fire']=0
    if 'wetland' in ms and isinstance(ms['wetland'],dict): ms['wetland']['enabled']=False
    for st in c['stage_settings'].values():
        if isinstance(st,dict): st['dsb']=False
    ms.update(overrides)
    (d/'config.js').write_text(json.dumps(c,indent=2)+'\n')
    print(name, b, d, args)
if not PAR.exists(): shutil.copytree(WT/'parameters', PAR)
mk('A_old_def', OLD, {})
mk('B_new_def', NEW, {})
mk('B2_new_def_explicit0', NEW, {'tran_fpc_legacy':0,'n_belowroot_exit':0,'n_belowroot_rate':0.3})
mk('A_old_sci', OLD, {}, 'config_science_carbon.js')
mk('B_new_sci', NEW, {}, 'config_science_carbon.js')
mk('C_rev_def', REV, {})
mk('C_new_tranleg', NEW, {'tran_fpc_legacy':1})
mk('D_new_brx', NEW, {'n_belowroot_exit':1,'n_belowroot_rate':0.1})
mk('D2_new_brx_dc0_cmt', NEW, {'n_belowroot_exit':1,'n_belowroot_rate':0.1,'n_belowroot_rate_cmt':{'65':0.5},'deep_carbon':0})
mk('E_new_both', NEW, {'tran_fpc_legacy':1,'n_belowroot_exit':1,'n_belowroot_rate':0.1})
