
import json, re
from pathlib import Path
H=Path.home(); B=H/'tem-dev/recal_baseline_prod_20261212'; R=H/'tem-dev/recal_fixes_work/tests/runs5'
def L(p):
    t = re.sub(r"(?m)^\s*//[^\n]*", "", Path(p).read_text()); t = re.sub(r"(?<![:\"'])//[^\n]*", "", t); t = re.sub(r",(\s*[}\]])", r"\1", t); return json.loads(t)
jobs=[]
for site in ('CMT55','CMT06'):
    for tag,ov in (('off',{}),('on',{'deep_carbon_v2_params':1})):
        name=f'I_{site}_{tag}'; d=R/name; assert not d.exists(); (d/'output').mkdir(parents=True)
        c=L(B/site/'config.js'); c['IO']['output_dir']=str(d/'output')+'/'
        c['model_settings'].update(ov); c['IO']['output_nc_eq']=1; c['IO']['output_nc_sp']=1
        (d/'config.js').write_text(json.dumps(c,indent=2)+'\n')
        cmt=int(site[3:]); jobs.append(f"bash {H}/tem-dev/recal_fixes_work/runjob.sh {name} {H}/tem-dev/recal_fixes_work/pin_item5_wip/dvmdostem {d} --force-cmt {cmt} -p 10 -e 30 -s 10 -t 20 -n 0")
open(H/'tem-dev/recal_fixes_work/jobs6.txt','w').write('\n'.join(jobs)+'\n'); print(len(jobs)); print(c['model_settings'].get('deep_carbon'), c['IO']['parameter_dir'])
