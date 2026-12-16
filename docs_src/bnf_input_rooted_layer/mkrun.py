import json, sys, shutil
from pathlib import Path
# mkrun.py SRC_RUN NEW_NAME MODE(absent|0|1)
src = Path(sys.argv[1]); name = sys.argv[2]; mode = sys.argv[3]
D = Path.home()/'tem-dev/bnf_layer/runs'/name
assert not D.exists(), D
D.mkdir(parents=True)
shutil.copytree(src/'parameters', D/'parameters'); shutil.copy2(src/'run-mask.nc', D/'run-mask.nc')
if (src/'pilot_meta.json').exists(): shutil.copy2(src/'pilot_meta.json', D/'pilot_meta.json')
c = json.load(open(src/'config.js'))
c['IO']['parameter_dir'] = str(D/'parameters') + '/'; c['IO']['runmask_file'] = str(D/'run-mask.nc'); c['IO']['output_dir'] = str(D/'output') + '/'
if mode != 'absent': c['model_settings']['bnf_input_layer_mode'] = int(mode)
(D/'output').mkdir()
json.dump(c, open(D/'config.js', 'w'), indent=2)
print(D, mode)
