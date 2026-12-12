
import re, sys
from pathlib import Path
src=open(str(Path.home()/'tem-dev/recal_fixes_work/mk_tests.py')).read().split('if not PAR.exists()')[0]
exec(src)
PIN=H/'tem-dev/recal_fixes_work/pin_f4f66d4b/dvmdostem'
NEW5=H/'tem-dev/recal_fixes_work/pin_item5_wip/dvmdostem'
R5=T/'runs5'; 
import builtins
R=R5; R.mkdir(parents=True, exist_ok=True)
mk('G0_pin_dc1', PIN, {})                                   # f4f66d4b, repo config (deep_carbon 1)
mk('G1_new_dc1_off', NEW5, {})                              # item-5 binary, keys absent
mk('G2_new_dc1_explicit_off', NEW5, {'deep_carbon_v2_params':0,'deep_carbon_xtopmlthick':5.2,'deep_carbon_minec_maxdepth':5.0})
mk('G3_pin_dc0', PIN, {'deep_carbon':0})
mk('G4_new_dc0', NEW5, {'deep_carbon':0})
mk('H1_new_params_on', NEW5, {'deep_carbon_v2_params':1})
mk('H2_new_params_on_thick', NEW5, {'deep_carbon_v2_params':1,'deep_carbon_xtopmlthick':2.0,'deep_carbon_minec_maxdepth':3.0})
mk('H3_new_thick_only', NEW5, {'deep_carbon_xtopmlthick':2.0,'deep_carbon_minec_maxdepth':3.0})
