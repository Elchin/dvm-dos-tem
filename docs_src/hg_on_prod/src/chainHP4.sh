#!/bin/bash
# HG_ON_PROD chain 4: attribution of the arm (b) TVC/HPC change. HPT = arm (a) + thermal/hydrology stack only; HPL = arm (a) + layer_bookkeep_fix 1 only
# (the other science carbon switches are already set in the D4 cases). Toolik = k2 protocol, unchanged (not used).
cd /home/ejafarov/tem-dev/hg_t2; K=$(cat /home/ejafarov/tem-dev/hg_on_prod/src/T3K.ms)
TH='{"thermal_solver": 1, "moss_tc_scheme": 2, "moss_water_scheme": 1, "snowmelt_heat_cap": 1, "richards_ksat_harmonic": 1, "richards_lowsat_deriv_fix": 1, "richards_mass_guard": 0, "richards_sat_deriv_fix": 0}'
LB='{"layer_bookkeep_fix": 1}'
export K TH LB
bash /home/ejafarov/tem-dev/hg_on_prod/src/runHP.sh C4 'var HPT "$K" --sci "$TH"' 'var HPL "$K" --sci "$LB"'
python3 src/reem/scoreR.py HPT HPL > /home/ejafarov/tem-dev/hg_on_prod/logs/score9_c4.txt 2>&1; python3 src/doc2/crit_mehg.py HPT HPL > /home/ejafarov/tem-dev/hg_on_prod/logs/mehg7_c4.txt 2>&1
