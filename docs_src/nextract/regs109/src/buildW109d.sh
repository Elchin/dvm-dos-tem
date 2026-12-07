#!/bin/bash
# S109b: loaded guard refs are re-saved at first use (sidecar carried through chained legs). Soil_Bgc recompiled in b109 -> binR109b; header v1 kept in include/_aside.
set -u; T=~/tem-dev/hg_t2; N=~/tem-dev/nextract; S=$T/src/init; t0=$(date +%s.%N)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate ~/miniconda3/envs/dvmdostem-build
CC=$CXX; INC="-I$CONDA_PREFIX/include -I $N/b85/external/Fireweed/C++ -I $N/b85/external/Burnup/C++"; cd $N/b109 || exit 1
mkdir -p include/_aside obj/_aside; mv include/Restart109.h include/_aside/Restart109.h.v1; cp $S/Restart109b.h include/Restart109.h; mv obj/Soil_Bgc.o obj/_aside/Soil_Bgc.o.v1; mv dvmdostem _aside_dvmdostem.v1
$CC -c -ansi -g -gdwarf-2 -std=c++20 -fPIC -DBOOST_ALL_DYN_LINK -Werror -DGIT_SHA=\"\" $INC src/Soil_Bgc.cpp -o obj/Soil_Bgc.o || exit 1
MO=$(ls $N/b85/obj/*.o | grep -v -e "/RestartData.o$" -e "/TEM.o$" -e "/Soil_Bgc.o$" -e "/ModelData.o$" -e "/Integrator.o$" -e "/Cohort.o$" | tr "\n" " ")
NEW="$N/b96/obj/Integrator.o $N/b107/obj/Cohort.o obj/Soil_Bgc.o $N/b102/obj/ModelData.o $N/b87/obj/RestartData.o"
LIBS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib -lnetcdf -lboost_system -lboost_filesystem -lboost_program_options -lboost_thread -lboost_log -ljsoncpp -lpthread -lreadline -llapacke"
$CC -o dvmdostem $N/b85/obj/TEM.o $MO $NEW $LIBS || exit 1; cp -n dvmdostem $T/bins/binR109b && md5sum $T/bins/binR109b
cd tests/unit && $CC -std=c++20 -Wall -Werror -I$N/b109/include $INC test_d2mcn_s109.cpp -o utR109b -ljsoncpp -L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib && ./utR109b
bash $S/bk109.sh C buildb $t0; cd $T; t1=$(date +%s.%N)
F5='"restart_thermal_memory":1,"restart_pft_frozen":1,"restart_bgc_queue":1,"restart_growingttime":1'
G='"d2m_transfer_cn":1,"d2m_transfer_cn_alpha":1,"d2m_transfer_cn_target":25,"d2m_transfer_cn_mode":1'
T1='"nleach_split_out":1,"d2m_transfer_gate":3,"n_avln_perc":1,"avln_perc_r":0.3'
RESTART_SITE=N2_T_R109_R_A2 python3 $S/prep109.py R B1b "{$T1,$F5,$G}" b2 >/dev/null || exit 1
bash $S/bk109.sh R prepB1b $t1; bash $S/run109.sh bins/binR109b 300 R:B1b:1
t2=$(date +%s.%N); python3 $S/cmp100.py sites2/N2_T_R109_R_L3/output sites2/N2_T_R109_R_B1b/output | tail -1 | cut -c1-60
python3 - <<P
import netCDF4 as nc
for s in ("N2_T_R101_W_REF","N2_T_R109_W_ID10","N2_T_R109_R_L3"): d=nc.Dataset("sites2/%s/output/ALD_yearly_eq.nc"%s); print(s, d["ALD"].shape)
P
grep -n "skip" $S/cmp100.py | head -4 | cut -c1-160
bash $S/bk109.sh R cmpb $t2
