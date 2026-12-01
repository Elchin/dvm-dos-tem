#!/bin/bash
# §86 item 1b (cheap follow-up): B2 = fresh process from a COPY of A's restart-eq.nc with the 6 variables an X3-written restart lacks removed (bnf_have_prev, bnf_prev_et, bnf_prev_npp, bnf_prev_pft_npp, magic_puddle, puddle_ice), -p 0 -e 0 -s 1; compare with A (in-process) and B. Booked N2_T_R86_D_*b.time.
T=/home/ejafarov/tem-dev/hg_t2; cd $T; BN=$T/bins/binR86d
bk() { python3 -c "import time; print('WALL=%.2f' % (time.time()-$2))" > $T/out/N2_T_R86_D_$1.time; }
[ -e $T/out/N2_T_R86_D_runB2.time ] && { echo "time exists"; exit 4; }
t0=$(date +%s.%N)
python3 - <<'EOF2'
import re, json, shutil, sys
from pathlib import Path
import netCDF4 as nc
T = Path.home() / "tem-dev/hg_t2/sites2"; src = T / "N2_T_R86_D_B"; dst = T / "N2_T_R86_D_B2"
if dst.exists(): sys.exit("exists")
dst.mkdir()
for n in ("params", "norg"): shutil.copytree(src / n, dst / n)
shutil.copy2(src / "spec.csv", dst / "spec.csv"); (dst / "output").mkdir(); (dst / "restart_in").mkdir()
cfg = json.loads((src / "config.js").read_text().replace(str(src), str(dst))); cfg["IO"]["restart_from"] = str(dst / "restart_in/restart-eq.nc"); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
drop = {"bnf_have_prev", "bnf_prev_et", "bnf_prev_npp", "bnf_prev_pft_npp", "magic_puddle", "puddle_ice"}
s = nc.Dataset(src / "restart_in/restart-eq.nc"); d = nc.Dataset(dst / "restart_in/restart-eq.nc", "w", format=s.data_model)
for k, v in s.dimensions.items(): d.createDimension(k, None if v.isunlimited() else len(v))
for k, v in s.variables.items():
    if k in drop: continue
    fv = v._FillValue if "_FillValue" in v.ncattrs() else None
    o = d.createVariable(k, v.dtype, v.dimensions, fill_value=fv); o.setncatts({a: v.getncattr(a) for a in v.ncattrs() if a != "_FillValue"}); o[:] = v[:]
d.setncatts({a: s.getncattr(a) for a in s.ncattrs()}); d.close(); print("B2 vars", len(s.variables), "->", len(nc.Dataset(dst / "restart_in/restart-eq.nc").variables), "dropped", sorted(drop & set(s.variables)))
sd = src / "restart_in/restart-eq.nc.nstarve_y0_x0.txt"
if sd.exists(): shutil.copy2(sd, dst / "restart_in/restart-eq.nc.nstarve_y0_x0.txt")
EOF2
bk prepB2 $t0
d=$T/sites2/N2_T_R86_D_B2; t=$(date +%s.%N)
( cd $d && env SNOWDUMP=$d/snowdump.txt OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 30 $BN -f config.js -l fatal -p 0 -e 0 -s 1 -t 0 -n 0 > run.log 2>&1; echo EXIT=$? >> run.log ); bk runB2 $t
echo "B2 $(tail -n1 $d/run.log) $(cat out/N2_T_R86_D_runB2.time)"; wc -l $d/snowdump.txt
