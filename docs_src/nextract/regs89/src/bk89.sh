#!/bin/bash
# bk89.sh PHASELETTER NAME T0 : book WALL since T0 (date +%s.%N) into out/N2_T_R89_<PHASELETTER>_<NAME>.time (refuses to overwrite)
f=/home/ejafarov/tem-dev/hg_t2/out/N2_T_R89_$1_$2.time
[ -e $f ] && { echo "time exists $f"; exit 4; }
python3 -c "import time,sys; print('WALL=%.2f' % (time.time()-float(sys.argv[1])))" $3 > $f
