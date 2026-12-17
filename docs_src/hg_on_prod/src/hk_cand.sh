#!/bin/bash
# item 3: Hg-side HPC Ro candidate; NAME 'JSON dict of key overrides' caseset. Overrides MERGE into T3K.ms (override wins).
set -eu; N=$1; P=/home/ejafarov/tem-dev/hg_on_prod; CS=$(realpath $3)
export REG_LD_LIBRARY_PATH=/home/ejafarov/miniconda3/envs/dvmdostem-build/lib
cd /home/ejafarov/tem-dev/hg_t2
K=$(python3 -c "import json,sys; d=json.loads('{'+open('$P/src/T3K.ms').read()+'}'); d.update(json.loads(sys.argv[1])); print(json.dumps(d)[1:-1])" "$2"); SCI=$(cat $P/src/SCI_tvchpc.json); export K SCI SRC_CS=$CS
echo "$K" > $P/logs/K_$N.txt
bash $P/src/runHP.sh $N 'var '$N' "$K" --sci "$SCI" --scitk' > $P/logs/var_$N.log 2>&1
python3 src/reem/scoreR.py $N > $P/logs/score9_$N.txt 2>&1; python3 src/doc2/crit_mehg.py $N > $P/logs/mehg7_$N.txt 2>&1
echo HKDONE $N
