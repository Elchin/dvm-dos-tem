#!/bin/bash
# FCONN F-P1..P4 scoring of a finished variant N (after runFC2 var: an2.sh + an_m2 done): DOC/Hg export (an_doc), the 9 scored
# bands (reem/scoreR.py), MeHg 7 primaries (t3 MB bands), f_conn diagnostics (fcdiag.py). Analysis only (0 core-h).
cd /home/ejafarov/tem-dev/hg_t2; N=$1; mkdir -p an2/fconn
[ -s an2/s2/$N.json ] || { bash src/an2.sh $N > an2/sum_$N.txt 2>&1; python3 src/m2/an_m2.py $N > an2/s2/$N.json 2> an2/s2/$N.err; }
python3 src/doc/an_doc.py $N > an2/r/doc_$N.json 2> an2/r/doc_$N.err
python3 src/reem/scoreR.py $N > an2/fconn/score9_$N.txt 2>&1
python3 src/toolik_c/mehg7.py $N > an2/fconn/mehg7_$N.json
~/miniconda3/envs/merge_env/bin/python src/fconn/fcdiag.py $N > an2/fconn/diag_$N.json 2> an2/fconn/diag_$N.err
head -c 400 an2/fconn/score9_$N.txt; echo; python3 -c "import json;d=json.load(open('an2/fconn/mehg7_$N.json'));print(d['N'],'MeHg',d['mehg7'],'/7',{k:v[0] for k,v in d['crit'].items()})"
