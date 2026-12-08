set -e; P=~/tem-dev/panarctic_ready; cd $P; A=$P/allcmt; mkdir -p $A logs
# phase 1: parameter check, all 39 CMTs (repo file, copy, pre-99cb5928)
python3 tools/check_init_soil_cn.py --file params_merged_85ebb030_UNSCALED/parameters/cmt_bgcsoil.txt --csv > $A/cn_repo.csv || true
python3 tools/check_init_soil_cn.py --file params_merged_85ebb030_readingA/parameters/cmt_bgcsoil.txt --csv > $A/cn_readingA.csv || true
(cd wt && python3 ../tools/check_init_soil_cn.py --rev 99cb5928^ --csv > $A/cn_pre99cb5928.csv) || true
cmp params_merged_85ebb030_UNSCALED/parameters/cmt_bgcsoil.txt wt/parameters/cmt_bgcsoil.txt && echo "UNSCALED copy == repo file"
diff -rq params_merged_85ebb030_UNSCALED params_merged_85ebb030_readingA || true
# phase 2: runs
python3 allcmt/mk_allcmt.py base > $A/jobs_base.txt; wc -l $A/jobs_base.txt
xargs -P 4 -L 1 bash runjob.sh < $A/jobs_base.txt > logs/allcmt_base.log 2>&1 || true
cat logs/allcmt_base.log | sort | uniq -c | sort -rn | head -5; grep -v "EXIT_CODE=0" logs/allcmt_base.log || true
mkdir -p $A/out1/data $A/out1/figures; python3 allcmt/an_allcmt.py $A/out1 > $A/an1.log 2>&1 || true; tail -5 $A/an1.log
echo PHASE12DONE
