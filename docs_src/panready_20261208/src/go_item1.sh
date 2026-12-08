set -e; P=~/tem-dev/panarctic_ready; cd $P
for t in UNSCALED readingA; do test -e params_merged_85ebb030_$t && { echo exists; exit 2; }; done
mkdir -p params_merged_85ebb030_UNSCALED params_merged_85ebb030_readingA runs
git -C wt archive 85ebb030 parameters | tar -x -C params_merged_85ebb030_UNSCALED
git -C wt archive 85ebb030 parameters | tar -x -C params_merged_85ebb030_readingA
cmp params_merged_85ebb030_UNSCALED/parameters/cmt_bgcsoil.txt checker/cmt_bgcsoil_fedb4c3a_UNMODIFIED.txt && echo "merged cmt_bgcsoil == fedb4c3a"
cp params_hg-fconn_fedb4c3a/parameters/cmt_bgcsoil.txt params_merged_85ebb030_readingA/parameters/cmt_bgcsoil.txt
diff -r params_merged_85ebb030_UNSCALED params_merged_85ebb030_readingA > checker/merged_readingA.diff || true; cat checker/merged_readingA.diff
s=0; python3 tools/check_init_soil_cn.py --file params_merged_85ebb030_readingA/parameters/cmt_bgcsoil.txt --strict --allow 0 > checker/merged_readingA_strict_allow0.txt || s=$?; echo strict_exit=$s | tee -a checker/merged_readingA_strict_allow0.txt
s=0; python3 tools/check_init_soil_cn.py --file params_merged_85ebb030_UNSCALED/parameters/cmt_bgcsoil.txt --strict --allow 0 > checker/merged_unscaled_strict_allow0.txt || s=$?; echo unscaled_strict_exit=$s
python3 tools/check_init_soil_cn.py --file params_merged_85ebb030_readingA/parameters/cmt_bgcsoil.txt --cmts 6 31 32 55 61 75 92 93
python3 mk_sites.py item1 > jobs_item1.txt; cat jobs_item1.txt
xargs -P 4 -L 1 bash runjob.sh < jobs_item1.txt
