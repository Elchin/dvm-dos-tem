# TOOLIK_C: the T3K Hg ms for the Toolik B/C stages (as src/t3/chainT3.sh), exported as HG (JSON object text)
cd /home/ejafarov/tem-dev/hg_t2; D4=$(cat src/doc2/D4V1.ms)
B2F="$D4, \"hg_doc_c_loss\": 1, \"hg_t2_doc_hglim\": 1, \"hg_doc_kdoc\": 4, \"hg_t2_ev_light\": 1, \"hg_ev_wl\": 1.0, \"hg_fd\": 0.215, \"hg_t2_ev_diff\": 1, \"hg_t2_ev_diff_thaw\": 1"
K="$B2F, \"hg_t3\": 1, \"hg_t3_closure\": 1, \"hg_t2_k_meth_proxy\": 99.97, \"hg_t2_k_meth_ch4\": 6324"
DEP=$PWD/wt/config/hg_deposition_toolik_obrist2017.csv
P='"hg_spinup": 1, "hg_mehg": 1, "hg_t2": 1, "hg_t2_mehg_preset": 1'
HG="{\"hg_dep_file\": \"$DEP\", $P, $K}"; export HG
