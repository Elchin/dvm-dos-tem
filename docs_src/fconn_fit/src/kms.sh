# T3K model_settings string K (as chainFC.sh); FR=<f_ref> replaces hg_f_conn 0.582 of D4V1 (asserted present once)
D4=$(cat src/doc2/D4V1.ms)
if [ -n "$FR" ]; then [ "$(grep -o '"hg_f_conn": 0.582' <<< "$D4" | wc -l)" = 1 ] || { echo "no unique hg_f_conn in D4V1"; exit 4; }; D4=${D4/\"hg_f_conn\": 0.582/\"hg_f_conn\": $FR}; fi
B2F="$D4, \"hg_doc_c_loss\": 1, \"hg_t2_doc_hglim\": 1, \"hg_doc_kdoc\": 4, \"hg_t2_ev_light\": 1, \"hg_ev_wl\": 1.0, \"hg_fd\": 0.215, \"hg_t2_ev_diff\": 1, \"hg_t2_ev_diff_thaw\": 1"
K="$B2F, \"hg_t3\": 1, \"hg_t3_closure\": 1, \"hg_t2_k_meth_proxy\": 99.97, \"hg_t2_k_meth_ch4\": 6324"
