#!/bin/bash
# HG_ON_PROD chain 3: HPK = HPS TVC/HPC + k2 Toolik with the science switches (old k2 carbon, k2 restart); HPR = HPS TVC/HPC + science-config Toolik with production parameters from a COPY of the k2 restart-sp. (chain 2: HPB Toolik sp failed: science config hg_tracer 0; rerun as HPS with the mk fix): arm (a) HPA = old T3K protocol on the production binary; arm (b) HPB = science switches (TVC/HPC overlay)
# + production science-config Toolik (fresh pr10+eq50, sp15, tr75; copy of production parameters/).
cd /home/ejafarov/tem-dev/hg_t2; D4=$(cat src/doc2/D4V1.ms)
B2F="$D4, \"hg_doc_c_loss\": 1, \"hg_t2_doc_hglim\": 1, \"hg_doc_kdoc\": 4, \"hg_t2_ev_light\": 1, \"hg_ev_wl\": 1.0, \"hg_fd\": 0.215, \"hg_t2_ev_diff\": 1, \"hg_t2_ev_diff_thaw\": 1"
K="$B2F, \"hg_t3\": 1, \"hg_t3_closure\": 1, \"hg_t2_k_meth_proxy\": 99.97, \"hg_t2_k_meth_ch4\": 6324"
SCI='{"layer_n_remap_fix": 1, "layer_bookkeep_fix": 1, "thermal_solver": 1, "moss_tc_scheme": 2, "moss_water_scheme": 1, "snowmelt_heat_cap": 1, "n_safetynet_conserve": 1, "n_leach_fix": 1, "n_leach_curn_fix": 1, "richards_ksat_harmonic": 1, "richards_lowsat_deriv_fix": 1, "richards_mass_guard": 0, "richards_sat_deriv_fix": 0, "eq_nunlim_years": 0, "baseline_start": 1901, "baseline_end": 1931}'
echo "$K" > /home/ejafarov/tem-dev/hg_on_prod/src/T3K.ms; echo "$SCI" > /home/ejafarov/tem-dev/hg_on_prod/src/SCI_tvchpc.json
export K SCI
bash /home/ejafarov/tem-dev/hg_on_prod/src/runHP.sh C3 'var HPK "$K" --sci "$SCI" --scitk' 'var HPR "$K" --sci "$SCI" --prodrestart'
cd /home/ejafarov/tem-dev/hg_t2; python3 src/reem/scoreR.py T3K HPA HPS HPK HPR > /home/ejafarov/tem-dev/hg_on_prod/logs/score9_c3.txt 2>&1; python3 src/doc2/crit_mehg.py T3K HPA HPS HPK HPR > /home/ejafarov/tem-dev/hg_on_prod/logs/mehg7_c3.txt 2>&1

