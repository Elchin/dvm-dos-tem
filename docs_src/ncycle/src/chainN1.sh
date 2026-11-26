#!/bin/bash
# NCYCLE N1 screen: 8 continuation arms (sp 200 Hg on from a new copy of TC_ctl_A restart-eq, then tr 75), BNF 0.15 (X3), proxy.
# ref = X3 fl0.03 params + soil_giveup_diag 1 (stderr/csv diagnostics only); L1 kdcsompr x2 / x3; L2 kdcsoma x2; L3 micbnup x0.7;
# L4 nmincnsoil 40; L5 vascular knuptake x0.5; G2 = existing default-off soil_giveup_retry 1 (diagnostic arm, N0 finding).
cd /home/ejafarov/tem-dev/hg_t2; M=src/toolik_c/mkparams_tc.py
python3 $M nc_sompr2 '{"cmt_calparbgc.txt": {"kdcsompr": 0.0017470428}}' || exit 3
python3 $M nc_sompr3 '{"cmt_calparbgc.txt": {"kdcsompr": 0.0026205642}}' || exit 3
python3 $M nc_soma2 '{"cmt_calparbgc.txt": {"kdcsoma": 0.03628384}}' || exit 3
python3 $M nc_micb07 '{"cmt_calparbgc.txt": {"micbnup": 2.09135304}}' || exit 3
python3 $M nc_nmin40 '{"cmt_bgcsoil.txt": {"nmincnsoil": 40.0}}' || exit 3
python3 $M nc_knup05 '{"cmt_bgcvegetation.txt": {"knuptake": [0.0021, 0.0021, 0.0021, 0.0021, 0.0042, 0.0042, 0.0042, 0.0, 0.0, 0.0]}}' || exit 3
N=src/ncycle/mk_nc.py
python3 $N ref ctl '{"soil_giveup_diag": 1}' && python3 $N sompr2 nc_sompr2 '{}' && python3 $N sompr3 nc_sompr3 '{}' && python3 $N soma2 nc_soma2 '{}' \
 && python3 $N micb07 nc_micb07 '{}' && python3 $N nmin40 nc_nmin40 '{}' && python3 $N knup05 nc_knup05 '{}' && python3 $N g2 ctl '{"soil_giveup_retry": 1}' || exit 3
bash src/ncycle/runNC.sh N1 "cap 0.22 N1" "arm ref & arm sompr2 & arm sompr3 & arm g2 & wait" "arm soma2 & arm micb07 & arm nmin40 & arm knup05 & wait" || exit $?
echo N1CHAINDONE
