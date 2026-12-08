# Master driver: strictly sequential phases, each <= 4 model processes.
P=~/tem-dev/panarctic_ready; cd $P
echo "start $(date)"
bash go_item1.sh > logs/go_item1.log 2>&1; echo "item1 rc=$? $(date)"; tail -5 logs/go_item1.log
python3 mk_sites.py rst > jobs_rst1.txt && xargs -P 4 -L 1 bash runjob.sh < jobs_rst1.txt > logs/rst1.log 2>&1; echo "rst1 $(date)"; cat logs/rst1.log
python3 mk_sites.py rst2 > jobs_rst2.txt && xargs -P 4 -L 1 bash runjob.sh < jobs_rst2.txt > logs/rst2.log 2>&1; echo "rst2 $(date)"; cat logs/rst2.log
bash go_firediag.sh > logs/firediag.log 2>&1; echo "fire $(date)"; tail -5 logs/firediag.log
bash go_ident.sh > logs/go_ident.log 2>&1; echo "ident $(date)"; tail -8 logs/go_ident.log
echo ALLDONE
