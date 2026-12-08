P=~/tem-dev/panarctic_ready; cd $P
python3 mk_sites.py rst > jobs_rsp1.txt && xargs -P 4 -L 1 bash runjob.sh < jobs_rsp1.txt > logs/rsp1.log 2>&1; cat logs/rsp1.log
python3 mk_sites.py rst2 > jobs_rsp2.txt && xargs -P 4 -L 1 bash runjob.sh < jobs_rsp2.txt > logs/rsp2.log 2>&1; cat logs/rsp2.log
echo RSPDONE
