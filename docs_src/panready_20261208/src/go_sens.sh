P=~/tem-dev/panarctic_ready; cd $P
python3 - > jobs_sens.txt <<'PY'
import sys; sys.argv = ["mk_sites.py", "none"]
exec(open("mk_sites.py").read().split("what = sys.argv[1]")[0])
for tag, pp in (("U", PU), ("A", PA)):
    d = site(f"I1S_T06{tag}", TLK, pp, {"layer_n_remap_fix": 1, "layer_bookkeep_fix": 1}); print(f"I1S_T06{tag} {B1} {d} -p 10 -e 65")
PY
cat jobs_sens.txt; xargs -P 2 -L 1 bash runjob.sh < jobs_sens.txt; echo SENSDONE
