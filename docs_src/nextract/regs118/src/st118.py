import json,os
s=json.load(open(os.path.expanduser("~/tem-dev/hg_t2/regr117/bisect_state.json")))
tot=0
for k,d in s.items():
    if k=="REF": continue
    c=d.get("cmp_vs_clean29") or {}; tot+=d["build_cpu"]+(d.get("run_cpu") or 0)
    print(k,d.get("verdict"),round(d["build_cpu"]),[(a,v["hg"],v["other"]) for a,v in c.items()],d["subject"][:70])
print("cpu-s in states",round(tot))
