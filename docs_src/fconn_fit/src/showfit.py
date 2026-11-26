import json, sys
d=json.load(open(sys.argv[1]))
print("slopes",d["slopes"])
for b in ["b0.5","b1.0","b2.0"]:
  x=d[b]; print(b,"f_ref",x["f_ref"],"J",round(x["J"],5))
  for s,r in x["pred"].items(): print("   ",s,{k:round(v,4) for k,v in r.items()})
  for s,r in x["at_0582"].items(): print("   @0.582",s,{k:round(v,4) for k,v in r.items()})
print("F0",d["F0"])
for h,e in d["LOSO"].items():
  for nm,v in e.items(): print("LOSO",h,nm,"f_ref",v["f_ref_fit"],"rms",round(v["rms_lnerr"],4),{s:{k:round(q,4) for k,q in r.items()} for s,r in v["pred"].items()})
