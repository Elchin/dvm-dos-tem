# Prepare the reading-A parameter copy: rescale initsoln only, in the COPY. Never touches a repo.
import sys, subprocess, re, json
sys.path.insert(0, "tools"); import check_init_soil_cn as ck
REPO = "/home/ejafarov/tem-dev/nextract/wt"   # read-only git show
P = "params_hg-fconn_fedb4c3a/parameters/cmt_bgcsoil.txt"
def blocks(txt): return dict((b["cmt"], b) for b in ck.parse_bgcsoil(txt))
def show(rev): return subprocess.check_output(["git","-C",REPO,"show",rev+":parameters/cmt_bgcsoil.txt"]).decode()
cur = open(P).read(); assert cur == show("fedb4c3a"), "copy != fedb4c3a"
now, pre = blocks(cur), blocks(show("99cb5928^"))
t3 = blocks(show("4cc7585f"))
def cn(b): return (b["initshlwc"]+b["initdeepc"]+b["initminec"])/b["initsoln"]
print("keys", sorted(now[6].keys()))
rows = []
for c in [6,55,31,61,32,75,92,93,0]:
    b = now.get(c); p = pre.get(c)
    r = dict(cmt=c, csum=b["initshlwc"]+b["initdeepc"]+b["initminec"], initsoln=b["initsoln"], cn_now=round(cn(b),2),
             same_on_hg_t3=(t3.get(c)==b))
    if p: r.update(cn_pre=round(cn(p),2), minec_pre=p["initminec"], soln_pre=p["initsoln"], soln_restoring=round(r["csum"]/cn(p),1))
    rows.append(r); print(json.dumps(r))
PROPOSED = {6:7564, 55:7564, 31:10209, 61:10209}
for c,v in PROPOSED.items():
    r = [x for x in rows if x["cmt"]==c][0]
    assert abs(r["soln_restoring"]-v) < 1.0, (c, r["soln_restoring"], v)
    assert pre[c]["initsoln"] == now[c]["initsoln"], "initsoln changed since 99cb5928^ for %d" % c
# apply: replace the initsoln value line inside each target CMT block only
lines = cur.split("\n"); cmt = None; done = {}
for i,l in enumerate(lines):
    m = re.match(r"^//\s*CMT(\d+)", l)
    if m: cmt = int(m.group(1)); continue
    if cmt in PROPOSED and re.search(r"//\s*initsoln", l):
        old = l.split()[0]; assert float(old) == now[cmt]["initsoln"]
        lines[i] = l.replace(old, str(PROPOSED[cmt]), 1); done[cmt] = (old, lines[i])
assert sorted(done) == sorted(PROPOSED), done
for c,(o,n) in sorted(done.items()): print("EDIT CMT%02d %s -> %s" % (c, o, n.strip()))
open(P,"w").write("\n".join(lines))
new = blocks(open(P).read())
for c in now:
    for k in now[c]:
        if not (c in PROPOSED and k == "initsoln"): assert new[c][k] == now[c][k], (c,k)
print("only initsoln changed in 4 blocks; all other values identical")
