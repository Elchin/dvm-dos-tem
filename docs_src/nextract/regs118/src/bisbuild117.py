#!/usr/bin/env python3
"""S117 bisect build: build dvmdostem at the worktree's checked-out commit with that commit's own Makefile (make -n -B dvm CC=$CXX (the conda compiler production used) gives the exact commands;
SITE_SPECIFIC_INCLUDES/LIBS from the conda env; GIT_SHA fixed to "bisect117" so it does not change objects). Object cache keyed by md5(compile command
+ preprocessed source) = correct header dependencies (the Makefile has none). Misses compiled 2 at a time (-j2). usage: bisbuild117.py WT CACHE OUTBIN"""
import sys, os, re, hashlib, shutil, subprocess, concurrent.futures as cf
wt, cache, outbin = sys.argv[1:4]; os.makedirs(cache, exist_ok=True); os.makedirs(os.path.join(wt, "obj"), exist_ok=True)
tem = os.path.join(wt, "obj/TEM.o")
if not os.path.exists(tem): open(tem, "a").close()   # obj/TEM.o has no rule (created by the src/TEM.o recipe); a placeholder lets make -n list everything
r = subprocess.run("make -n -B dvm GIT_SHA=bisect117 CC=%s" % os.environ["CXX"], shell=True, cwd=wt, capture_output=True, text=True)
if r.returncode: sys.exit("make -n failed: " + r.stderr[-400:])
L = [l.strip() for l in r.stdout.splitlines() if l.strip()]
comp = [l for l in L if re.search(r"\s-c\s", l) and re.search(r"-o\s+\S+\.o\b", l)]; link = [l for l in L if re.search(r"-o\s+dvmdostem\b", l)]
assert comp and len(link) == 1, (len(comp), len(link))
def key(l):
    pre = re.sub(r"-o\s+\S+\.o\b", "-o -", re.sub(r"\s-c\s", " -E ", l, count=1)); p = subprocess.run(pre, shell=True, cwd=wt, capture_output=True)
    if p.returncode: return l, None
    return l, hashlib.md5(re.sub(r"-o\s+\S+\.o\b", "", l).encode() + p.stdout).hexdigest()
with cf.ThreadPoolExecutor(2) as ex: keys = list(ex.map(key, comp))
miss = []; hit = 0
for l, k in keys:
    o = os.path.join(wt, re.search(r"-o\s+(\S+\.o)\b", l).group(1))
    if k and os.path.exists(os.path.join(cache, k + ".o")): shutil.copy2(os.path.join(cache, k + ".o"), o); hit += 1
    else: miss.append((l, k, o))
def cc(a):
    l, k, o = a; p = subprocess.run(l, shell=True, cwd=wt, capture_output=True, text=True)
    if p.returncode == 0 and k: shutil.copy2(o, os.path.join(cache, k + ".o"))
    return p.returncode, l, p.stderr[-600:]
with cf.ThreadPoolExecutor(2) as ex: res = list(ex.map(cc, miss))
bad = [x for x in res if x[0]]
print("objects %d hit %d miss %d failed %d" % (len(comp), hit, len(miss), len(bad)))
if bad: print(bad[0][1][:200], bad[0][2]); sys.exit(2)
p = subprocess.run(link[0], shell=True, cwd=wt, capture_output=True, text=True)
if p.returncode: print("LINK FAIL", p.stderr[-600:]); sys.exit(3)
shutil.copy2(os.path.join(wt, "dvmdostem"), outbin); print("BIN", outbin)
