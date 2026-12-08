#!/usr/bin/env python3
"""S117 bisect driver (git 2.25 has no bisect --first-parent): binary search over the FIRST-PARENT commits 29f26b5d..BAD whose first-parent diff touches
src/ include/ Makefile, in my worktree bis117 only. Each test = bisbuild117.py + short regression (TVC_Warming_nfeed, n_spin 2, n_main 2) + cmp117 vs the
clean-29f26b5d reference run. CRIT: any | other (non-Hg) | hg. State in regr117/bisect_state.json (tested commits reused). Books every step.
usage: bis117.py CRIT BAD [GOOD]   (also: bis117.py test SHA)"""
import sys, os, json, subprocess, time
H = os.path.expanduser("~"); N = H + "/tem-dev/nextract"; T = H + "/tem-dev/hg_t2"; WT = N + "/bis117"; R = T + "/regr117"; C = T + "/bincache117"; B = T + "/bins117"
ST = R + "/bisect_state.json"; state = json.load(open(ST)) if os.path.exists(ST) else {}
ENV = dict(os.environ); CP = ENV["CONDA_PREFIX"]
ENV.update(SITE_SPECIFIC_INCLUDES=f"-I{CP}/include", SITE_SPECIFIC_LIBS=f"-L{CP}/lib -Wl,-rpath,{CP}/lib", REG_LD_LIBRARY_PATH=f"{CP}/lib")
def git(*a, cwd=WT): return subprocess.run(["git", *a], cwd=cwd, capture_output=True, text=True, check=True).stdout.strip()
def book(name, t):   # CPU user+sys of the child commands from /usr/bin/time file t
    u, s, e = open(t).read().split()[-3:]; f = f"{T}/out/N2_T_R117_Y_{name}.time"; k = 2
    while os.path.exists(f): f = f"{T}/out/N2_T_R117_Y_{name}_try{k}.time"; k += 1
    open(f, "w").write("WALL=%.2f\n" % (float(u) + float(s))); return float(u) + float(s)
def test(sha):
    sha = git("rev-parse", "--short=8", sha)
    if sha in state: return state[sha]
    git("checkout", "-q", "--detach", sha); os.makedirs(B, exist_ok=True); tf = f"{R}/t_{sha}"
    for x in ("Fireweed", "Burnup"):   # gitignored external modules (not tracked); copied from b85 if absent
        if not os.path.exists(f"{WT}/external/{x}"): os.makedirs(f"{WT}/external", exist_ok=True); subprocess.run(["cp", "-r", f"{N}/b85/external/{x}", f"{WT}/external/{x}"], check=True)
    b = subprocess.run(["/usr/bin/time", "-f", "%U %S %e", "-o", tf + ".b", "python3", f"{T}/src/init/bisbuild117.py", WT, C, f"{B}/bin_{sha}"], env=ENV, capture_output=True, text=True)
    cb = book(f"{sha}_build", tf + ".b"); rec = dict(sha=sha, subject=git("log", "-1", "--format=%s", sha)[:120], build=(b.stdout.strip() + " " + b.stderr.strip())[-400:], build_cpu=cb)
    if b.returncode: rec["verdict"] = "skip"; state[sha] = rec; json.dump(state, open(ST, "w"), indent=1); print(rec); return rec
    rd = f"{R}/run_{sha}"
    r = subprocess.run(["/usr/bin/time", "-f", "%U %S %e", "-o", tf + ".r", "python3", f"{T}/src/nstarve/run_case_ns.py", f"{B}/bin_{sha}", f"{R}/cs/TVC_SHORT", rd], env=ENV, capture_output=True, text=True)
    rec["run_cpu"] = book(f"{sha}_run", tf + ".r"); rec["run"] = r.stdout.strip()[-80:]
    if r.returncode: rec["verdict"] = "skip"
    else:
        ref = state.get("REF")
        c = json.loads(subprocess.run(["python3", f"{T}/src/init/cmp117.py", ref or rd, rd], capture_output=True, text=True, check=True).stdout) if ref else None
        rec["cmp_vs_clean29"] = c
        if c: rec["verdict"] = "same" if c["spin000"]["hg"] + c["spin000"]["other"] + c["main"]["hg"] + c["main"]["other"] == 0 else "diff"
        rec["rundir"] = rd
    state[sha] = rec; json.dump(state, open(ST, "w"), indent=1); print(json.dumps(rec)[:700], flush=True); return rec
def isbad(rec, crit):
    c = rec["cmp_vs_clean29"]; hg = c["spin000"]["hg"] + c["main"]["hg"]; oth = c["spin000"]["other"] + c["main"]["other"]
    return {"any": hg + oth > 0, "other": oth > 0, "hg": hg > 0}[crit]
if sys.argv[1] == "test":
    test(sys.argv[2]); sys.exit(0)
crit, bad = sys.argv[1], sys.argv[2]; good = sys.argv[3] if len(sys.argv) > 3 else "29f26b5d"
fp = git("rev-list", "--first-parent", "--reverse", f"{good}..{bad}").split()
touch = [c for c in fp if git("diff", "--name-only", c + "^1", c, "--", "src", "include", "Makefile")]
print(f"first-parent {len(fp)}, touching src/include/Makefile {len(touch)}", flush=True)
lo, hi = -1, len(touch) - 1   # touch[hi] known bad (end); lo = good side
while hi - lo > 1:
    mid = (lo + hi) // 2; rec = test(touch[mid])
    k = mid
    while rec["verdict"] == "skip" and k < hi - 1: k += 1; rec = test(touch[k])
    if rec["verdict"] == "skip": print("all skipped between", touch[mid], touch[hi]); break
    if isbad(rec, crit): hi = k
    else: lo = k
print("CULPRIT", crit, touch[hi], git("log", "-1", "--format=%h %ad %an %s", "--date=short", touch[hi]), "parent", touch[hi] + "^1",
      "merge" if len(git("rev-list", "--parents", "-n1", touch[hi]).split()) > 2 else "single", flush=True)
