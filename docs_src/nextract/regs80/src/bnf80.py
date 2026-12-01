#!/usr/bin/env python3
"""§80 item 3 BNFRST: is the union build bit-identical to binP71 on TVC_Warming_nfeed (main stage, 75 yr, 1950-2024) when the BNF memory is not carried?
Run binR78 (c8c0abee...) on the main stage in a FRESH copy of the R2a main dir (regr78/U_OFF/main, config paths rewritten) with output/restart-tr.nc = the restart of the binP71 spin-up
(regr71/B/spin000/output/restart-sc.nc, which has no bnf_* variables = BNF memory not carried), same argv/env as tests/regression/run_case.py. Then compare all output files with binP71's main output (regr71/B/main/output).
CPU: run WALL and compare WALL booked in out/N2_T_R80_N_run.time / N_cmp.time (cap 0.02 core-h, guard on entry)."""
import sys, os, re, time, shutil, subprocess, json, hashlib
from pathlib import Path
H = Path.home() / "tem-dev/hg_t2"; O = H / "out"
def used(): return sum(float(re.findall(r"WALL=([\d.]+)", p.read_text())[-1]) for p in O.glob("N2_T_R80_N_*.time")) / 3600
assert used() < 0.012, "cap guard"
src = H / "regr78/U_OFF/main"; dst = H / "regr80/BNF_R/main"; ref = H / "regr71/B"
assert not dst.exists()
dst.parent.mkdir(parents=True)
shutil.copytree(src, dst, ignore=shutil.ignore_patterns("output")); (dst / "output").mkdir()
c = dst / "config/config.js"; t = c.read_text().replace(str(src), str(dst)); assert str(src) not in t; c.write_text(t)
rs = ref / "spin000/output/restart-sc.nc"; shutil.copy2(rs, dst / "output/restart-tr.nc")
meta = json.loads((H / "regr78/U_OFF/meta.json").read_text()); env = meta["env"]; b = str(H / "bins/binR78")
assert hashlib.md5(Path(b).read_bytes()).hexdigest() == meta["bin_md5"]
t0 = time.time()
with open(dst / "run.log", "w") as f:
    f.write(f"BIN={b} N=75\n"); f.flush()
    rc = subprocess.call([b, "-p", "0", "-e", "0", "-s", "0", "-t", "0", "-n", "75", "-f", "config/config.js", "-l", "disabled", "--no-output-cleanup"], cwd=dst, stdout=f, stderr=subprocess.STDOUT, env=env, stdin=subprocess.DEVNULL)
    f.write(f"EXIT_CODE={rc} SEC={time.time()-t0:.0f}\n")
(O / "N2_T_R80_N_run.time").write_text(f"WALL={time.time()-t0:.1f}\n"); print("run rc", rc, "wall %.1f" % (time.time() - t0)); assert rc == 0
t1 = time.time()
sys.path.insert(0, str(Path.home() / "tem-dev/nextract/wt/tests/regression")); from identdir import compare_dirs
nf, d = compare_dirs(ref / "main/output", dst / "output")
nonhg = [x for x in d if not x.startswith("HG")]
res = dict(files=nf, differing_files=len(d), differing_nonHG=nonhg, n_HG_differing=len(d) - len(nonhg), restart_used=str(rs), restart_sha_note="binP71 spin-up restart (no bnf_* variables)")
json.dump(res, open(H / "dataN80/bnfrst.json", "w"), indent=1, default=str)
(O / "N2_T_R80_N_cmp.time").write_text(f"WALL={time.time()-t1:.1f}\n"); print(json.dumps(res, indent=1, default=str)[:2500]); print("BNF used %.4f / 0.02" % used())
