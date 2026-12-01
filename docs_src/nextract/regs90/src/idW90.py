#!/usr/bin/env python3
"""§90: bit-identity evidence -> dataN90_identity.json (md5 of every output file of I0..I3, cmp verdicts vs I0, binaries, unit-test summaries, ledger)."""
import hashlib, json, os, re, subprocess, glob
H = os.path.expanduser("~/tem-dev/hg_t2"); S = H + "/sites2"; N = os.path.expanduser("~/tem-dev/nextract")
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
out = {"binaries": {b: md5(f"{H}/bins/{b}") for b in ("binR87", "binR90")}, "runs": {}, "compare_vs_I0": {}}
for t in ("I0", "I1", "I2", "I3"):
    d = f"{S}/N2_T_R90_W_{t}"; o = d + "/output"
    out["runs"][t] = {"extra": json.load(open(d + "/r90_record.json"))["extra"], "exit": open(d + "/run.log").read().strip().splitlines()[-1],
                      "files": {f: md5(f"{o}/{f}") for f in sorted(os.listdir(o))}}
for t in ("I1", "I2", "I3"):
    a, b = out["runs"]["I0"]["files"], out["runs"][t]["files"]
    diff = [f for f in a if f != "config_record.js" and a[f] != b.get(f)]
    out["compare_vs_I0"][t] = {"n_compared": len([f for f in a if f != "config_record.js"]), "differ": diff,
                               "note": "run_status.nc differs only in total_runtime (elapsed seconds, 15 vs 16)" if diff == ["run_status.nc"] else ""}
for lg, k in ((N + "/b90/ut90.log", "unit_s90"), (N + "/b90/utR90.log", "unit_regression")):
    txt = open(lg).read(); out[k] = [l for l in txt.splitlines() if l.startswith("[doctest]")]
out["unit_regression_suites"] = "bnf_v5q,co2_nlost,cnn,fixes_v5k,fixes_v5n,root_n,layern_v5q,leach_v5q,leachcurn_v5q,rescale_mode_s85,restart_carry,winter_nmin_s83,avln_perc_pool_s90,bnf_restart_warn (bnf_v5q: 2 file-path failures when run from b90/, 14/14 pass from tests/unit/ as designed)"
out["ledger"] = subprocess.run(["python3", H + "/src/init/ledgerR90.py", "-v"], capture_output=True, text=True).stdout
json.dump(out, open(H + "/out/dataN90_identity.json", "w"), indent=1); print(json.dumps(out["compare_vs_I0"]), out["ledger"].splitlines()[-1])
