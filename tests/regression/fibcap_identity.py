#!/usr/bin/env python3
"""fibcap_identity.py: switch-off bit-identity check for model_settings.fibric_max_thick.

Runs a reference binary (A) and a candidate binary (B) on the same config/inputs in two sibling
run directories (equal-length paths, fixed environment as in run_case.py) and compares every output
file with identdir.py (NetCDF variable data byte for byte, total_runtime ignored; other files byte
for byte) and, in addition, reports the max |A - B| over all numeric variables (must be 0).

usage:
  fibcap_identity.py --bin-a A --bin-b B --config CFG --outdir OUT [--runmask RM] [--spec SPEC]
                     [--param-dir P] [--cwd DIR] [--ms-b '"fibric_max_thick": 0,'] -- <dvmdostem stage args>

  CFG      a dvmdostem config.js (comments allowed). output_dir, and if given output_spec_file,
           runmask_file and parameter_dir, are rewritten per run; relative input paths are resolved
           from --cwd (default: the directory holding CFG/..).
  --ms-b   text inserted at the start of B's "model_settings" block (e.g. an explicit
           '"fibric_max_thick": 0,' to show explicit-0 == key absent), A is never changed.
  OUT      new directory (must not exist).
Exit 0 = identical (files=N, diff=0, max|A-B| = 0), 1 = differences, 2 = a run failed.
"""
import argparse, json, os, re, subprocess, sys, shutil
from pathlib import Path
import numpy as np, netCDF4 as nc
sys.path.insert(0, str(Path(__file__).resolve().parent))
import identdir  # noqa: E402

ENV = {"PATH": "/usr/bin:/bin", "HOME": "/tmp", "LANG": "C", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
       "LD_LIBRARY_PATH": os.environ.get("REG_LD_LIBRARY_PATH", "/home/ejafarov/miniconda3/envs/dvmdostem-build/lib")}

def setval(txt, key, val):
    pat = re.compile(r'("%s"\s*:\s*)"[^"]*"' % re.escape(key))
    assert pat.search(txt), key
    return pat.sub(lambda m: m.group(1) + json.dumps(val), txt, count=1)

def maxabs(A, B):
    m = 0.0
    for f in sorted(Path(A).glob("*.nc")):
        g = Path(B) / f.name
        if not g.exists():
            continue
        with nc.Dataset(f) as x, nc.Dataset(g) as y:
            for v in x.variables:
                if v == "total_runtime" or v not in y.variables:
                    continue
                a = np.ma.filled(x.variables[v][:].astype("f8"), np.nan) if x.variables[v].dtype.kind in "fiu" else None
                if a is None:
                    continue
                b = np.ma.filled(y.variables[v][:].astype("f8"), np.nan)
                if a.shape != b.shape:
                    return float("inf")
                d = np.abs(a - b)
                d = d[~(np.isnan(a) & np.isnan(b))]
                if d.size:
                    m = max(m, float(np.nanmax(d)) if not np.isnan(d).any() else float("inf"))
    return m

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin-a", required=True); ap.add_argument("--bin-b", required=True)
    ap.add_argument("--config", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--runmask"); ap.add_argument("--spec"); ap.add_argument("--param-dir"); ap.add_argument("--cwd")
    ap.add_argument("--ms-b", default="")
    ap.add_argument("args", nargs=argparse.REMAINDER)
    o = ap.parse_args()
    args = [a for a in o.args if a != "--"]
    out = Path(o.outdir)
    if out.exists():
        sys.exit(f"{out} exists")
    cfg = Path(o.config).resolve()
    cwd = Path(o.cwd).resolve() if o.cwd else cfg.parent.parent
    txt0 = cfg.read_text()
    procs = {}
    for tag, binp in (("A", o.bin_a), ("B", o.bin_b)):
        d = (out / tag).resolve(); (d / "output").mkdir(parents=True)
        t = setval(txt0, "output_dir", str(d / "output") + "/")
        if o.runmask: t = setval(t, "runmask_file", str(Path(o.runmask).resolve()))
        if o.spec: t = setval(t, "output_spec_file", str(Path(o.spec).resolve()))
        if o.param_dir: t = setval(t, "parameter_dir", str(Path(o.param_dir).resolve()) + "/")
        if tag == "B" and o.ms_b:
            t, n = re.subn(r'("model_settings"\s*:\s*\{)', lambda m: m.group(1) + "\n    " + o.ms_b, t, count=1)
            assert n == 1
        (d / "config.js").write_text(t)
        cmd = [str(Path(binp).resolve())] + args + ["-f", str(d / "config.js"), "-l", "disabled", "--no-output-cleanup"]
        (d / "cmd.txt").write_text(" ".join(cmd) + "\n")
        procs[tag] = subprocess.Popen(cmd, cwd=cwd, env=ENV, stdin=subprocess.DEVNULL,
                                      stdout=open(d / "run.log", "w"), stderr=subprocess.STDOUT)
    rc = {k: p.wait() for k, p in procs.items()}
    rep = {"bin_a": o.bin_a, "bin_b": o.bin_b, "args": args, "ms_b": o.ms_b, "exit": rc}
    if any(rc.values()):
        rep["result"] = "RUN_FAILED"; print(json.dumps(rep)); (out / "report.json").write_text(json.dumps(rep, indent=1)); sys.exit(2)
    n, diffs = identdir.compare_dirs(out / "A" / "output", out / "B" / "output")
    nbyte = sum(1 for f in (out / "A" / "output").iterdir()
                if (out / "B" / "output" / f.name).exists() and f.read_bytes() == (out / "B" / "output" / f.name).read_bytes())
    m = maxabs(out / "A" / "output", out / "B" / "output")
    rep.update({"files": n, "diff": len(diffs), "first_diffs": diffs[:10], "files_byte_identical": nbyte, "max_abs_diff": m,
                "identical": (len(diffs) == 0 and m == 0.0)})
    (out / "report.json").write_text(json.dumps(rep, indent=1))
    print(f"files={n} diff={len(diffs)} byte_identical_files={nbyte}/{n} max_abs_diff={m} identical={rep['identical']}")
    sys.exit(0 if rep["identical"] else 1)

if __name__ == "__main__":
    main()
