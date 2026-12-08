#!/usr/bin/env python3
"""§116 step 6 second CMT: site N2_T_R116_T5_K = CMT05 (tussock tundra) control spin-up at the Toolik grid cell (0,0).
Inputs: new dir hg_t2/inputs_r116/toolik05 = COPIES of cal-cmt06/j4/inputs/toolik06 (single-cell run mask, drainage 1, same climate/soil/CO2)
except vegetation.nc = COPY of the original demo-data Toolik 10x10 vegetation (cell (0,0) = CMT05). Config = COPY of the CK config
(N2_T_R89_C_K, all model_settings unchanged), input paths -> toolik05, restart_from "" (fresh pr+eq), own params/spec copies,
norg COPY with a CMT05 block = the CMT06 NORG screen setting (the run copy has CMT06 only). Refuses to overwrite."""
import json, re, shutil, hashlib
from pathlib import Path
H = Path.home(); T = H / "tem-dev/hg_t2"; S2 = T / "sites2"; src = S2 / "N2_T_R89_C_K"; dst = S2 / "N2_T_R116_T5_K"
I6 = H / "cal-cmt06/j4/inputs/toolik06"; I5 = T / "inputs_r116/toolik05"
DEMO = H / "tem-dev/nextract/wt/demo-data/cru-ts40_ar5_rcp85_ncar-ccsm4_toolik_field_station_10x10"
assert not dst.exists() and not I5.exists()
I5.mkdir(parents=True)
for f in I6.iterdir():
    if f.is_file(): shutil.copy2(f, I5 / f.name)
shutil.copy2(DEMO / "vegetation.nc", I5 / "vegetation.nc")
import netCDF4 as nc, numpy as np
v = np.asarray(nc.Dataset(I5 / "vegetation.nc")["veg_class"][:]); r = np.asarray(nc.Dataset(I5 / "run-mask.nc")["run"][:]); d = np.asarray(nc.Dataset(I5 / "drainage.nc")["drainage_class"][:])
assert v[0, 0] == 5 and r.sum() == 1 and r[0, 0] == 1, (v[0, 0], r.sum())
dst.mkdir(); shutil.copytree(src / "params", dst / "params"); shutil.copytree(src / "norg", dst / "norg"); shutil.copy2(src / "spec.csv", dst / "spec.csv")
p = dst / "norg/cmt_norg.txt"; L = p.read_text().splitlines(); assert L[1].startswith("// CMT06") and len([l for l in L if l.startswith("// CMT")]) == 1
blk = ["// CMT05 // Tussock tundra // S116 second-CMT test: copy of the CMT06 NORG screen setting"] + L[2:]
p.write_text("\n".join(L + blk) + "\n")
cfg = json.loads(re.sub(r"(?m)^\s*//.*$", "", (src / "config.js").read_text().replace(str(src), str(dst)).replace(str(I6), str(I5))))
io = cfg["IO"]; io["restart_from"] = ""; io["output_dir"] = str(dst / "output") + "/"
for k, val in io.items():
    if isinstance(val, str): assert str(src) not in val and str(I6) not in val, (k, val)
(dst / "output").mkdir(); (dst / "config.js").write_text(json.dumps(cfg, indent=2))
rec = dict(site=dst.name, cmt=5, cell=[0, 0], drainage=int(d[0, 0]), inputs=str(I5), veg_src=str(DEMO / "vegetation.nc"),
           veg_md5=hashlib.md5((I5 / "vegetation.nc").read_bytes()).hexdigest(), norg="CMT05 block = CMT06 NORG screen setting (copy)",
           config_src=str(src / "config.js"), io={k: io[k] for k in ("parameter_dir", "hist_climate_file", "veg_class_file", "runmask_file", "output_dir", "n_org_param_file", "output_spec_file")})
json.dump(rec, open(dst / "r116_record.json", "w"), indent=1); print(json.dumps(rec)[:600])
