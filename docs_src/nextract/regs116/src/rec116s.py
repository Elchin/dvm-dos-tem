#!/usr/bin/env python3
"""§116: finish prep116s.py (it wrote inputs, params/norg/spec and config.js, then stopped at the record: n_org_param_file is under model_settings, not IO). Checks + record only."""
import json, hashlib
from pathlib import Path
H = Path.home(); T = H / "tem-dev/hg_t2"; dst = T / "sites2/N2_T_R116_T5_K"; I5 = T / "inputs_r116/toolik05"
assert not (dst / "r116_record.json").exists()
cfg = json.loads((dst / "config.js").read_text()); io = cfg["IO"]; ms = cfg["model_settings"]
s = json.dumps(cfg); assert "N2_T_R89_C_K" not in s and "toolik06" not in s, "stale path"
assert ms["n_org_param_file"] == str(dst / "norg/cmt_norg.txt"), ms.get("n_org_param_file")
import netCDF4 as nc, numpy as np
d = int(np.asarray(nc.Dataset(I5 / "drainage.nc")["drainage_class"][:])[0, 0])
rec = dict(site=dst.name, cmt=5, cell=[0, 0], drainage=d, inputs=str(I5), veg_md5=hashlib.md5((I5 / "vegetation.nc").read_bytes()).hexdigest(),
           norg="CMT05 block = CMT06 NORG screen setting (copy)", config_src="N2_T_R89_C_K/config.js (model_settings unchanged)",
           io={k: io.get(k) for k in ("parameter_dir", "hist_climate_file", "veg_class_file", "runmask_file", "output_dir", "restart_from", "output_spec_file")}, n_org_param_file=ms["n_org_param_file"])
json.dump(rec, open(dst / "r116_record.json", "w"), indent=1); print(json.dumps(rec)[:700])
