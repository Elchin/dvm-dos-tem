#!/usr/bin/env python3
"""Write a NORG CMT06 parameter file (outside repo parameters/). usage: mkpar.py OUT a_gram a_decid a_forb kn_mult q10 phi repay
PFT order CMT06: Decid Sedges Grasses Forbs Lichens Feather Sphag PFT7-9."""
import sys
from pathlib import Path
o, ag, ad, af, kn, q, phi, rp = sys.argv[1:9]
a = [ad, ag, ag, af, "0.0", "0.0", "0.0", "0.0", "0.0", "0.0"]
p = Path(o); assert not p.exists(), p; p.parent.mkdir(parents=True, exist_ok=True)
p.write_text("// NORG parameter file (section 42 run copy; not repo parameters/)\n"
             "// CMT06 // Wet sedge tundra // NORG screen setting\n"
             "//     Decid   Sedges  Grasses  Forbs  Lichens  Feather  Sphag  PFT7  PFT8  PFT9\n"
             f"{' '.join(a)} // a_p (access)\n{kn} // kn_mult\n{q} // q10_org\n{phi} // phi_max\n{rp} // n_org_repay\n")
print(p)
