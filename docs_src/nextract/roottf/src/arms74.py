"""ROOTTF (section 74) arm list: key -> (eq site, sp site). F1 reference first; INITA/INITM = the section 71/72 arms (no ROOTTF); RTF arms = this section."""
import os, json
ALL = {"F1": ("RBLD_F1", "N2_T_RBLD_S1"), "A1": ("INITA_P1", "N2_T_INITA_P1S"), "M1": ("INITM_P1", "N2_T_INITM_P1S")}
T = os.path.expanduser("~/tem-dev/hg_t2/sites2/")
for tag in ("A05", "M05", "A01", "A20", "M20", "A50"):
    if os.path.exists(T + f"N2_T_RTF_{tag}S/output/restart-sp.nc"): ALL[tag] = (f"RTF_{tag}", f"N2_T_RTF_{tag}S")
EQ = {k: v[0] for k, v in ALL.items()}; SP = {k: v[1] for k, v in ALL.items()}; KEYS = [k for k in ALL if k != "F1"]
