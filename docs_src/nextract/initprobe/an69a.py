#!/usr/bin/env python3
"""Section 69 INITPROBE analysis: an65.py (sections 61-65 definitions) run with the arm list F1 (RBLD_F1 / RBLD_S1) and P1 (INIT_P1 / INIT_P1S). -> dataN2/an69a.json, an69eq.json"""
import os
T = os.path.expanduser("~/tem-dev/hg_t2/"); t = open((T + "src/grid/an65.py") if os.path.exists(T + "src/grid/an65.py") else "/tmp/an65.py").read()
def R(a, b):
    global t; assert a in t, a[:70]; t = t.replace(a, b)
R('ARMS = [a for a in ("B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8") if os.path.exists(T + f"sites2/N2_T_GRID_{a}S/output/restart-sp.nc")]', 'ARMS = ["P1"]')
R('EQN = ["RBLD_F1"] + [f"GRID_{a}" for a in ARMS]; SPN = {"F1": "N2_T_RBLD_S1", **{a: f"N2_T_GRID_{a}S" for a in ARMS}}', 'EQN = ["RBLD_F1", "INIT_P1"]; SPN = {"F1": "N2_T_RBLD_S1", "P1": "N2_T_INIT_P1S"}')
R('"RBLD_F1" if k == "F1" else f"GRID_{k}"', '"RBLD_F1" if k == "F1" else f"INIT_{k}"')
R("'RBLD_F1' if k == 'F1' else 'GRID_' + k", "'RBLD_F1' if k == 'F1' else 'INIT_' + k")
R('dataN2/an65eq.json', 'dataN2/an69eq.json'); R('dataN2/an65.json', 'dataN2/an69a.json')
exec(compile(t, "an65_mod", "exec"), {"__name__": "an69a", "__file__": (T + "src/grid/an65.py") if os.path.exists(T + "src/grid/an65.py") else "/tmp/an65.py"})
