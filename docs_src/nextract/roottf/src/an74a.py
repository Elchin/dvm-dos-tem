#!/usr/bin/env python3
"""Section 74: an65.py (sections 61-65 definitions, via the section 72 wrapper pattern) over the arm list of arms74.py. -> dataN2/an74a.json, an74eq.json"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import arms74 as A
T = os.path.expanduser("~/tem-dev/hg_t2/"); t = open(T + "src/grid/an65.py").read()
def R(a, b):
    global t; assert a in t, a[:70]; t = t.replace(a, b)
R('ARMS = [a for a in ("B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8") if os.path.exists(T + f"sites2/N2_T_GRID_{a}S/output/restart-sp.nc")]', f'ARMS = {A.KEYS!r}')
R('EQN = ["RBLD_F1"] + [f"GRID_{a}" for a in ARMS]; SPN = {"F1": "N2_T_RBLD_S1", **{a: f"N2_T_GRID_{a}S" for a in ARMS}}', f'EQN = {list(A.EQ.values())!r}; SPN = {A.SP!r}')
R('"RBLD_F1" if k == "F1" else f"GRID_{k}"', 'EQMAP[k]')
R("'RBLD_F1' if k == 'F1' else 'GRID_' + k", 'EQMAP[k]')
R('dataN2/an65eq.json', 'dataN2/an74eq.json'); R('dataN2/an65.json', 'dataN2/an74a.json')
exec(compile(t, "an65_mod", "exec"), {"EQMAP": A.EQ, "__name__": "an74a", "__file__": T + "src/grid/an65.py"})
