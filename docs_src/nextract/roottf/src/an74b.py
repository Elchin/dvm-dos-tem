#!/usr/bin/env python3
"""Section 74: an72b.py (layer C:N deep/shallow, AVLN by class, layer-count gate) over the arm list of arms74.py. -> dataN2/an74b.json"""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import arms74 as A
T = os.path.expanduser("~/tem-dev/hg_t2/"); t = open(T + "an72b.py").read()
a = 'for k, eq, sp in (("F1", "N2_T_RBLD_F1", "N2_T_RBLD_S1"), ("M1", "N2_T_INITM_P1", "N2_T_INITM_P1S")):'; assert a in t
t = t.replace(a, "for k, eq, sp in [(k, 'N2_T_' + A.EQ[k], A.SP[k]) for k in A.ALL]:").replace("dataN2/an72b.json", "dataN2/an74b.json")
exec(compile(t, "an72b_mod", "exec"), {"__name__": "an74b", "A": A})
