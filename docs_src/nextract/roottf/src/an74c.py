#!/usr/bin/env python3
"""Section 74: an72c.py (net min on the O horizon / whole soil, Aug-Aug, uptake partition, ORGN slope, gates) over the arm list of arms74.py; needs an74a.json. -> dataN2/an74c.json"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import arms74 as A
T = os.path.expanduser("~/tem-dev/hg_t2/"); t = open(T + "an72c.py").read()
a = 'for k, n in (("F1", "N2_T_RBLD_S1"), ("M1", "N2_T_INITM_P1S")):'; assert a in t
t = t.replace(a, "for k, n in A.SP.items():").replace('for k in ("F1", "M1"):', "for k in A.ALL:").replace("an72a.json", "an74a.json").replace("an72c.json", "an74c.json")
exec(compile(t, "an72c_mod", "exec"), {"__name__": "an74c", "A": A})
