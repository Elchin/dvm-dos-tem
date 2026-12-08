import json
from pathlib import Path
H = Path.home(); D = json.load(open(H / "tem-dev/hg_t2/regr129/an129b.json"))
KEYS = {"C0": "none (as written)", "nrf": "layer_n_remap_fix 1 → absent", "ncn": "n_cut_cn_neutral 1 → absent", "nnf": "soil_negpool_fix 1 → absent", "nou": "n_org_uptake 1 → absent", "nousc": "n_org_uptake 1 + n_uptake_shared_cap 3 → absent",
        "tfd": "thawfrac_decomp 1 → absent", "vrn": "veg_rm_n_release 1 → absent", "NB": "the nine: layer_n_remap_fix 1, n_cut_cn_neutral 1, n_org_uptake 1, n_uptake_shared_cap 3, rh_frozen_mode 0, soil_giveup_diag 1, soil_negpool_fix 1, thawfrac_decomp 1, veg_rm_n_release 1 → absent",
        "DC": "deep_carbon 1 → absent", "mws": "moss_water_scheme 1 → absent", "mtc": "moss_tc_scheme 2 → absent", "shc": "snowmelt_heat_cap 1 → absent", "rkh": "richards_ksat_harmonic 1 → absent", "rld": "richards_lowsat_deriv_fix 1 → absent",
        "tsx": "thermal_solver 1, moss_water_scheme 1, snowmelt_heat_cap 1 → absent", "TH": "thermal group: thermal_solver 1, moss_water_scheme 1, moss_tc_scheme 2, moss_dyn 0, snowmelt_heat_cap 1, richards_mass_guard 0, richards_sat_deriv_fix 0, richards_ksat_harmonic 1, richards_lowsat_deriv_fix 1 → absent",
        "LG": "all 28 keys of prepR78 NEW → absent (incl. deep_carbon, thermal group, eq_nunlim_years 0, energy_diag 1, thermokarst, fire fixes)"}
rows = ["| arm | change (key, as-written value → absent) | L4 N eq y1 → y100 (g) | L4 C:N y1 → y100 | N3 y1 → y100 (g) | N3 rate y1-50 / 50-100 (g/yr) | **L4 rate** (g/yr, vs ctl) | deeper N y1 → y100 (g) | NPP y51-100 (vs ctl) | dSOC y100 vs ctl (g C) | ALD (m) |", "|---|---|---|---|---|---|---|---|---|---|---|"]
for t in KEYS:
    r = D[t]; a, b = r["yearly"]["1"]["L4"], r["yearly"]["100"]["L4"]
    rows.append("| %s | %s | %.1f → %.1f | %.1f → %.1f | %.0f → %.0f | %.3f / %.3f | **%.3f** (%+.0f%%) | %.0f → %.0f | %.1f (%+.1f%%) | %+.0f | %.3f |" % (t, KEYS[t], a["N"], b["N"], a["CN"], b["CN"], r["N3"]["1"], r["N3"]["100"], r["rate_1_50"], r["rate_50_100"], r["L4_rate_1_100"], 100 * r["L4_rate_rel"], r["deepN_y1"], r["deepN_y100"], r["NPP_51_100"], 100 * r["NPP_rel"], r["SOC_rel_vs_ctl"], r["ALD_mean"]))
print("\n".join(rows))
