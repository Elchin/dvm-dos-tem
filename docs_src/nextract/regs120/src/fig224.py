import numpy as np, netCDF4 as nc, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
S = "/home/ejafarov/tem-dev/hg_t2/sites2/N2_T_R120_"
def g(site, v, kind="yearly"):
    a = nc.Dataset(S + site + "/output/%s_%s_sc.nc" % (v, kind))[v][:]; return np.ma.filled(a.astype(float), np.nan)
def cn(site):
    c = g(site, "SHLWC").reshape(300, -1)[:, 0] + g(site, "DEEPC").reshape(300, -1)[:, 0]; ty = g(site, "LAYERTYPE").reshape(300, 22); n = np.where((ty >= 0) & (ty <= 2), g(site, "ORGN").reshape(300, 22), 0).sum(1); return c / n
def npp(site): return g(site, "NPP", "monthly").reshape(300, 12, -1).sum((1, 2))
A = {"REF0 (S21H record, diag only)": "T_REF0", "REF (+F1-F5)": "T_REF", "RI (+d2m mode 2 t25, reinit 55)": "T_RI", "REF + deep_carbon 1 (explor.)": "D_REFDC", "RI + deep_carbon 1 (explor.)": "D_RIDC"}
col = ["0.55", "tab:blue", "tab:red", "tab:green", "tab:orange"]; sty = ["-", "-", "--", "-", "--"]
fig, ax = plt.subplots(2, 2, figsize=(13, 8.6)); fig.suptitle("§120  HPC S21H (Havikpak, CMT01): RI at the second site, 300 sc years from the S21H restart (binR117)", fontsize=11)
a = ax[0, 0]
for (k, s), c, ls in zip(A.items(), col, sty): a.plot(np.arange(1, 301), cn(s), ls, color=c, lw=1.6 if "RI" in k else 1.2, label=k)
a.axhspan(36, 79, color="k", alpha=0.06); a.text(2, 37, "Toolik band 36-79 (not defined at HPC)", fontsize=7); a.set_xlabel("year of the continuation"); a.set_ylabel("organic C:N, (SHLWC+DEEPC)/ORGN(organic-type layers)"); a.legend(fontsize=7, loc="upper right"); a.set_title("(a) organic C:N: RI = REF to the last bit (record arms)", fontsize=9)
a = ax[0, 1]; x = np.arange(3); w = 0.2
rec = [(48.1, 37.8, 29.5), (48.1, 37.8, 29.5), (48.1, 37.8, 29.5), (64.5, 53.1, 30.1), (64.8, 53.4, 30.2)]
for i, ((k, s), c) in enumerate(zip(A.items(), col)): a.bar(x + (i - 2) * w, rec[i], w, color=c, label=k if False else None)
a.set_xticks(x); a.set_xticklabels(["L1 (fibric)", "L2 (fibric)", "L3 (humic)"]); a.set_ylabel("layer C:N at year 300"); a.set_title("(b) layer C:N, year 300 (same colours as a)", fontsize=9)
a = ax[1, 0]; lab = ["NPP", "uptake", "org C:N", "org AVLN\n(ug/g)"]
rec_ = [0, 0, 0, 0]; dcn = (npp("D_RIDC")[200:].mean() / npp("D_REFDC")[200:].mean() - 1) * 100
dc = [dcn, -0.699, 0.295, -2.27]   # uptake a_dU_rel, b and c ratios from an102 y201-300 (DC): -0.0070, 1.00295, 0.97728
a.bar(np.arange(4) - 0.18, rec_, 0.36, color="tab:red", label="record arms, RI vs REF (all exactly 0)"); a.bar(np.arange(4) + 0.18, dc, 0.36, color="tab:orange", label="exploratory deep_carbon 1, RI vs REF")
a.axhline(0, color="k", lw=0.6); a.set_xticks(np.arange(4)); a.set_xticklabels(lab); a.set_ylabel("RI minus REF, %  (y201-300)"); a.legend(fontsize=7); a.set_title("(c) carry criteria: nothing improves (uptake -0.7%, C:N +0.3%, org AVLN -2.3% = neutral)", fontsize=8)
a = ax[1, 1]; a.axis("off")
T = ["Why RI is inert at the S21H record:",
     "- org re-init adds 0 g N: organic C:N 29-48 is already <= 55 (it never lowers).",
     "- d2m respire (mode 2, target 25) acts only inside deepCarbonTransfer;",
     "  the S21H record has no deep_carbon (binary default 0, legacy burial).",
     "  Probe: target 5 for 300 yr gives a restart bit-identical to REF (md5 0ab58614...).",
     "- REF vs REF0 (F1-F5 only): differences 1e-7 relative (float noise).",
     "- K0: binR117 switches-off vs existing S21H base output (binT): 0 of 748 variables differ.",
     "- chain S150 + E150 vs single 300: restart bit-identical; sidecars in output/.",
     "Exploratory deep_carbon 1 (not the record): RI vs REF NPP -0.3%, uptake -0.7%,",
     "  org C:N +0.3% (bulk 33.9 -> 34.1), carried False."]
a.text(0, 1, "\n".join(T), va="top", fontsize=8.2, family="monospace")
plt.tight_layout(rect=(0, 0, 1, 0.96)); plt.savefig("/home/ejafarov/tem-dev/nextract/wt/docs_src/figures_hg_t2/hg_t2_fig224_hpc_ri_second_site.png", dpi=130); print("ok", dcn)
