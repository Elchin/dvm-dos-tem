#!/usr/bin/env python3
"""NORG (section 42): apply n_org_uptake (NORG_design.md) to a worktree. usage: apply_norg.py TREE [--dry]
Exact-anchor edits (each anchor must occur exactly once); copies include/NOrgUptake.h from the same dir."""
import sys, shutil
from pathlib import Path
T = Path(sys.argv[1]); DRY = "--dry" in sys.argv; HERE = Path(__file__).resolve().parent
files = {}
def get(p):
    if p not in files: files[p] = (T / p).read_text()
    return files[p]
def after(p, anchor, add, opt=False):
    t = get(p); n = t.count(anchor)
    if n != 1:
        if opt and n == 0: print(f"  skip (optional) {p}: {anchor[:50]!r}"); return
        raise SystemExit(f"{p}: anchor x{n}: {anchor[:80]!r}")
    files[p] = t.replace(anchor, anchor + add)
def before(p, anchor, add):
    t = get(p); n = t.count(anchor)
    if n != 1: raise SystemExit(f"{p}: anchor x{n}: {anchor[:80]!r}")
    files[p] = t.replace(anchor, add + anchor)
def repl(p, old, new):
    t = get(p); n = t.count(old)
    if n != 1: raise SystemExit(f"{p}: x{n}: {old[:80]!r}")
    files[p] = t.replace(old, new)

# ---- ModelData ----
after("include/ModelData.h", "  int n_uptake_shared_cap;\n",
"  // NORG (option d, NORG_design.md): model_settings.n_org_uptake (0 = off, default, bit-identical; 1 = organic-N uptake\n"
"  // from a derived labile organic-N pool, only with n_uptake_shared_cap 3 and n_extract_limiter 0) and\n"
"  // n_org_param_file (per-CMT block file, kept outside the repo parameters/). See NOrgUptake.h.\n"
"  int n_org_uptake = 0;\n  std::string n_org_param_file;\n")
has_lim = "n_extract_limiter" in get("include/ModelData.h")
lim_chk = ("    if (n_extract_limiter != 0) {\n"
           "      std::cerr << \"FATAL: model_settings n_org_uptake 1 cannot be combined with n_extract_limiter 1 (bulk-ORGN draw)\" << std::endl;\n"
           "      exit(EXIT_FAILURE);\n    }\n") if has_lim else ""
before("src/ModelData.cpp", "  n_netnmin_rescale_guard = controldata[\"model_settings\"].get(\"n_netnmin_rescale_guard\", 0).asInt();",
"  // NORG: n_org_uptake (0 = off, default) and n_org_param_file. Refs: see NOrgUptake.h.\n"
"  n_org_uptake = controldata[\"model_settings\"].get(\"n_org_uptake\", 0).asInt();\n"
"  n_org_param_file = controldata[\"model_settings\"].get(\"n_org_param_file\", \"\").asString();\n"
"  if (n_org_uptake < 0 || n_org_uptake > 1) {\n"
"    std::cerr << \"FATAL: model_settings n_org_uptake must be 0 (off) or 1 (organic-N uptake, NORG)\" << std::endl;\n"
"    exit(EXIT_FAILURE);\n  }\n"
"  if (n_org_uptake == 1) {\n"
"    if (n_uptake_shared_cap != 3) {\n"
"      std::cerr << \"FATAL: model_settings n_org_uptake 1 requires n_uptake_shared_cap 3 (NSTARVE)\" << std::endl;\n"
"      exit(EXIT_FAILURE);\n    }\n" + lim_chk +
"    if (n_org_param_file.empty()) {\n"
"      std::cerr << \"FATAL: model_settings n_org_uptake 1 requires n_org_param_file\" << std::endl;\n"
"      exit(EXIT_FAILURE);\n    }\n  }\n")

# ---- fluxes / BgcData ----
repl("include/fluxes.h", "  double nextract[MAX_SOI_LAY]; //all root N extraction from each soil layer\n\n  soi2veg_bgc() : innuptake(UIN_D), lnuptake(UIN_D), snuptakeall(UIN_D) {\n",
"  double nextract[MAX_SOI_LAY]; //all root N extraction from each soil layer\n"
"  double norguptake;                 // NORG: organic N uptake (incl. organic debt repayment), g/m2/time\n"
"  double nextract_org[MAX_SOI_LAY];  // NORG: organic N extraction from each soil layer (soil ORGN)\n\n"
"  soi2veg_bgc() : innuptake(UIN_D), lnuptake(UIN_D), snuptakeall(UIN_D), norguptake(0.0) {\n"
"    for (int i = 0; i < MAX_SOI_LAY; ++i) { nextract_org[i] = 0.0; }\n")
after("src/BgcData.cpp", "  y_soi2v.lnuptake  += m_soi2v.lnuptake;\n", "  y_soi2v.norguptake += m_soi2v.norguptake;   // NORG\n")
after("src/BgcData.cpp", "  y_soi2v.lnuptake   = 0.;\n", "  y_soi2v.norguptake = 0.;   // NORG\n")

# ---- Vegetation_Bgc ----
after("include/Vegetation_Bgc.h", "  void debtYearEnd(int ip);\n",
"  // NORG (model_settings.n_org_uptake 1, see NOrgUptake.h / NORG_design.md): Cohort sets norg_active, the cap\n"
"  // (this PFT's share of phi_max x LON, g/m2/month), the layer split and the parameters before the integration;\n"
"  // deltanfeed adds inup_org = min(getNuptakeOrg(), norg_cap) to innuptake; afterIntegration splits the actual\n"
"  // uptake by inup_min : inup_org into nextract (AVLN) and nextract_org (ORGN).\n"
"  static int n_org_uptake;\n"
"  static double norg_bf_tot, norg_repay_tot, norg_cut_tot;\n"
"  bool norg_active = false;\n"
"  double norg_a = 0.0, norg_knm = 10.0, norg_q10 = 2.0, norg_cap = 0.0, norg_frac[MAX_SOI_LAY] = {0.0};\n"
"  double inup_min = 0.0, inup_org = 0.0, norg_dem = 0.0;\n"
"  double norg_bf_yr = 0.0, norg_repay_yr = 0.0, norg_cum = 0.0;\n"
"  double getNuptakeOrg();\n")
after("src/Vegetation_Bgc.cpp", '#include "../include/DailyCSplit.h"\n', '#include "../include/NOrgUptake.h"   // NORG\n')
after("src/Vegetation_Bgc.cpp", "long long Vegetation_Bgc::ns_flag_count = 0;   // NSTARVE diagnostics\n",
"int Vegetation_Bgc::n_org_uptake = 0;   // NORG, default off\n"
"double Vegetation_Bgc::norg_bf_tot = 0.0, Vegetation_Bgc::norg_repay_tot = 0.0, Vegetation_Bgc::norg_cut_tot = 0.0;\n")
after("src/Vegetation_Bgc.cpp",
"      // For non-vascular plants innuptake is not influenced by soil\n      // available Nitrogen! Nothing to do...\n    }\n",
"    if (norg_active) {   // NORG: parallel organic-N uptake, bounded by this PFT's share of phi_max x LON\n"
"      inup_min = del_soi2v.innuptake;\n"
"      norg_dem = getNuptakeOrg();\n"
"      inup_org = (norg_dem < norg_cap) ? norg_dem : norg_cap;\n"
"      if (!(inup_org > 0.0)) { inup_org = 0.0; }\n"
"      del_soi2v.innuptake = inup_min + inup_org;\n"
"    }\n")
after("src/Vegetation_Bgc.cpp", "    double tempnuptake = bd->m_soi2v.snuptakeall+bd->m_soi2v.lnuptake;\n",
"    if (n_org_uptake == 1) {   // NORG: split the actual uptake into mineral (nextract) and organic (nextract_org)\n"
"      for (int il = 0; il < MAX_SOI_LAY; il++) { bd->m_soi2v.nextract_org[il] = 0.0; }\n"
"      bd->m_soi2v.norguptake = 0.0;\n"
"      if (norg_active) {\n"
"        double umin = tempnuptake, uorg = 0.0;\n"
"        norg::splitUptake(tempnuptake, inup_min, inup_org, umin, uorg);\n"
"        if (uorg > 0.0) {\n"
"          tempnuptake = umin;\n"
"          bd->m_soi2v.norguptake = uorg;\n"
"          for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) { bd->m_soi2v.nextract_org[il] = uorg * norg_frac[il]; }\n"
"        }\n      }\n    }\n")
before("src/Vegetation_Bgc.cpp", "double Vegetation_Bgc::getNuptake(const double & foliage, const double & raq10,",
"// NORG: organic-N uptake potential (g/m2/month), as getNuptake but on the root-zone LON / liq, with the soil-temperature\n"
"// Q10 factor (frozen layers 0, root-weighted) instead of raq10, kn_org = norg_knm * knuptake, times the access norg_a.\n"
"double Vegetation_Bgc::getNuptakeOrg() {\n"
"  double totrz = 0., meanrzksoil = 0., totrzliq = 0., totrzlon = 0., totfrootfrac = 0., ft = 0.;\n"
"  for (int il = 0; il < cd->m_soil.numsl; il++) {\n"
"    const double fr = cd->m_soil.frootfrac[il][ipft];\n"
"    if (fr > 0.) {\n"
"      totrz += cd->m_soil.dz[il];\n"
"      meanrzksoil += bd->m_soid.knmoist[il] * cd->m_soil.dz[il];\n"
"      totrzliq += ed->m_sois.liq[il];\n"
"      totrzlon += norg::lonLayer(bd->m_sois.orgn[il], bd->m_sois.rawc[il], bd->m_sois.soma[il], bd->m_sois.sompr[il], bd->m_sois.somcr[il]);\n"
"      totfrootfrac += fr;\n"
"      ft += fr * norg::tempFactor(ed->m_sois.ts[il], norg_q10);\n"
"    }\n  }\n"
"  if (totrz > 0.) { meanrzksoil /= totrz; }\n"
"  if (!(totfrootfrac > 0.)) { return 0.0; }\n"
"  ft /= totfrootfrac;\n"
"  const double f = norg::mmFactor(meanrzksoil, totrzlon, totrzliq, norg_knm * bgcpar.knuptake);\n"
"  const double u = norg_a * calpar.nmax * cd->m_vegd.ffoliage[ipft] * totfrootfrac * f * ft;\n"
"  return (u > 0.0) ? u : 0.0;\n}\n\n")

# ---- Soil_Bgc ----
after("include/Soil_Bgc.h", "  double rtnextract[MAX_SOI_LAY];  // root N extraction from each soil layer\n",
"  // NORG (n_org_uptake 1): organic N extraction from each layer's ORGN (bounded by phi_max x LON in Cohort; guarded\n"
"  // at ORGN here, norg_guard counts guard hits, expected 0).\n"
"  double rtnextract_org[MAX_SOI_LAY] = {0.0};\n")
after("include/Soil_Bgc.h", "  static int n_uptake_shared_cap;\n",
"  static int n_org_uptake;        // NORG (model_settings.n_org_uptake, default 0)\n  static long long norg_guard;    // NORG: soil-side guard hits (expected 0)\n")
after("src/Soil_Bgc.cpp", "int Soil_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)\n",
"int Soil_Bgc::n_org_uptake = 0;   // NORG, default off\nlong long Soil_Bgc::norg_guard = 0;\n")
before("src/Soil_Bgc.cpp", "    //soil liq. water controlling factor for soil N\n",
"    if (n_org_uptake == 1) {   // NORG: organic extraction from ORGN (see Soil_Bgc.h / NOrgUptake.h)\n"
"      for (int i=0; i<MAX_SOI_LAY; i++) { rtnextract_org[i] = 0.0; }\n"
"      for (int i=0; i<cd->m_soil.numsl && i<MAX_SOI_LAY; i++) {\n"
"        double x = fmax(0., bd->m_soi2v.nextract_org[i]);\n"
"        const double lim = fmax(0., bd->m_sois.orgn[i]);\n"
"        if (x > lim) { x = lim; ++norg_guard; }\n"
"        rtnextract_org[i] = x;\n"
"      }\n    }\n\n")
after("src/Soil_Bgc.cpp", "        del_sois.orgn[il] += bd->m_a2soi.orgninput;\n      }\n",
"      if (n_org_uptake == 1) { del_sois.orgn[il] -= rtnextract_org[il]; }   // NORG: organic N uptake\n")

# ---- Cohort ----
after("include/Cohort.h", '#include "Vegetation_Bgc.h"\n', '#include "NOrgUptake.h"   // NORG\n')
after("include/Cohort.h", "  double get_ndebt_pft(int ip) const { return vegbgc[ip].ndebt; }\n",
"  double get_norg_pft(int ip) const { return vegbgc[ip].norg_cum; }   // NORG\n  norg::Params norgp;   // NORG: this cohort's CMT block (have = false: inactive)\n")
after("src/Cohort.cpp", "  RestartData::nstarve_sidecar = (modeldatapointer->n_uptake_shared_cap == 3) ? 1 : 0;   // NSTARVE debt in a restart sidecar\n",
"  Vegetation_Bgc::n_org_uptake = modeldatapointer->n_org_uptake;   // NORG\n"
"  Soil_Bgc::n_org_uptake = modeldatapointer->n_org_uptake;         // NORG\n"
"  if (modeldatapointer->n_org_uptake == 1) {   // NORG: this CMT's block (none or all a_p = 0: inactive, legacy path)\n"
"    std::string nerr;\n"
"    const int nr = norg::parseCMT(modeldatapointer->n_org_param_file, temutil::cmtnum2str(cd.cmttype), norgp, nerr);\n"
"    if (nr < 0) { std::cerr << \"FATAL: n_org_param_file: \" << nerr << std::endl; exit(EXIT_FAILURE); }\n"
"    std::cerr << \"NORG: \" << temutil::cmtnum2str(cd.cmttype) << (norgp.have ? \" active\" : \" inactive (no block or all a_p = 0)\")\n"
"              << \" kn_mult=\" << norgp.kn_mult << \" q10=\" << norgp.q10 << \" phi=\" << norgp.phi << \" repay=\" << norgp.repay << std::endl;\n"
"  }\n")
before("src/Cohort.cpp", "  // vegetation BGC module calling\n  for (int ip=0; ip<NUM_PFT; ip++) {\n",
"  // NORG (n_org_uptake 1, see NOrgUptake.h): month-start LON, per-layer bound phi_max x LON and each PFT's share\n"
"  // (the soil state does not change during the PFT loop).\n"
"  const bool norg_on = (Vegetation_Bgc::n_org_uptake == 1 && norgp.have && md->get_nfeed());\n"
"  double norg_b[MAX_SOI_LAY] = {0.0}, norg_s[NUM_PFT * MAX_SOI_LAY] = {0.0};\n"
"  if (Vegetation_Bgc::n_org_uptake == 1) {\n"
"    for (int ip = 0; ip < NUM_PFT; ip++) { vegbgc[ip].norg_active = false; vegbgc[ip].inup_min = 0.0; vegbgc[ip].inup_org = 0.0; vegbgc[ip].norg_dem = 0.0; }\n"
"  }\n"
"  if (norg_on) {\n"
"    const int nl = std::min(cd.m_soil.numsl, (int)MAX_SOI_LAY);\n"
"    bool act[NUM_PFT]; double fr[NUM_PFT * MAX_SOI_LAY], tsl[MAX_SOI_LAY];\n"
"    for (int il = 0; il < nl; il++) {\n"
"      norg_b[il] = norgp.phi * norg::lonLayer(bdall->m_sois.orgn[il], bdall->m_sois.rawc[il], bdall->m_sois.soma[il], bdall->m_sois.sompr[il], bdall->m_sois.somcr[il]);\n"
"      tsl[il] = edall->m_sois.ts[il];\n"
"    }\n"
"    for (int ip = 0; ip < NUM_PFT; ip++) {\n"
"      act[ip] = (cd.m_veg.vegcov[ip] > 0.) && (cd.m_veg.nonvascular[ip] == 0);\n"
"      for (int il = 0; il < nl; il++) { fr[ip * nl + il] = cd.m_soil.frootfrac[il][ip]; }\n"
"    }\n"
"    norg::layerShares(NUM_PFT, nl, norgp.a, act, fr, tsl, norg_s);\n"
"    for (int ip = 0; ip < NUM_PFT; ip++) {\n"
"      if (!act[ip] || !(norgp.a[ip] > 0.0)) { continue; }\n"
"      double frac[MAX_SOI_LAY] = {0.0};\n"
"      const double cap = norg::pftCap(nl, ip, norg_s, norg_b, frac);\n"
"      vegbgc[ip].norg_active = true; vegbgc[ip].norg_cap = cap;\n"
"      vegbgc[ip].norg_a = norgp.a[ip]; vegbgc[ip].norg_knm = norgp.kn_mult; vegbgc[ip].norg_q10 = norgp.q10;\n"
"      for (int il = 0; il < MAX_SOI_LAY; il++) { vegbgc[ip].norg_frac[il] = (il < nl) ? frac[il] : 0.0; }\n"
"    }\n"
"  }\n\n")
after("src/Cohort.cpp", "      const int ns = nushare::scaleLayers(NUM_PFT, nl, ex2, b2, cut2);\n",
"      if (norg_on) {   // NORG (NORG_design.md section 5): organic per-layer bound, back-fill of the mineral cut, organic debt repayment\n"
"        double exo[NUM_PFT * MAX_SOI_LAY], co[NUM_PFT], rem[MAX_SOI_LAY];\n"
"        for (int ip = 0; ip < NUM_PFT; ip++) {\n"
"          co[ip] = 0.0;\n"
"          if (cut2[ip] > 0.0 && cd.m_veg.vegcov[ip] > 0.) { for (int il = 0; il < nl; il++) { bd[ip].m_soi2v.nextract[il] = ex2[ip * nl + il]; } }\n"
"          for (int il = 0; il < nl; il++) { exo[ip * nl + il] = (cd.m_veg.vegcov[ip] > 0.) ? bd[ip].m_soi2v.nextract_org[il] : 0.0; }\n"
"        }\n"
"        nushare::scaleLayers(NUM_PFT, nl, exo, norg_b, co);\n"
"        for (int il = 0; il < nl; il++) {\n"
"          rem[il] = norg_b[il];\n"
"          for (int ip = 0; ip < NUM_PFT; ip++) { if (exo[ip * nl + il] > 0.0) { rem[il] -= exo[ip * nl + il]; } }\n"
"          if (rem[il] < 0.0) { rem[il] = 0.0; }\n"
"        }\n"
"        for (int ip = 0; ip < NUM_PFT; ip++) {\n"
"          if (!(cd.m_veg.vegcov[ip] > 0.)) { continue; }\n"
"          Vegetation_Bgc &vb = vegbgc[ip];\n"
"          if (co[ip] > 0.0) { cut2[ip] += co[ip]; bd[ip].m_soi2v.norguptake -= co[ip]; Vegetation_Bgc::norg_cut_tot += co[ip]; }\n"
"          if (vb.norg_active) {\n"
"            double exl[MAX_SOI_LAY] = {0.0};\n"
"            if (cut2[ip] > 0.0) {   // back-fill: the plant keeps that N, now taken from soil ORGN instead of AVLN\n"
"              const double want = std::min(cut2[ip], std::max(0.0, vb.norg_dem - bd[ip].m_soi2v.norguptake));\n"
"              const double t = norg::draw(nl, ip, norg_s, rem, want, exl);\n"
"              cut2[ip] -= t; bd[ip].m_soi2v.norguptake += t; vb.norg_bf_yr += t; Vegetation_Bgc::norg_bf_tot += t;\n"
"            }\n"
"            if (norgp.repay == 1 && vb.ndebt > 0.0) {   // organic repayment of the NSTARVE debt (real soil N)\n"
"              const double t = norg::draw(nl, ip, norg_s, rem, vb.ndebt, exl);\n"
"              vb.ndebt -= t; vb.ndebt_repay_yr += t; bd[ip].m_soi2v.norguptake += t; vb.norg_repay_yr += t; Vegetation_Bgc::norg_repay_tot += t;\n"
"            }\n"
"            for (int il = 0; il < nl; il++) { exo[ip * nl + il] += exl[il]; }\n"
"          }\n"
"          for (int il = 0; il < nl; il++) { bd[ip].m_soi2v.nextract_org[il] = exo[ip * nl + il]; }\n"
"        }\n"
"      }\n")
after("src/Cohort.cpp", "          if (Vegetation_Bgc::n_uptake_shared_cap == 3) { vegbgc[ip].debtYearEnd(ip); }   // NSTARVE\n",
"          if (Vegetation_Bgc::n_org_uptake == 1 && norgp.have) {   // NORG yearly line (stderr)\n"
"            fprintf(stderr, \"NORG y=%ld ip=%d norg=%.6g bf=%.6g repay=%.6g uptake=%.6g ndebt=%.6g\\n\", vegbgc[ip].ndebt_year, ip,\n"
"                    bd[ip].y_soi2v.norguptake, vegbgc[ip].norg_bf_yr, vegbgc[ip].norg_repay_yr,\n"
"                    bd[ip].y_soi2v.snuptakeall + bd[ip].y_soi2v.lnuptake, vegbgc[ip].ndebt);\n"
"            vegbgc[ip].norg_cum += bd[ip].y_soi2v.norguptake; vegbgc[ip].norg_bf_yr = 0.0; vegbgc[ip].norg_repay_yr = 0.0;\n"
"          }\n")
after("src/Cohort.cpp", "  bdall->m_soi2v.lnuptake   = 0.;\n",
"  bdall->m_soi2v.norguptake = 0.;   // NORG\n  for (int il=0; il<MAX_SOI_LAY; il++) { bdall->m_soi2v.nextract_org[il] = 0.; }\n")
after("src/Cohort.cpp", "      bdall->m_soi2v.lnuptake += bd[ip].m_soi2v.lnuptake;\n",
"      bdall->m_soi2v.norguptake += bd[ip].m_soi2v.norguptake;   // NORG\n"
"      for (int il=0; il<cd.m_soil.numsl; il++) { bdall->m_soi2v.nextract_org[il] += bd[ip].m_soi2v.nextract_org[il]; }\n")
repl_opt_old = "    for (int il = 0; il < cd.m_soil.numsl; il++) { next += bdall->m_soi2v.nextract[il]; }\n"
if get("src/Cohort.cpp").count(repl_opt_old) == 1:
    after("src/Cohort.cpp", repl_opt_old,
          "    if (Vegetation_Bgc::n_org_uptake == 1) { for (int il = 0; il < cd.m_soil.numsl; il++) { next += bdall->m_soi2v.nextract_org[il]; } }   // NORG\n")

# ---- Runner: summary + NUPTAKEORG output ----
after("src/Runner.cpp", "    std::cerr << \" flags_total=\" << Vegetation_Bgc::ns_flag_count << std::endl;\n  }\n",
"  if (Vegetation_Bgc::n_org_uptake == 1) {   // NORG, stderr only (cumulative over the process)\n"
"    std::cerr << \"NORG summary: stage=\" << stage << \" norg_pft=\";\n"
"    for (int ip = 0; ip < NUM_PFT; ip++) { std::cerr << (ip ? \",\" : \"\") << this->cohort.get_norg_pft(ip); }\n"
"    std::cerr << \" backfill_tot=\" << Vegetation_Bgc::norg_bf_tot << \" repay_tot=\" << Vegetation_Bgc::norg_repay_tot\n"
"              << \" orgcut_tot=\" << Vegetation_Bgc::norg_cut_tot << \" soil_guard=\" << Soil_Bgc::norg_guard << std::endl;\n"
"  }\n")
R = get("src/Runner.cpp"); a = R.index("  //NUPTAKELAB\n"); b = R.index("  //NUPTAKEST\n")
blk = R[a:b]
for o, n in (("NUPTAKELAB", "NUPTAKEORG"), ("labnuptake", "orgnuptake"), ("lnuptake", "norguptake"), ("nuptakelab_", "nuptakeorg_")):
    blk = blk.replace(o, n)
blk = blk.replace("  //NUPTAKEORG\n", "  //NUPTAKEORG (NORG: organic N uptake, incl. organic debt repayment; 0 when n_org_uptake 0)\n", 1)
before("src/Runner.cpp", "  //NUPTAKEST\n", blk)
after("include/OutputHolder.h", "  std::vector<std::array<double, NUM_PFT>> nuptakelab_pft_for_output;\n",
"  std::vector<double> nuptakeorg_tot_for_output;   // NORG\n  std::vector<std::array<double, NUM_PFT>> nuptakeorg_pft_for_output;   // NORG\n")
S = get("config/output_spec.csv"); ln = [l for l in S.splitlines(True) if l.startswith("NUPTAKELAB,")]
assert len(ln) == 1, "spec NUPTAKELAB"
f = ln[0].split(","); f[0] = "NUPTAKEORG"; f[1] = "Organic N uptake by plants (NORG; incl. organic N-debt repayment)"
after("config/output_spec.csv", ln[0], ",".join(f))

if DRY:
    print("DRY OK", T, len(files), "files")
else:
    for p, t in files.items(): (T / p).write_text(t)
    shutil.copy2(HERE / "NOrgUptake.h", T / "include/NOrgUptake.h")
    print("APPLIED", T, len(files), "files + include/NOrgUptake.h")
