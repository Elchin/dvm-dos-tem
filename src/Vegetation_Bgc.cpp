/*
Notes from C. Tucker, Feb 2015

baseline on does not result in N loss.... This might be a useful way to deal
with nonvascular N input, alternately it might be indicate a problem in the
nitrogen cycle.

A fix to this problem is proposed, ie, offfpen ncycle..., so right now, the
minimum change will be best....

TEM6 does this, but dealing with nfixation, emissions, etc, is upcoming

Continue to deal with this as a closed N cycle, give nonvascular plants priority
in N uptake over soil.
*/


/*
 * Vegetation_Bgc.cpp
 *
 * Purpose: Calculating (IN)GPP, (IN)NPP, RM, RG, N UPTAKE
 *            and resulted C & N changes
 *
 * History:
 *   June 28, 2011, by F.-M. Yuan:
 *     (1) Recoding based on DOS-TEM's code;
 *     (2) Multiple vegetation C&N pools added for DVM
 *
 * Important:
 *   (1) Parameters are read from 'CohortLookup.cpp', and set to
 *       'bgcpar' (struct:: vegpar_bgc)
 *
 *   (2) Calibrated Parameters are also read from 'CohortLookup.cpp'
 *       initially, and set to 'calpar' (strut:: vegpar_cal)
 *
 *   (3) The calculation is for ONE PFT only, so when calling it must
 *       be set the important index:
 *          pfttype
 *
 *   (4) FIVE (5) data pointers must be initialized by calling
 *       corresponding 'set...' methods
 *          chtlu, ed, bd, sb, fd
 *
 *   (5) all calculations are NOT 'fpc' adjusted - so, the
 *       unit is PER projected ground
 *
 */

#include "../include/TEMLogger.h"
#include "../include/TEMUtilityFunctions.h"

#include "../include/Vegetation_Bgc.h"
#include "../include/NUptakeShare.h"   // NEXTRACT2 (v2)
#include <iostream>   // NSTARVE yearly lines
#include "../include/DailyCSplit.h"
#include "../include/NOrgUptake.h"   // NORG

extern src::severity_logger< severity_level > glg;

long long Vegetation_Bgc::ns_flag_count = 0;   // NSTARVE diagnostics
int Vegetation_Bgc::n_org_uptake = 0;   // NORG, default off
double Vegetation_Bgc::norg_bf_tot = 0.0, Vegetation_Bgc::norg_repay_tot = 0.0, Vegetation_Bgc::norg_cut_tot = 0.0;
int Vegetation_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)
double Vegetation_Bgc::roottf_access = 0.0, Vegetation_Bgc::roottf_fthaw_min = 0.05, Vegetation_Bgc::roottf_liq_min = 1.0;   // ROOTTF (off)
int Vegetation_Bgc::roottf_pft_mask = 6;
int Vegetation_Bgc::veg_rm_n_release = 0;      // section 50, default off (legacy)
int Vegetation_Bgc::n_cut_cn_neutral = 0;      // section 52, default off (legacy)
bool Vegetation_Bgc::cnn_diag = false;
double Vegetation_Bgc::cutCNNeutral(int sw, const double s0[], const double s1[], const double c2n[], double frg, int n,
                                    double c[], double npp[], double gpp[], double rg[], double nneut[]) {   // see .h
  if (sw != 1) { return 0.0; }
  double tot = 0.0;
  for (int i = 0; i < n; i++) {
    nneut[i] = 0.0;
    const double dn = s0[i] - s1[i];
    if (!(dn > 0.0) || !(c2n[i] > 0.0)) { continue; }
    double dc = dn * c2n[i];
    if (dc > npp[i]) { dc = (npp[i] > 0.0) ? npp[i] : 0.0; }
    if (dc > c[i]) { dc = (c[i] > 0.0) ? c[i] : 0.0; }
    if (!(dc > 0.0)) { continue; }
    double drg = frg * dc;
    if (drg > rg[i]) { drg = (rg[i] > 0.0) ? rg[i] : 0.0; }
    c[i] -= dc; npp[i] -= dc; rg[i] -= drg; gpp[i] -= dc + drg;
    nneut[i] = dc / c2n[i]; tot += dc;
  }
  return tot;
}
void Vegetation_Bgc::cnnYearEnd(int ip) {   // section 52 yearly stderr line (switch on, or env CNN_DIAG)
  const double cflux = bd->y_a2v.nppall - bd->y_v2soi.ltrfalcall - bd->y_v2soi.mossdeathc;
  const double cres = cnn_have0 ? (bd->y_vegs.call - cnn_call0) - cflux : 0.0;
  const double gres = bd->y_a2v.gppall - bd->y_v2a.rmall - bd->y_v2a.rgall - bd->y_a2v.nppall;
  fprintf(stderr, "CNN y=%ld ip=%d strncut=%.9g nneut=%.9g crem=%.9g cres=%.9g gres=%.9g have0=%d\n", ndebt_year, ip,
          cnn_strn_yr, cnn_nneut_yr, cnn_crem_yr, cres, gres, cnn_have0 ? 1 : 0);
  cnn_call0 = bd->y_vegs.call; cnn_have0 = true; cnn_strn_yr = 0.0; cnn_nneut_yr = 0.0; cnn_crem_yr = 0.0;
}
double Vegetation_Bgc::rmNRelease(int sw, const double npp[], const double c[], const double strn[], const double nin[],
                                  double nresorb[], int n) {   // veg_rm_n_release, see Vegetation_Bgc.h
  if (sw != 1) { return 0.0; }
  double tot = 0.0;
  for (int i = 0; i < n; i++) {
    if (npp[i] < 0.0 && c[i] > 0.0 && strn[i] > 0.0) {
      double rel = -npp[i] * strn[i] / c[i];
      const double cap = strn[i] + nin[i];
      if (!(cap > 0.0)) { rel = 0.0; } else if (rel > cap) { rel = cap; }
      nresorb[i] += rel; tot += rel;
    }
  }
  return tot;
}
long long Vegetation_Bgc::sc_months = 0, Vegetation_Bgc::sc_bound_months = 0;
double Vegetation_Bgc::sc_demand_total = 0.0, Vegetation_Bgc::sc_alloc_total = 0.0;

// NEXTRACT (c): see Vegetation_Bgc.h / NUptakeShare.h.
double Vegetation_Bgc::sharedCapDemand(double w[]) {
  for (int il = 0; il < MAX_SOI_LAY; il++) { w[il] = 0.0; }
  double d = 0.0;
  if (cd->m_veg.nonvascular[ipft] == 0) {
    d = getNuptake(cd->m_vegd.ffoliage[ipft], getRaq10(ed->m_atms.ta), bgcpar.knuptake, calpar.nmax);
    for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) { w[il] = fracnuptake[il]; }
  } else {
    if (n_nonvasc_extract != 1) { return -1.0; }
    d = calpar.nmax * cd->m_vegd.ffoliage[ipft];
    double ws = 0.0;
    for (int pass = 0; pass < 2 && ws <= 0.; pass++) {
      for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) {
        w[il] = 0.;
        if ((pass == 1 || cd->m_soil.type[il] <= 1) && bd->m_sois.avln[il] > 0. && ed->m_sois.liq[il] > 0.) {
          w[il] = bd->m_sois.avln[il] * ed->m_sois.liq[il];
        }
        ws += w[il];
      }
    }
  }
  return (d > 0.0) ? d : 0.0;
}

void Vegetation_Bgc::applyUptakeCut(double cut) {  // NEXTRACT2 (v2), see Vegetation_Bgc.h / NUptakeShare.h
  if (!(cut > 0.0)) { return; }
  const bool cnn = (n_cut_cn_neutral == 1 || cnn_diag);   // section 52
  double cnn_s0[NUM_PFT_PART];
  if (cnn) { for (int i = 0; i < NUM_PFT_PART; i++) { cnn_s0[i] = bd->m_vegs.strn[i]; } }
  if (n_uptake_shared_cap == 3) {   // NSTARVE: bounded debit, unpaid rest -> N debt
    double smin[NUM_PFT_PART], taken = 0.0;
    strnMin(smin);
    const double r = nushare::debitBounded(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, smin, NUM_PFT_PART, nushare::NS_LABN_FLOOR, taken);
    ndebt += r; ndebt_borrow_yr += r;
  } else {
  nushare::debitUptake(cut, bd->m_vegs.labn, bd->m_soi2v.lnuptake, bd->m_vegs.strn, bd->m_soi2v.snuptake, NUM_PFT_PART);
  }
  if (cnn) {   // section 52: n_cut_cn_neutral (diag accumulation also with the switch off under CNN_DIAG)
    double nneut[NUM_PFT_PART] = {0.0};
    for (int i = 0; i < NUM_PFT_PART; i++) { const double d = cnn_s0[i] - bd->m_vegs.strn[i]; if (d > 0.0) { cnn_strn_yr += d; } }
    if (n_cut_cn_neutral == 1) {
      const double crem = cutCNNeutral(1, cnn_s0, bd->m_vegs.strn, bgcpar.c2neven, calpar.frg, NUM_PFT_PART,
                                       bd->m_vegs.c, bd->m_a2v.npp, bd->m_a2v.gpp, bd->m_v2a.rg, nneut);
      if (crem > 0.0) {
        cnn_crem_yr += crem;
        bd->m_vegs.call = 0.; bd->m_a2v.nppall = 0.; bd->m_a2v.gppall = 0.; bd->m_v2a.rgall = 0.;
        for (int i = 0; i < NUM_PFT_PART; i++) {
          cnn_nneut_yr += nneut[i];
          bd->m_vegs.call += bd->m_vegs.c[i]; bd->m_a2v.nppall += bd->m_a2v.npp[i];
          bd->m_a2v.gppall += bd->m_a2v.gpp[i]; bd->m_v2a.rgall += bd->m_v2a.rg[i];
        }
      }
    }
  }
  bd->m_vegs.strnall = 0.;
  bd->m_soi2v.snuptakeall = 0.;
  for (int i = 0; i < NUM_PFT_PART; i++) {
    bd->m_vegs.strnall += bd->m_vegs.strn[i];
    bd->m_soi2v.snuptakeall += bd->m_soi2v.snuptake[i];
  }
  bd->m_vegs.nall = bd->m_vegs.strnall + bd->m_vegs.labn;
}

void Vegetation_Bgc::strnMin(double smin[]) const {   // NSTARVE: structural-N floor c_i / (3 c2neven_i)
  for (int i = 0; i < NUM_PFT_PART; i++) { smin[i] = nushare::strnMinPart(bd->m_vegs.c[i], bgcpar.c2neven[i]); }
}
void Vegetation_Bgc::repayDebt() {   // NSTARVE: repay from N above the floors, before the month's cut
  if (!(ndebt > 0.0)) { return; }
  double smin[NUM_PFT_PART];
  strnMin(smin);
  ndebt_repay_yr += nushare::repayDebt(ndebt, bd->m_vegs.labn, bd->m_vegs.strn, smin, NUM_PFT_PART, nushare::NS_LABN_FLOOR);
  bd->m_vegs.strnall = 0.;
  for (int i = 0; i < NUM_PFT_PART; i++) { bd->m_vegs.strnall += bd->m_vegs.strn[i]; }
  bd->m_vegs.nall = bd->m_vegs.strnall + bd->m_vegs.labn;
}
void Vegetation_Bgc::debtYearEnd(int ip) {   // NSTARVE: yearly trajectory (stderr) and the 10-year growth flag
  ++ndebt_year;
  if (nushare::debtGrowthFlag(ndebt, ndebt_lastyr, ndebt_grow_years, ndebt_flagged, 10)) {
    ++ns_flag_count;
    std::cerr << "NSTARVE WARNING: PFT " << ip << " N debt grew 10 consecutive years (year " << ndebt_year
              << ", ndebt=" << ndebt << " g/m2); flagged, not capped" << std::endl;
  }
  std::cerr << "NSTARVE y=" << ndebt_year << " ip=" << ip << " ndebt=" << ndebt << " borrow=" << ndebt_borrow_yr
            << " repay=" << ndebt_repay_yr << " grow_years=" << ndebt_grow_years << " flagged=" << ndebt_flagged << std::endl;
  ndebt_borrow_yr = 0.0; ndebt_repay_yr = 0.0;
}

Vegetation_Bgc::Vegetation_Bgc() {
  bgcpar.dc2n = 0.000519;
  //increase of c:n = 0.176 if the nitrogen of veg is
  //  decreased by 15% per doubling of co2
  //proportional change in c:n per change co2
  //0.15 increase in C:N with double co2
};

Vegetation_Bgc::~Vegetation_Bgc() {
};

//Yuan: the parameterization and initialization is done for one PFT
//set the bgc parameters from inputs
void Vegetation_Bgc::initializeParameter() {
  BOOST_LOG_SEV(glg, info) << "Initializing parameters in Vegetation_Bgc from chtlu (CohortLookup) values.";
  bgcpar.kc      = chtlu->kc[ipft];
  bgcpar.ki      = chtlu->ki[ipft];
  bgcpar.tmin    = chtlu->tmin[ipft];
  bgcpar.toptmin = chtlu->toptmin[ipft];
  bgcpar.toptmax = chtlu->toptmax[ipft];
  bgcpar.tmax    = chtlu->tmax[ipft];
  bgcpar.raq10a0 = chtlu->raq10a0[ipft];
  bgcpar.raq10a1 = chtlu->raq10a1[ipft];
  bgcpar.raq10a2 = chtlu->raq10a2[ipft];
  bgcpar.raq10a3 = chtlu->raq10a3[ipft];
  bgcpar.knuptake = chtlu->knuptake[ipft];

  for (int i=0; i<NUM_PFT_PART; i++) {
    bgcpar.cpart[i]   = chtlu->cpart[i][ipft];
  }

  bgcpar.c2na = chtlu->c2na[ipft];

  for (int i=0; i<NUM_PFT_PART; i++) {
    bgcpar.c2nb[i]   = chtlu->c2nb[i][ipft];
    bgcpar.c2neven[i] = chtlu->initc2neven[i][ipft];
    bgcpar.c2nmin[i] = chtlu->c2nmin[i][ipft];
  }

  bgcpar.labncon = chtlu->labncon[ipft];
  // Calibrated parameters for vegetation BGC
  calpar.cmax = chtlu->cmax[ipft];
  calpar.nmax = chtlu->nmax[ipft];

  for (int i=0; i<NUM_PFT_PART; i++) {
    calpar.cfall[i] = chtlu->cfall[i][ipft];
    calpar.nfall[i] = chtlu->nfall[i][ipft];
  }

  calpar.kra = chtlu->kra[ipft];

  for (int i=0; i<NUM_PFT_PART; i++) {
    calpar.krb[i] = chtlu->krb[i][ipft];
  }

  calpar.frg = chtlu->frg[ipft];

}

// set the initial states from inputs
void Vegetation_Bgc::initializeState() {
  double totvegn = 0.;

  for (int i=0; i<NUM_PFT_PART; i++) {
    bd->m_vegs.c[i]    = chtlu->initvegc[i][ipft];
    // Save five percent of structural nitrogen for labile. See below.
    bd->m_vegs.strn[i] = chtlu->initvegn[i][ipft]*0.95;
    totvegn += chtlu->initvegn[i][ipft];
  }

  bd->m_vegs.labn  = totvegn*0.05;// Use the reserved five percent of str N
  bd->m_vegs.deadc = chtlu->initdeadc[ipft];
  bd->m_vegs.deadn = chtlu->initdeadn[ipft];
  //
  bd->m_vegs.call    = 0.;
  bd->m_vegs.strnall = 0.;

  for (int i=0; i<NUM_PFT_PART; i++) {
    bd->m_vegs.call += bd->m_vegs.c[i];

    if(nfeed) {
      bd->m_vegs.strnall += bd->m_vegs.strn[i];
    }
  }

  if (nfeed) {
    bd->m_vegs.nall = bd->m_vegs.strnall + bd->m_vegs.labn;
  }
};

//set the initial states from restart inputs
void Vegetation_Bgc::set_state_from_restartdata(const RestartData & rdata) {
  for (int i=0; i<NUM_PFT_PART; i++) {
    bd->m_vegs.c[i]    = rdata.vegc[i][ipft];
    bd->m_vegs.strn[i] = rdata.strn[i][ipft];
    bgcpar.c2neven[i] = rdata.vegC2N[i][ipft];
  }

  bd->m_vegs.labn = rdata.labn[ipft];
  bd->m_vegs.deadc = rdata.deadc[ipft];
  bd->m_vegs.deadn = rdata.deadn[ipft];
  //
  bd->m_vegs.call    = 0.;
  bd->m_vegs.strnall = 0.;

  for (int i=0; i<NUM_PFT_PART; i++) {
    bd->m_vegs.call += bd->m_vegs.c[i];

    if(nfeed) {
      bd->m_vegs.strnall += bd->m_vegs.strn[i];
    }
  }

  if (nfeed) {
    bd->m_vegs.nall = bd->m_vegs.strnall + bd->m_vegs.labn;
  }
};

//Yuan: the calculation is done for PFTs one by one
void Vegetation_Bgc::prepareIntegration(const bool &nfeedback) {
  //option of N module
  this->set_nfeed(nfeedback);
  //canopy conductance for GPP
  double pet = ed->m_l2a.pet;    //

  if (pet<=0.0) {
    pet = 0.0001;
  }

  double eet = ed->m_l2a.eet;    //
  bd->m_vegd.gv = getGV(eet,  pet);

  /// Calculate the average of the 10 previous optimum temperatures. The optimum 
  /// temperature is used to find the scalar factor in the GPP calculation.
  /// The optimun temperature should be updated in the phenology function.
  ///
  /// The optimum temperature is set to be the month of maximum leaf area, and is used to 
  /// allow for local adaptation/acclimation of photosynthesis. This allows the vegetation
  /// to optimize the temperature response of photosynthesis for each grid cell based on the 
  /// month of maximum leaf area for that grid cell. A.D. McGuire thinks we first introduced
  /// this into TEM 4.0, but it wasn't fully described until the publication of an application
  /// of TEM 4.1 in Tian et al. (1999). See the paragraph that spans pages 445-446 
  /// in the appendix of that paper.
  /// 
  /// Ref:
  /// H. Tian, J. M. Melillo, D. W. Kicklighter, A. D. McGuire & J. Helfrich (1999) 
  /// The sensitivity of terrestrial carbon storage to historical climate variability and 
  /// atmospheric CO2 in the United States, Tellus B: Chemical and Physical Meteorology, 51:2,
  /// 414-452, DOI: 10.3402/tellusb.v51i2.16318

  double prvtopt = 0.0;
  deque<double> toptdeque = cd->toptque[ipft];
  int recnum=toptdeque.size();
  if (recnum>0) {
    for(int i=0; i<recnum; i++) {
      prvtopt += toptdeque[i]/recnum;
    }
  } else {  // no previous year 'topt'
    prvtopt = (bgcpar.tmin+bgcpar.tmax)/2.;
  }

  // Now that we have the average of the previous optimum temps, get the factor.
  bd->m_vegd.ftemp = getTempFactor4GPP(ed->m_atms.ta, prvtopt);
  prvtopt_used = prvtopt; // v5p: copy for the daily_c_split weights (output only)

  // temperature factor for plant respiration
  bd->m_vegd.raq10 = getRaq10(ed->m_atms.ta);

  // dleafc is for "delta" or "difference"
  // this is the difference between the yearly maximum leaf biomass
  // (potentially affected by drought) and the (current) monthly value of
  // leaf biomass.

  // leaf C requirement for growth, used to dynamically determine C allocation
  // yearly max. leaf C, adjusted by seasonal foliage growth index 'fleaf'
  dleafc = cd->m_vegd.maxleafc[ipft] * cd->m_vegd.fleaf[ipft];

  // C requirement of foliage growth at current timestep
  dleafc -= bd->m_vegs.c[I_leaf];
  dleafc = fmax(0.0, dleafc);
  // litter-falling seasonal adjustment

  //previous 10 year mean of growing season degree-day, using for
  //  normalizing current growing period needed for litterfalling
  double prvttime = 0.0;

  deque<double> ttimedeque = cd->prvgrowingttimeque[ipft];
  recnum=ttimedeque.size();

  if (recnum>0) {
    for(int i=0; i<recnum; i++) {
      prvttime += ttimedeque[i]/recnum;
    }
  } else {  //no previous year 'ttime'
    prvttime = (bgcpar.tmin+bgcpar.tmax)/2.;
  }

  /*TUCKER FEB 2015: some of the logic behind the functional type and temporal 
    adjustment of litterfall appears to be faulty. For now, simplifying model
    so that litterfall == cfall * vegc, for annual plants, cfall for all 
    components = 0.083 (= 1 per year), for deciduous plants, cfall for leaves
    = 0.083. These values are set in cmt_calparbgc.txt. No values should exceed 0.083.
  for (int i=0; i<NUM_PFT_PART; i++) {
    //assuming 'calpar.cfall' is the max. monthly fraction,
    //  we need to modify them for specific PFT types
    if (cd->m_veg.ifdeciwoody[ipft]) {
      //for deciduous woody species, leaf max. falling fraction is 1.0;
      //  stem/root will take the calibrated.
      calpar.cfall[I_leaf] = 1.0;
      calpar.nfall[I_leaf] = 1.0;
    }

    if (!cd->m_veg.ifperenial[ipft]) {
      //for annual species, leaf/stem/root max. falling/dying fraction is 1.0,
      //  no matter what calibrated
      calpar.cfall[i] = 1.0;
      calpar.nfall[i] = 1.0;
    }
  }


  //assuming 'calpar.cfall' is the max. monthly fraction,
  //  and allowing the following seasonal variation
  fltrfall = 1.; // non-growing season, max. litterfall assumed

  if (cd->m_vegd.growingttime[ipft]>0. && prvttime>0.) {
    fltrfall = fmin(1., cd->m_vegd.growingttime[ipft]/prvttime);
  }
  */

  // dead standing C falling
  //if(cd->yrsdist < 10.0) {//cd->mthsdist<108
  if (fire_c_bookkeep_fix == 1) {
    // fire_c_bookkeep_fix: standing dead falls to woody debris linearly over 108 months after the
    // fire (legacy rate deadc0/108); the fall is 0 when nothing is left, the remainder falls at the
    // end of the window, and the remainder falls linearly over the rest of the window when deadc0
    // is unknown (not in the restart file).
    const int m = (cd->mthsdist < 0) ? 0 : cd->mthsdist;
    double fc = 0.0, fn = 0.0;
    if (bd->m_vegs.deadc > 0.) {
      if (m >= 108) { fc = bd->m_vegs.deadc; }
      else if (bd->m_vegs.deadc0 > 0.) { fc = bd->m_vegs.deadc0/9.0/12.0; }
      else { fc = bd->m_vegs.deadc/(double)(108 - m); }
      if (fc > bd->m_vegs.deadc) { fc = bd->m_vegs.deadc; }
      bd->m_vegs.deadc -= fc;
    }
    bd->m_v2soi.d2wdebrisc = fc;
    if (nfeed==1) {
      if (bd->m_vegs.deadn > 0.) {
        if (m >= 108) { fn = bd->m_vegs.deadn; }
        else if (bd->m_vegs.deadn0 > 0.) { fn = bd->m_vegs.deadn0/9.0/12.0; }
        else { fn = bd->m_vegs.deadn/(double)(108 - m); }
        if (fn > bd->m_vegs.deadn) { fn = bd->m_vegs.deadn; }
        bd->m_vegs.deadn -= fn;
      }
      bd->m_v2soi.d2wdebrisn = fn;
    }
  } else if(cd->mthsdist < 108) {
    if(bd->m_vegs.deadc0 > 0) {
      bd->m_v2soi.d2wdebrisc = bd->m_vegs.deadc0/9.0/12.0;

      if(bd->m_v2soi.d2wdebrisc > bd->m_vegs.deadc){
        bd->m_v2soi.d2wdebrisc = bd->m_vegs.deadc; 
        bd->m_vegs.deadc = 0;
      }
      else{
        bd->m_vegs.deadc -= bd->m_v2soi.d2wdebrisc;
      }

      if (nfeed==1) {
        bd->m_v2soi.d2wdebrisn = bd->m_vegs.deadn0/9.0/12.0;

        if(bd->m_v2soi.d2wdebrisn > bd->m_vegs.deadn){
          bd->m_v2soi.d2wdebrisn = bd->m_vegs.deadn;
          bd->m_vegs.deadn = 0;
        }
        else{
          bd->m_vegs.deadn -= bd->m_v2soi.d2wdebrisn;
        }

      }
    }
  } else {
    bd->m_vegs.deadc = 0.0;

    if (nfeed==1) {
      bd->m_vegs.deadn = 0.0;
    }
  }

  //assign states to temporary state variable
  tmp_vegs.deadc            = bd->m_vegs.deadc;

  if (nfeed) {
    tmp_vegs.deadn = bd->m_vegs.deadn;
  }

  tmp_vegs.call    = 0.;

  if (nfeed) {
    tmp_vegs.strnall = 0.;
  }

  for (int i=0; i<NUM_PFT_PART; i++) {
    tmp_vegs.c[i]    = bd->m_vegs.c[i];
    tmp_vegs.call   += bd->m_vegs.c[i];

    if (nfeed) {
      tmp_vegs.strn[i] = bd->m_vegs.strn[i];
      tmp_vegs.strnall+= bd->m_vegs.strn[i];
    }
  }

  if (nfeed) {
    tmp_vegs.labn = bd->m_vegs.labn;
    tmp_vegs.nall = bd->m_vegs.labn+bd->m_vegs.strnall;
  }
};

// C and N fluxes without N limitation
void Vegetation_Bgc::delta() {

  // Finding cpart_all might be totally unnecessary - the sum of cpart across
  // compartments should always be 1.0?
  // This is checked at startup in CohortLookup::assignBgc4Vegetation()
  // And a cursory test run with the following assert statement seems to
  // indicate that when the parameters are properly defined (and pass the
  // checks in CohortLookup) that cpart_all is indeed always 1.0:
  // assert ((temutil::AlmostEqualRelative, 1.0) && "cpart_all should always be 1.0");
  double cpart_all = 0.0;
  for (int i=I_leaf; i<NUM_PFT_PART; i++) {
    cpart_all += bgcpar.cpart[i];
  }

  /// some environment variables
  double co2 = ed->m_atms.co2;
  double par = ed->m_a2l.par;
  //leaf phenology
  // 1) current EET and previous max. EET controlled
  double fleaf = cd->m_vegd.fleaf[ipft];
  // 2) plant size (biomass C) or age controlled
  double ffoliage = cd->m_vegd.ffoliage[ipft];
  //GPP without N limitation
  double gpp_all = getGPP(co2, par, fleaf, ffoliage,
                           bd->m_vegd.ftemp, bd->m_vegd.gv);
  // v5q-gpp-fleaf. Refs: Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219
  // (TEM GPP x phenology factor). Applying it to the dvmdostem PFTs (incl. moss/lichen): no published source.
  if (gpp_fleaf_mode != 0) {   // v5q-gpp-fleaf (0 = legacy: this block is skipped)
    gpp_all *= gppFleafScale(gpp_fleaf_mode, cd->m_veg.ifwoody[ipft], fleaf);
  }


  // First compute maintenance respiration based on GPP, respiration
  // rate (kr) and temperature. This is the amount of respiration needed to
  // keep living tissue alive, so it is basically based on the amount of
  // living biomass of the PFT.

  double rm_wholePFT = 0.0;
  for (int i=0; i<NUM_PFT_PART; i++) {
    if (tmp_vegs.c[i] > 0.0) {
      bd->m_vegd.kr[i] = getKr(tmp_vegs.c[i], i);
      del_v2a.rm[i] = getRm(tmp_vegs.c[i], bd->m_vegd.raq10, bd->m_vegd.kr[i]);
    } else {
      del_v2a.rm[i] = 0.0;
    }
    rm_wholePFT += del_v2a.rm[i];
  }

  // C available from GPP for allocation to new tissue after
  // accounting for maintenance respiration.
  double C_avail = gpp_all - rm_wholePFT;

  // For instances when Rm is larger than GPP, i.e. winter months
  if (rm_wholePFT > gpp_all) {

    // No growth is possible, growth respiration should therefore be zero.
    for (int i=I_leaf; i<NUM_PFT_PART; i++) { 
      del_v2a.rg[i] = 0.0;
    }

    // NPP is negative in order to represent the effect of
    // negative vegetation C balance on vegetation C pools and overall
    // ecosystem C balance. The negative NPP should be allocated based on
    //   (1) the allocation coefficients among compartments,
    //   (2) the existing C pool of each compartment.
    // We decided to first affect the stem and root compartment because they
    // are considered as "storage compartment", and then leaves (for evergreens)
    for (int i=I_leaf; i<NUM_PFT_PART; i++) {
      if (tmp_vegs.c[i] > 0.0) {
        del_a2v.innpp[i] = (gpp_all * bgcpar.cpart[i] / cpart_all) - del_v2a.rm[i];
        if (del_a2v.innpp[i] > 0.0) {
          del_a2v.innpp[i] = ((gpp_all * bgcpar.cpart[i] / cpart_all) - del_v2a.rm[i]) / (1.0+calpar.frg);
          del_v2a.rg[i] = del_a2v.innpp[i] * calpar.frg;
        }
      } else {
        del_a2v.innpp[i] = 0.0;
      }
    }

  } else {
    // When C from GPP is available after maintenance respiration, it is
    // allocated to the leaf compartment first, then stems and roots.

    // First - allocation for leaf growth (NPP and associated growth respiration)
    // dleafc is the default C allocation (from parameter files) to leaves
    // affected by drought.
    del_a2v.innpp[I_leaf] = fmin(dleafc, C_avail / (1.0 + calpar.frg)); 
    del_v2a.rg[I_leaf] = calpar.frg * del_a2v.innpp[I_leaf];

    // update temporary variable after down-regulation
    double npp_and_rg_leaves = 0.0;
    npp_and_rg_leaves = del_a2v.innpp[I_leaf] + del_v2a.rg[I_leaf];

    // Remaining C after maintenance respiration and leaf growth. Stems and
    // roots are the lowest priority so they take remaining C after leaf growth
    // and maintenance resp. have been accounted for.
    C_avail = gpp_all - rm_wholePFT - npp_and_rg_leaves;

    // Allocate (distribute) the remaining available C amongst roots and stems
    // based on the cpart distrubution specified in the parameter files.
    double cpart_stems_and_roots = 0.0;

    for (int i=I_leaf+1; i<NUM_PFT_PART; i++) { // <-- cpart of everything but leaves!!!
      cpart_stems_and_roots += bgcpar.cpart[i];
    }

    if (cpart_stems_and_roots > 0.0) {
      for (int i=I_leaf+1; i<NUM_PFT_PART; i++) {
        del_a2v.innpp[i] = 0.0;
        del_v2a.rg[i]    = 0.0;
        if (cpart_stems_and_roots > 0.0 && C_avail > 0.0){
          del_a2v.innpp[i] = (C_avail / (1.0 + calpar.frg))* (bgcpar.cpart[i] / cpart_stems_and_roots); 
          del_v2a.rg[i]    = calpar.frg * del_a2v.innpp[i];
        }
      }
    } else {
      // This PFT is a moss or lichen and has no stems and roots. Allocate the
      // remaining available GPP to leaf growth and associated growth respiration.
      del_a2v.innpp[I_leaf] += C_avail;
      del_v2a.rg[I_leaf] = del_a2v.innpp[I_leaf] * calpar.frg;
    }
  }

  // Compute NPP all
  double innpp_all = 0.0;
  for (int i=0; i<NUM_PFT_PART; i++){
    innpp_all += del_a2v.innpp[i];
  }


  // Partition 'ingpp' based on initial NPP, Rg, and Rm
  for (int i=0; i<NUM_PFT_PART; i++) {
    del_a2v.ingpp[i] = del_a2v.innpp[i] + del_v2a.rm[i] + del_v2a.rg[i];
  }

  // Handle litterfall
  for (int i=0; i<NUM_PFT_PART; i++) {
    if (calpar.cfall[i] > 0.0) {
      del_v2soi.ltrfalc[i] = fmax(0.0, calpar.cfall[i] * tmp_vegs.c[i]);
    } else {
      del_v2soi.ltrfalc[i] = 0.0;
    }
  }
}

// C and N fluxes regulated by N uptakes
void Vegetation_Bgc::deltanfeed() {
  if(nfeed) {

    // Figure out the initial N uptake.
    if (cd->m_veg.nonvascular[ipft] == 0) {
      // For vascular plants, N uptake is determined by foliage,
      // air temp, and soil conditions.
      del_soi2v.innuptake = getNuptake(
          cd->m_vegd.ffoliage[ipft],
          bd->m_vegd.raq10,
          bgcpar.knuptake,
          calpar.nmax
      );
    } else {
      // For non-vascular plants, we are not sure of the best algorithm yet.
      // They absorb N mainly from wet-deposition, from substrate (soil,
      // rock, etc), from neighboring plants, or from biofixation.

      // For now simply scale with a calibrated parameter and foliage...
      del_soi2v.innuptake = calpar.nmax * cd->m_vegd.ffoliage[ipft];
    }

    // Force innuptake to be non-negative.
    if (del_soi2v.innuptake < 0.0) {
      del_soi2v.innuptake = 0.0;
    }

    // Adjust innuptake based on the soil available N.
    if (sc_active) {
      // NEXTRACT (c): this PFT's share of the per-layer budget replaces its own 0.95 x AVLN cap.
      if (del_soi2v.innuptake > sc_cap) {
        del_soi2v.innuptake = sc_cap;
      }
    } else if (cd->m_veg.nonvascular[ipft] == 0) {

      // For vascular plants, find all the available N in soil layers
      // that have fine roots and then give some percentage to innuptake.
      double avln = 0.0;
      for(int il=0; il<cd->m_soil.numsl; il++) {
        if (cd->m_soil.frootfrac[il][ipft] > 0.0) {
          avln += bd->m_sois.avln[il];
        }
      }
      if (del_soi2v.innuptake > 0.95 * avln) {
        del_soi2v.innuptake = 0.95 * avln;
      }

    // Refs (N3): no published source for the scheme; restores N mass conservation; bryophyte N uptake from the moss/peat layer: Turetsky 2003, doi:10.1639/05.
    } else if (n_nonvasc_extract == 1) {
      // Fix N3 (v5k): the uptake is taken from the soil (see afterIntegration),
      // so limit it like the vascular uptake: 95 % of the available N in the
      // moss/fibric layers (all layers if those hold none with liquid water).
      double avln = 0.0;
      for (int pass = 0; pass < 2 && avln <= 0.0; pass++) {
        for (int il=0; il<cd->m_soil.numsl; il++) {
          if ((pass == 1 || cd->m_soil.type[il] <= 1) && bd->m_sois.avln[il] > 0. && ed->m_sois.liq[il] > 0.) {
            avln += bd->m_sois.avln[il];
          }
        }
      }
      if (del_soi2v.innuptake > 0.95 * avln) {
        del_soi2v.innuptake = 0.95 * avln;
      }
    } else {
      // For non-vascular plants innuptake is not influenced by soil
      // available Nitrogen! Nothing to do...
    }
    if (norg_active) {   // NORG: parallel organic-N uptake, bounded by this PFT's share of phi_max x LON
      inup_min = del_soi2v.innuptake;
      norg_dem = getNuptakeOrg();
      inup_org = (norg_dem < norg_cap) ? norg_dem : norg_cap;
      if (!(inup_org > 0.0)) { inup_org = 0.0; }
      del_soi2v.innuptake = inup_min + inup_org;
    }


    // N litterfall and accompanying resorbtion
    for (int i=0; i<NUM_PFT_PART; i++) {
      if (calpar.nfall[i] > 0.0) {
        //assuming 'calpar.nfall' is the max. monthly fraction,
        //  and allowing the following seasonal variation
        //del_v2soi.ltrfaln[i] = fmax(0., fltrfall*calpar.nfall[i]
        //                                * tmp_vegs.strn[i]);
        del_v2soi.ltrfaln[i] = fmax(0.0, calpar.nfall[i]*tmp_vegs.strn[i]);
      } else {
        del_v2soi.ltrfaln[i] = 0.0;
      }
    }

    double nresorball = 0.0;

    for (int i=0; i<NUM_PFT_PART; i++) {
      double c2n = 0.0;

      if (tmp_vegs.strn[i] > 0.0) {
        c2n = tmp_vegs.c[i] / tmp_vegs.strn[i];
      }

      if (c2n > 0.0) {
        if(del_v2soi.ltrfaln[i] <= del_v2soi.ltrfalc[i]/c2n) {
          del_v2v.nresorb[i] = del_v2soi.ltrfalc[i]/c2n
                               - del_v2soi.ltrfaln[i];
        } else {
          del_v2soi.ltrfaln[i] = del_v2soi.ltrfalc[i]/c2n;
          del_v2v.nresorb[i]   = 0.;
        }

        nresorball +=del_v2v.nresorb[i];
      } else {
        del_v2soi.ltrfaln[i] = 0.;
        del_v2v.nresorb[i]   = 0.;
        nresorball +=del_v2v.nresorb[i];
      }
    }

    //N requirements if fully no N limitation
    double nrequireall = 0.0;
    double nrequire[NUM_PFT_PART];
    tmp_vegs.nreqall = 0.0;
    for (int ipp=0; ipp<NUM_PFT_PART; ipp++) {
      tmp_vegs.nreq[ipp] = 0.0;
    }

    for (int i=0; i<NUM_PFT_PART; i++) {
      if (del_a2v.innpp[i]>0.) {
        nrequire[i] = del_a2v.innpp[i]/bgcpar.c2neven[i];
        nrequireall+= nrequire[i];
      } else {
        nrequire[i] = 0.;
      }
    }

    tmp_vegs.nreqall = nrequireall; 
    for (int ipp=0; ipp<NUM_PFT_PART; ipp++) {
      tmp_vegs.nreq[ipp] = nrequire[ipp];
    }

    // all N supply
    double tempnuptake = del_soi2v.innuptake;
    double templabn = nresorball + tmp_vegs.labn; //resorbed N is portion of
                                                  //  available 'labile N'
    double nsupply = tempnuptake + templabn;
    //C fluxes regulated by N uptake and labile N and N requirements
    double reduction = 1.0;

    if (nrequireall > 0.0) {
      reduction = fmax(0.0, nsupply/nrequireall);
    }

    if (reduction < 1.0) {
      for (int i=0; i<NUM_PFT_PART; i++) {
        // npp/gpp reduction due to N limitation
        if (bgcpar.cpart[i] > 0.0) {
          del_a2v.npp[i] = del_a2v.innpp[i] * reduction;

          if (del_a2v.npp[i] > 0.0) {
            del_v2a.rg[i] = calpar.frg * del_a2v.npp[i];
          } else {
            del_v2a.rg[i] = 0.0;
          }

          del_a2v.gpp[i] = del_a2v.npp[i] + del_v2a.rg[i] + del_v2a.rm[i];

          if (del_a2v.gpp[i] < 0.0) {
            del_a2v.gpp[i] = 0.0;
          }
        } else {
          del_a2v.npp[i] = 0.0;
          del_v2a.rg[i]  = 0.0;
          del_a2v.gpp[i] = 0.0;
        }

        // N allocation
        if (bgcpar.cpart[i]>0.) {
          //empties the labile N pools to each nmobil pools,
          //  which later on added to each N pool
          del_v2v.nmobil[i]  = fmin(1., fmax(0., nrequire[i]/fmax(1.e-8, nrequireall)))
                               *templabn;
          //allocates uptaken N to each structural N pool
          del_soi2v.snuptake[i] = fmin(1., fmax(0., nrequire[i]/fmax(1.e-8, nrequireall)))
                                  *tempnuptake;
        } else {
          del_v2v.nmobil[i] = 0.;
          del_soi2v.snuptake[i] = 0.;
        }
      }

      //N requirement less than max.Nuptake+labN (total N potential supply),
      //  which may need down-regulated in turn
    } else {
      // no N limitation on GPP/NPP
      double nppall = 0;

      for (int i=0; i<NUM_PFT_PART; i++) {
        del_a2v.gpp[i] = del_a2v.ingpp[i];
        del_a2v.npp[i] = del_a2v.innpp[i];
        nppall += del_a2v.npp[i];
      }

      double inprodcn = nppall / nsupply;
      double tempnuptakeFactor = 0;
      tempnuptakeFactor = inprodcn * (inprodcn - 2*nppall/fmax(1.e-8, nrequireall));  //Tucker: corrected from E.E. 2009 paper and tem-dvm code
      tempnuptake *= tempnuptakeFactor / (tempnuptakeFactor - pow(nppall/nrequireall, 2.0));
      if (tempnuptake < 0.0 ) {
        tempnuptake = 0.0;
      }

      // if N require even less than labile N + resorbed N
      if (templabn >= nrequireall) {
        for (int i=0; i<NUM_PFT_PART; i++) {
          if (bgcpar.cpart[i]>0.) {
            del_v2v.nmobil[i] = nrequire[i];
            del_soi2v.snuptake[i] = 0.;
          } else {
            del_v2v.nmobil[i] = 0.;
            del_soi2v.snuptake[i] = 0.;
          }
        }

        //N requirement greater than labile N + resorbed N, but less than
        //  total potential supply - implying must uptake from soil
      } else {
        for (int i=0; i<NUM_PFT_PART; i++) {
          if (bgcpar.cpart[i]>0.) {
            //empty all available labile N first
            del_v2v.nmobil[i] = templabn*nrequire[i]/fmax(1.e-8, nrequireall);
            del_soi2v.snuptake[i] = (del_a2v.npp[i]/bgcpar.c2neven[i])
                                    - del_v2v.nmobil[i];

            if ( del_soi2v.snuptake[i] < 0.0 ) {
              del_soi2v.snuptake[i] = 0.0;//it's possible, because npp may be negative
            }
          } else {
            del_v2v.nmobil[i] = 0.;
            del_soi2v.snuptake[i] = 0.;
          }
        }
      }
    } // end of N requirement < N supply

    //N uptake for labile N, if possible, after N budget estimation
    nsupply = tempnuptake+templabn; // note: 'tempnuptake' may be changed
    double snuptakeall = 0.;
    double nmobilall = 0.;
    double nfall = 0.;

    for (int i=0; i<NUM_PFT_PART; i++) {
      snuptakeall += del_soi2v.snuptake[i];
      nmobilall   += del_v2v.nmobil[i];
      nfall       += del_v2soi.ltrfaln[i];
    }

    //vegetation N labile N after changes ('nmobile' already
    //  includes contribution from 'resorbed N')
    double nsurplus = nsupply - snuptakeall - nmobilall;
    //vegetation structural N after changes
    double nstruc = tmp_vegs.strnall + snuptakeall + nmobilall
                    - nfall - nresorball;

    if (nsurplus <= bgcpar.labncon*nstruc) { //
      del_soi2v.lnuptake = tempnuptake - snuptakeall;
    } else {  //reducing actual 'lnuptake'
      del_soi2v.lnuptake = bgcpar.labncon * nstruc
                           - (tmp_vegs.labn + nresorball - nmobilall);
    }

    if (del_soi2v.lnuptake < 1.0e-10 ) {
      del_soi2v.lnuptake = 0.0;
    }

    if (sc_active) {
      // NEXTRACT (c): total soil uptake rate (structural + labile) <= sc_cap (the N-unlimited branch can set
      // snuptake from NPP/C:N above the capped innuptake); labile first, then structural pro rata.
      double s = 0.0;
      for (int i = 0; i < NUM_PFT_PART; i++) { s += del_soi2v.snuptake[i]; }
      if (s + del_soi2v.lnuptake > sc_cap) {
        if (s <= sc_cap) {
          del_soi2v.lnuptake = sc_cap - s;
        } else {
          const double f = (s > 0.0) ? sc_cap / s : 0.0;
          for (int i = 0; i < NUM_PFT_PART; i++) { del_soi2v.snuptake[i] *= f; }
          del_soi2v.lnuptake = 0.0;
        }
      }
    }
    if (veg_rm_n_release == 1) {   // section 50: N leaves a part with the C its maintenance respiration removes
      double npp[NUM_PFT_PART], c[NUM_PFT_PART], s[NUM_PFT_PART], nin[NUM_PFT_PART];
      for (int i = 0; i < NUM_PFT_PART; i++) {
        npp[i] = del_a2v.npp[i]; c[i] = tmp_vegs.c[i]; s[i] = tmp_vegs.strn[i];
        nin[i] = del_soi2v.snuptake[i] + del_v2v.nmobil[i] - del_v2soi.ltrfaln[i] - del_v2v.nresorb[i];
      }
      rmNRelease(1, npp, c, s, nin, del_v2v.nresorb, NUM_PFT_PART);
    }
    // end of nfeed
  } else {
    for (int i=0; i<NUM_PFT_PART; i++) {
      del_a2v.gpp[i] = del_a2v.ingpp[i];
      del_a2v.npp[i] = del_a2v.innpp[i];
    }
  }
}

// summarize C and N state variable changes
void Vegetation_Bgc::deltastate() {
  del_vegs.deadc = d2wdebrisc;

  for (int i=0; i<NUM_PFT_PART; i++) {
    del_vegs.c[i] = del_a2v.npp[i] - del_v2soi.ltrfalc[i];
  }

  if(nfeed) {
    del_vegs.deadn = d2wdebrisn;
    del_vegs.labn = del_soi2v.lnuptake;

    for (int i=0; i<NUM_PFT_PART; i++) {
      del_vegs.strn[i] = del_soi2v.snuptake[i] + del_v2v.nmobil[i]
                         - del_v2soi.ltrfaln[i] - del_v2v.nresorb[i];
      //'nresorb' - N transfer from dead/falling tissues to
      //  'labn', 'nmobil' in reverse direction
      del_vegs.labn += del_v2v.nresorb[i] - del_v2v.nmobil[i];
    }
    // v5q Phase 2 (bnf_to_plant 1 only): symbiotic BNF into LABN. Refs: see Bnf.h.
    if (bnf_labn_in != 0.0) {
      del_vegs.labn += bnf_labn_in;
    }
  }
};

// summarize some variables not done in 'integrator'
void Vegetation_Bgc::afterIntegration() {
  // states
  bd->m_vegs.call    = 0.;
  bd->m_vegs.strnall = 0.;

  for (int i=0; i<NUM_PFT_PART; i++) {
    bd->m_vegs.call += bd->m_vegs.c[i];

    if(nfeed) {
      bd->m_vegs.strnall += bd->m_vegs.strn[i];
    }
  }

  if (nfeed) {
    bd->m_vegs.nall = bd->m_vegs.strnall + bd->m_vegs.labn;
  }

  // fluxes
  bd->m_a2v.ingppall = 0.;
  bd->m_a2v.innppall = 0.;
  bd->m_a2v.gppall = 0.;
  bd->m_a2v.nppall = 0.;
  bd->m_v2a.rgall  = 0.;
  bd->m_v2a.rmall  = 0.;
  bd->m_v2soi.ltrfalcall = 0.;
  bd->m_v2soi.ltrfalnall = 0.;
  bd->m_v2soi.mossdeathc = 0.;
  bd->m_v2soi.mossdeathn = 0.;
  bd->m_v2v.nmobilall  = 0.;
  bd->m_v2v.nresorball = 0.;
  bd->m_soi2v.snuptakeall= 0.;

  for (int i=0; i<NUM_PFT_PART; i++) {
    bd->m_a2v.ingppall += bd->m_a2v.ingpp[i];
    bd->m_a2v.innppall += bd->m_a2v.innpp[i];
    bd->m_a2v.gppall   += bd->m_a2v.gpp[i];
    bd->m_a2v.nppall   += bd->m_a2v.npp[i];
    bd->m_v2a.rgall    += bd->m_v2a.rg[i];
    bd->m_v2a.rmall    += bd->m_v2a.rm[i];

    if (cd->m_veg.nonvascular[ipft]==0) {
      bd->m_v2soi.ltrfalcall += bd->m_v2soi.ltrfalc[i];
    } else if (cd->m_veg.nonvascular[ipft]>0) {
      bd->m_v2soi.mossdeathc += bd->m_v2soi.ltrfalc[i];
    }

    if(nfeed) {
      if (cd->m_veg.nonvascular[ipft]==0) {
        bd->m_v2soi.ltrfalnall += bd->m_v2soi.ltrfaln[i];
      } else if (cd->m_veg.nonvascular[ipft]>0) {
        bd->m_v2soi.mossdeathn += bd->m_v2soi.ltrfaln[i];
      }

      bd->m_v2v.nmobilall  += bd->m_v2v.nmobil[i];
      bd->m_v2v.nresorball += bd->m_v2v.nresorb[i];
      bd->m_soi2v.snuptakeall+= bd->m_soi2v.snuptake[i];
    }
  }

  if (nfeed) {
    // total actual N uptake for root N extraction from different soil layers
    double tempnuptake = bd->m_soi2v.snuptakeall+bd->m_soi2v.lnuptake;
    if (n_org_uptake == 1) {   // NORG: split the actual uptake into mineral (nextract) and organic (nextract_org)
      for (int il = 0; il < MAX_SOI_LAY; il++) { bd->m_soi2v.nextract_org[il] = 0.0; }
      bd->m_soi2v.norguptake = 0.0;
      if (norg_active) {
        double umin = tempnuptake, uorg = 0.0;
        norg::splitUptake(tempnuptake, inup_min, inup_org, umin, uorg);
        if (uorg > 0.0) {
          tempnuptake = umin;
          bd->m_soi2v.norguptake = uorg;
          for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) { bd->m_soi2v.nextract_org[il] = uorg * norg_frac[il]; }
        }
      }
    }

    for (int il=0; il<cd->m_soil.numsl; il++) {
      if (fracnuptake[il]>0.) {
        bd->m_soi2v.nextract[il] = tempnuptake * fracnuptake[il];   //
      } else {
        bd->m_soi2v.nextract[il] = 0.;
      }
    }
    if (n_nonvasc_extract == 1 && cd->m_veg.nonvascular[ipft] > 0 && tempnuptake > 0.) {
      // Fix N3 (v5k): non-vascular uptake comes from the top (moss/fibric) layers
      double w[MAX_SOI_LAY] = {0.}, ws = 0.;
      for (int pass = 0; pass < 2 && ws <= 0.; pass++) {
        for (int il=0; il<cd->m_soil.numsl; il++) {
          w[il] = 0.;
          if ((pass == 1 || cd->m_soil.type[il] <= 1) && bd->m_sois.avln[il] > 0. && ed->m_sois.liq[il] > 0.) {
            w[il] = bd->m_sois.avln[il] * ed->m_sois.liq[il];
          }
          ws += w[il];
        }
      }
      if (ws > 0.) {
        for (int il=0; il<cd->m_soil.numsl; il++) { bd->m_soi2v.nextract[il] = tempnuptake * w[il] / ws; }
      }
    }
    if (sc_active) {  // NEXTRACT (c): split by this PFT's per-layer allocation (sum over PFTs <= 0.95 x AVLN_l)
      for (int il=0; il<cd->m_soil.numsl && il<MAX_SOI_LAY; il++) { bd->m_soi2v.nextract[il] = tempnuptake * sc_frac[il]; }
    }
  }
};

/////////////////////////////////////////
/// private functions
/////////////////////////////////////////

// v5q-gpp-fleaf: GPP phenology factor (see Vegetation_Bgc.h). mode 0, or mode 2 for a woody PFT: 1.
// Refs: Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219 (see Vegetation_Bgc.h caveat).
double Vegetation_Bgc::gppFleafScale(int mode, int ifwoody, double fleaf) {
  if (mode == 0 || (mode == 2 && ifwoody != 0)) { return 1.0; }
  if (!(fleaf > 0.0)) { return 0.0; }   // also NaN -> 0
  return (fleaf < 1.0) ? fleaf : 1.0;
}

//Note that - fpc not adjusted here
double  Vegetation_Bgc::getGPP(const double &co2, const double &par,
                               const double &leaf, const double &foliage,
                               const double &ftemp, const double &gv) {
  // par:             photosynthetically active radiation in J/m2/s
  // co2:             should be ppm
  // leaf:
  // foliage:
  // ftemp:           scaling factor for GPP based on air temperature and optimum temp for the PFT
  // gv:

  // ci:
  // thawpct:         percentage of month frozen or thawed
  // fpar:            could be J/m2/s
  // gpp:             should be gC/m2/m
  // calpar.cmax:     g/m2/month

  double ci  = co2 * gv;
  double thawpcnt = ed->m_soid.rtdpthawpct;
  double fpar = par / (bgcpar.ki + par);

  double gpp = calpar.cmax * foliage * ci / (bgcpar.kc + ci);
  gpp *= fpar;
  gpp *= ftemp;
  gpp *= thawpcnt;

  if(gpp < 0.0) {
    gpp = 0.0;
  }

  //double gpp = calpar.cmax * ci / (bgcpar.kc + ci);
  //gpp *= leaf * fpar;
  //gpp *= leaf;

  return gpp;
}

double Vegetation_Bgc::getRm(const double & vegc, const double & raq10,
                             const double &kr) {
  double respq10 = raq10;
  double rm = 0.;
  rm = kr * vegc;
  rm *= respq10;

  if (rm < 0.0) {
    rm = 0.0;
  }

  if (rm > 0.10 * vegc) {
    rm = 0.10 * vegc;  // maintenance resp. cannot be over 10% of veg C
  }

  return rm;
}

double Vegetation_Bgc::getGV(const double & eet,const double & pet ) {
  double gv;

  if ( eet/pet <= 0.1 ) {
    gv = (-10.0 * pow( (eet/pet),2.0 ))
         + (2.9 * (eet/pet));

    if ( gv < 0.0 ) {
      gv = 0.0;
    }
  } else {
    gv = 0.1 + (0.9 * eet / pet);
  }

  if(gv>1) {
    gv =1;
  }
  //gv=1;
  return gv;
};

double Vegetation_Bgc::getTempFactor4GPP(const double &tair,
                                         const double &prev_topt) {
/** Calculates GPP temperature factor based on air temp and previous optimum temperature.
 * 
 * For a plot of the ftemp fuction, see the scripts directory: plot_gpp_temp_func.py
 * 
 * @param tair The current air temperature.
 * @param prev_topt The previous optimum temperature for photosynthesis.
 * 
 * @return ftemp, the GPP temperature scaling factor.
 */

  double ftemp = 0.0;

  if ( tair <= bgcpar.tmin || tair >= bgcpar.tmax ) {
    ftemp = 0.0;
  } else {
    if ( tair >= prev_topt && tair <= bgcpar.toptmax ) {
      ftemp = 1.0;
    } else {
      double base;
      if (tair > bgcpar.tmin && tair < prev_topt ) {
        base = tair - prev_topt;
      } else {
        base = tair - bgcpar.toptmax;
      }
      ftemp = (tair-bgcpar.tmin)*(tair-bgcpar.tmax) / 
              ((tair-bgcpar.tmin)*(tair-bgcpar.tmax) - pow(base ,2.0 ));
    }
  }
  return ftemp;
}

// the maintainence respiration constant
double Vegetation_Bgc::getKr(const double & vegc, const int & ipart) {
  // kr is for calculating maintainance respiration
  double kr  = 0.;
  double kra = calpar.kra;
  double krb = calpar.krb[ipart];
  kr = exp((kra*vegc)+krb);
  return kr;
};

// the maintenance respiration temperature factor
double Vegetation_Bgc::getRaq10(const double & tair) {
  double raq10;
  double raq10a0 = bgcpar.raq10a0;
  double raq10a1 = bgcpar.raq10a1;
  double raq10a2 = bgcpar.raq10a2;
  double raq10a3 = bgcpar.raq10a3;
  double q10 = raq10a0+ (raq10a1*tair) + (raq10a2*pow( tair,2.0 ))
               + (raq10a3*pow(tair,3.0 ));
  raq10 = pow( q10,tair/10.0 );
  // if(isnan(raq10)){
  //  cout <<"raq10 is nan\n";
  //  exit(-1);
  // }
  return raq10;
};

/** Plant new production C/N ratios (bgcpar.cneven) adjusting at end of a year.
 Determine vegetation C/N parameter as a function of vegetation type, annual 
 PET, annual EET, CO2 concentration.
*/
void Vegetation_Bgc::adapt_c2n_ratio_with_co2(
    const double & yreet, const double & yrpet, const double & initco2,
    const double & currentco2 ) {

  for (int i=0; i<NUM_PFT_PART; i++) {
    if (yrpet > 0.0) {
      bgcpar.c2neven[i] = bgcpar.c2nb[i] + bgcpar.c2na*(yreet/yrpet);
    } else {
      bgcpar.c2neven[i] = bgcpar.c2nb[i];
    }

    if (bgcpar.c2neven[i] < bgcpar.c2nmin[i]) {
      bgcpar.c2neven[i] = bgcpar.c2nmin[i];
    }

    double adjc2n = 1.0 + (bgcpar.dc2n * (currentco2 - initco2));
    bgcpar.c2neven[i] *= adjc2n;
  }
}

//20201028 This function is an unused duplicate of the function
// above (adapt_c2n_ratio_with_co2).
//void Vegetation_Bgc::updateCNeven(const double & yreet, const double & yrpet,
//                                  const double & initco2,
//                                  const double & currentco2 ) {
//  for (int i=0; i<NUM_PFT_PART; i++) {
//    if (yrpet > 0.0) {
//      bgcpar.c2neven[i] = bgcpar.c2nb[i] + bgcpar.c2na*(yreet/yrpet);
//    } else {
//      bgcpar.c2neven[i] = bgcpar.c2nb[i];
//    }
//
//    if (bgcpar.c2neven[i] < bgcpar.c2nmin[i]) {
//      bgcpar.c2neven[i] = bgcpar.c2nmin[i];
//    }
//
//    double adjc2n = 1.0 + (bgcpar.dc2n * (currentco2 - initco2));
//    bgcpar.c2neven[i] *= adjc2n;
//  }
//};

// modified to reflect N uptake upon layered soil N, water content, and root distribution
// NORG: organic-N uptake potential (g/m2/month), as getNuptake but on the root-zone LON / liq, with the soil-temperature
// Q10 factor (frozen layers 0, root-weighted) instead of raq10, kn_org = norg_knm * knuptake, times the access norg_a.
double Vegetation_Bgc::getNuptakeOrg() {
  double totrz = 0., meanrzksoil = 0., totrzliq = 0., totrzlon = 0., totfrootfrac = 0., ft = 0.;
  for (int il = 0; il < cd->m_soil.numsl; il++) {
    const double fr = cd->m_soil.frootfrac[il][ipft];
    if (fr > 0.) {
      totrz += cd->m_soil.dz[il];
      meanrzksoil += bd->m_soid.knmoist[il] * cd->m_soil.dz[il];
      totrzliq += ed->m_sois.liq[il];
      totrzlon += norg::lonLayer(bd->m_sois.orgn[il], bd->m_sois.rawc[il], bd->m_sois.soma[il], bd->m_sois.sompr[il], bd->m_sois.somcr[il]);
      totfrootfrac += fr;
      ft += fr * norg::tempFactor(ed->m_sois.ts[il], norg_q10);
    }
  }
  if (totrz > 0.) { meanrzksoil /= totrz; }
  if (!(totfrootfrac > 0.)) { return 0.0; }
  ft /= totfrootfrac;
  const double f = norg::mmFactor(meanrzksoil, totrzlon, totrzliq, norg_knm * bgcpar.knuptake);
  const double u = norg_a * calpar.nmax * cd->m_vegd.ffoliage[ipft] * totfrootfrac * f * ft;
  return (u > 0.0) ? u : 0.0;
}

double Vegetation_Bgc::getNuptake(const double & foliage, const double & raq10,
                                  const double & kn1, const double &nmax) {
  double nuptake = 0.;
  double totrz = 0.;           // total root zone thickness
  double meanrzksoil = 0.;     // N uptake factor related to root zone liq water
  double totrzliq    = 0.;     // root zone liq water content for N
  double totrzavln   = 0.;     // root zone avaliable N concent for N uptake
  double totfrootfrac= 0.;     // pft's fraction of roots of all PFTs

  for(int il =0; il < cd->m_soil.numsl; il++) {
    if (cd->m_soil.frootfrac[il][ipft]> 0.) {
      totrz += cd->m_soil.dz[il];
      meanrzksoil += bd->m_soid.knmoist[il]*cd->m_soil.dz[il];  //NOTE: 'bd->m_soid.knmoist' is updated in Soil_bgc.cpp
      totrzliq += ed->m_sois.liq[il];
      totrzavln += bd->m_sois.avln[il];
      totfrootfrac += cd->m_soil.frootfrac[il][ipft];
    }
  }

  if (totrz > 0.0) {
    meanrzksoil /= totrz;
  }

  // nuptake rate
  if(totrzliq > 0.0 && totrzavln > 0.0 && meanrzksoil > 0.0) {
    // soil condition factor
    nuptake  = meanrzksoil*(totrzavln/totrzliq);
    nuptake /= (kn1 +nuptake);
    // root factor: root fraction of current PFT over all PFTs
    nuptake *= totfrootfrac;
    // plant phenological factor
    nuptake *= foliage;
    // air temperature factor
    nuptake *= raq10;
  } else {
    nuptake = 0.0;
  }

  nuptake *= nmax;
  //need to distribute N uptake for each soil layer based on
  //  root, water, and avail-N distribution
  double sumrootavln = 0.0;

  for(int il =0; il<cd->m_soil.numsl; il++) {
    fracnuptake[il] = 0.0;

    if (cd->m_soil.frootfrac[il][ipft] > 0.0 &&
        bd->m_sois.avln[il] > 0.0 && ed->m_sois.liq[il] > 0.0) {

      fracnuptake[il] = cd->m_soil.frootfrac[il][ipft] *
                        bd->m_sois.avln[il] * ed->m_sois.liq[il];

    }

    sumrootavln +=fracnuptake[il];
  }

  // ROOTTF (section 74): access of this PFT to unrooted layers at the thaw front. Layer weight a x AVLN x liq (as a rooted layer,
  // frootfrac -> a); demand above is unchanged; normalised below with the rooted weights (sum of nextract = uptake, N conserved).
  // Refs: thaw-front root presence and uptake: Keuper et al. 2017, doi:10.1111/gcb.13804 (Rubus chamaemorus roots at the thaw front;
  // 15N uptake there by R. chamaemorus and Eriophorum vaginatum, end of season to spring). The value of a, the gate and the
  // PFT choice: no published source, unconstrained.
  if (roottf_access > 0.0) {
    bool g[MAX_SOI_LAY];
    roottfGate(g);
    for (int il = 0; il < cd->m_soil.numsl && il < MAX_SOI_LAY; il++) {
      rtf_gate[il] = g[il];
      if (g[il] && bd->m_sois.avln[il] > 0.0 && ed->m_sois.liq[il] > 0.0) {
        fracnuptake[il] = roottf_access * bd->m_sois.avln[il] * ed->m_sois.liq[il];
        sumrootavln += fracnuptake[il];
      }
    }
  }

  if (sumrootavln > 0.0) {
    for(int il=0; il<cd->m_soil.numsl; il++) {
      fracnuptake[il] /= sumrootavln;
    }
  }

  return nuptake;
}

void Vegetation_Bgc::roottfGate(bool gate[]) const {   // ROOTTF (section 74), see Vegetation_Bgc.h
  const int nl = (cd->m_soil.numsl < MAX_SOI_LAY) ? cd->m_soil.numsl : MAX_SOI_LAY;
  for (int il = 0; il < MAX_SOI_LAY; il++) { gate[il] = false; }
  if (!(roottf_access > 0.0) || cd->m_veg.nonvascular[ipft] != 0 || ipft < 0 || ipft > 9 || !((roottf_pft_mask >> ipft) & 1)) { return; }
  int lastroot = -1;
  for (int il = 0; il < nl; il++) { if (cd->m_soil.frootfrac[il][ipft] > 0.0) { lastroot = il; } }
  if (lastroot < 0) { return; }
  bool ok[MAX_SOI_LAY];
  int front = -1;
  for (int il = 0; il < nl; il++) {
    ok[il] = false;
    if (il <= lastroot || cd->m_soil.type[il] <= 0) { continue; }
    const double f = Soil_Bgc::thawFraction(ed->m_sois.frozenfrac[il], ed->m_sois.ts[il]);
    ok[il] = (f >= roottf_fthaw_min) && (ed->m_sois.liq[il] >= roottf_liq_min);
    if (ok[il]) { front = il; }
  }
  if (front < 0) { return; }
  for (int il = front - 1; il <= front; il++) { if (il > lastroot && ok[il]) { gate[il] = true; } }
}

void Vegetation_Bgc::setCohortLookup(CohortLookup* chtlup) {
  chtlu = chtlup;
}

void Vegetation_Bgc::setCohortData(CohortData* cdp) {
  cd = cdp;
}

void Vegetation_Bgc::setEnvData(EnvData* edp) {
  ed = edp;
}

void Vegetation_Bgc::setBgcData(BgcData* bdp) {
  bd =bdp;
}

bool Vegetation_Bgc::get_nfeed() {
  return this->nfeed;
}
void Vegetation_Bgc::set_nfeed(const std::string &value) {
  BOOST_LOG_SEV(glg, info) << "Setting Vegetation_Bgc.nfeed to " << value;
  this->nfeed = temutil::onoffstr2bool(value);
}
void Vegetation_Bgc::set_nfeed(const bool value) {
  BOOST_LOG_SEV(glg, info) << "Setting Vegetation_Bgc.nfeed to " << value;
  this->nfeed = value;
}


// v5p daily_c_split (output only): daily GPP weight of this PFT, the
// day-varying part of getGPP with the day's drivers (co2 = monthly mean as in
// prepareIntegration; same PET floor). Refs: see DailyCSplit.h.
double Vegetation_Bgc::ds_gpp_weight(double ta, double par, double eet,
                                     double pet, double thaw) {
  double gv = getGV(eet, dcsplit::pet_floor(pet));
  double ftemp = getTempFactor4GPP(ta, prvtopt_used);
  return dcsplit::gpp_weight(ed->m_atms.co2, gv, bgcpar.kc, par, bgcpar.ki, ftemp, thaw);
}

// v5p daily_c_split (output only): daily Rm weight raq10(Ta_d).
double Vegetation_Bgc::ds_rm_weight(double ta) {
  return dcsplit::clean(getRaq10(ta));
}
