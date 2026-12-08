#include <cmath>
/*
 * Soil_Bgc.cpp
 *
 * Purpose: Calculating Soil C and N changes
 *
 * History:
 *   June 28, 2011, by F.-M. Yuan:
 *     (1) Recoding based on DOS-TEM's code;
 *     (2) Multiple soil layer C&N pools added
 *
 * Important:
 *   (1) Parameters are read from 'CohortLookup.cpp', and set
 *       to 'bgcpar' (struct::soipar_bgc)
 *   (2) Calibrated Parameters are also read from 'CohortLookup.cpp'
 *       initially, and set to 'calpar' (struct::soipar_cal)
 *
 *   (3) The calculation is for ONE community with multple PFT.
 *
 *   (4) FOUR (4) data pointers must be initialized by calling
 *       corresponding 'set...' methods
 *          chtlu, ed, bd, fd
 *
 */

#include "../include/TEMLogger.h"

#include "../include/Soil_Bgc.h"
#include "../include/NUptakeShare.h"   // NEXTRACT (c)
#include "../include/SJCurve.h"
#include "../include/Ground.h"        // v5q-rh-frozen (layer texture, porosity)
#include "../include/MineralLayer.h"  // v5q-rh-frozen
#include "../include/DailyCSplit.h"
#include "../include/BagEq.h"   // BAGEQ (section 80): default-off output-only diagnostic
#include "../include/WinterNmin.h"   // WINTERN (section 83): default-off frozen-layer N mineralisation
#include "../include/RescaleMode.h"   // RESC (section 85): default-off per-layer immobilisation limit
#include "../include/Restart108.h"   // S108
#include "../include/Restart109.h"   // S109
#include "../include/Restart110.h"   // S110
#include "../include/FnlossSplit.h"   // FNSPLIT (section 90, T4): fnloss overland / drainage factors (default 1 = legacy)
#include "../include/AvlnPerc.h"      // AVLNPERC (section 90, T1): AVLN advection between layers (default off)
#include "../include/AvlnPool.h"      // AVLNPOOL (section 90, T2): pooled organic-horizon immobilisation limit (default off)
#include "../include/SinkBudget.h"    // SINKBUD (section 94): shared per-layer AVLN sink budget (default off)
#include "../include/SinkBudgetDiag.h"   // SBDIAG (section 96): output-only counter of the budget ORGN fallback (default off)
#include "../include/SinkBudget2.h"   // SINKBUD2 (section 97): sink_budget_tau, n_sink_budget 2 (default off)
#include "../include/FrozenGate98.h"   // S98: d2m_transfer_gate 3, rh_deep_frozen_mode, rh_frozen_nrelease (default off)
#include "../include/FrozenRel100.h"   // S100: rh_frozen_nrelease 2 (default off)
static_assert(avlnpool::NX >= MAX_SOI_LAY, "avlnpool::NX must cover MAX_SOI_LAY");

#include <iostream>

extern src::severity_logger< severity_level > glg;

/** New constructor. Build it complete! Build it right! */
int Soil_Bgc::n_uptake_shared_cap = 0;   // NEXTRACT (c), default off (legacy)
int Soil_Bgc::n_org_uptake = 0;   // NORG, default off
long long Soil_Bgc::norg_guard = 0;
int Soil_Bgc::n_extract_limiter = 0;     // Fix G1 (v5n), default off (legacy)
double Soil_Bgc::n_extract_tau = 0.2;    // G1 limiter time scale (month fraction)
int Soil_Bgc::n_netnmin_rescale_guard = 0;  // Fix G3 (v5n), default off (legacy)

/** Fix G3 (v5n): legacy N-budget rescale of net N mineralisation, with an
*   optional guard against a negative (sign-flipping) scale factor.
*   Refs (G3): no published source for the fix (code: Soil_Bgc::deltan, the N-budget rescale of net N mineralisation inherited from TEM / DOS-TEM); principle: a scale factor applied to a signed flux must be >= 0, otherwise mineralising layers become immobilising and vice versa; net N mineralisation / immobilisation as the balance of gross mineralisation and microbial uptake (Schimel & Bennett 2004, doi:10.1890/03-8002); immobilisation limited by available mineral N in CLM-CN (Thornton et al. 2007, doi:10.1029/2006GB002868). */
double Soil_Bgc::rescaleNetNmin(double netnmin[], const int n, const double nminadj,
                                const double totnetnmin, const int guard) {
  if (totnetnmin != 0.0) {
    double nscale = nminadj/totnetnmin;
    if (std::isfinite(nscale)) {
      if (guard == 1 && nscale < 0.0) {
        return nscale;   // G3: do not flip the sign of net mineralisation
      }
      for(int i=0; i<n; i++) {
        netnmin[i] *= nscale;
      }
    }
    return nscale;
  }
  return 1.0;
}

/** RESC (section 85): per-layer limit of net immobilisation by the layer's own AVLN (n_rescale_mode 1), see include/RescaleMode.h. */
double Soil_Bgc::limitImmobilisation(double netnmin[], const double avln[], const int n, const double tau) {
  double tot = 0.0;
  for (int i = 0; i < n; i++) {
    if (netnmin[i] < 0.0) { netnmin[i] = -limitedExtraction(-netnmin[i], avln[i], tau); }
    tot += netnmin[i];
  }
  return tot;
}

/** Fix G1 (v5n): AVLN part of the root N extraction r from a pool A.
*   Refs (G1/G2): plant N uptake is a saturating (Michaelis-Menten) function of soil available N in TEM (Raich et al. 1991, doi:10.2307/1941899; McGuire et al. 1992, doi:10.1029/92GB00219); demand-based uptake is down-regulated when soil mineral N cannot supply it (Thornton et al. 2007, doi:10.1029/2006GB002868); arctic/boreal plants also take up organic N (Nasholm et al. 1998, doi:10.1038/31921; Schimel & Bennett 2004, doi:10.1890/03-8002); a zero-order sink drives a non-negative ODE state below zero in finite time, which no step-size reduction can avoid, positivity needs a state-dependent sink (Shampine et al. 2005, doi:10.1016/j.amc.2004.12.011; Burchard et al. 2003, doi:10.1016/S0168-9274(03)00101-6). */
// v5q-d2m-gate (d2m_transfer_gate 1): gate depth and receiver weights, see Soil_Bgc.h.
// Refs: Koven et al. 2009, doi:10.1029/2009GL040150 (no advective SOM transport in
//   permafrost); Koven et al. 2013, doi:10.5194/bg-10-7109-2013 and Lawrence et al. 2019 (CLM5),
//   doi:10.1029/2018MS001583: vertical SOM transport only within the active layer, gated on
//   max(altmax, altmax_lastyear), none where ALT = 0 (CTSM SoilBiogeochemLittVertTransp code).
//   The f-scaling of the dvmdostem transfer and the restart variable: no published source.
double Soil_Bgc::d2mGateDepth(const double ald_runmax, const double ald_prevyr) {
  const double a = (ald_runmax > 0.0) ? ald_runmax : 0.0;   // MISSING_D (< 0) -> 0
  const double b = (ald_prevyr > 0.0) ? ald_prevyr : 0.0;
  return fmax(a, b);
}
double Soil_Bgc::d2mGateReceivers(const int n, const int type[], const double z[], const double dz[],
                                  const double xtopmlthick, const double zgate, double w[]) {
  double mlleft = xtopmlthick, etot = 0.0;
  for (int il = 0; il < n; il++) { w[il] = 0.0; }
  for (int il = 0; il < n; il++) {   // same receiver set as legacy step 4)
    if (type[il] != 3) { continue; }
    const double thick = fmin(dz[il], mlleft);
    mlleft -= thick;
    const double e = fmax(0.0, fmin(zgate - z[il], thick));   // part of the receiver above zgate
    w[il] = e; etot += e;
    if (mlleft <= 0.0) { break; }
  }
  if (!(etot > 0.0) || !(zgate > 0.0)) { for (int il = 0; il < n; il++) { w[il] = 0.0; } return 0.0; }
  for (int il = 0; il < n; il++) { w[il] /= etot; }
  return etot / xtopmlthick;
}

// v5q-ndrain (n_leach_fix 1): per-layer removal of the booked leaching loss; zone and fdz
// exactly as prepareIntegration() builds totdzliq / totdzavln. See Soil_Bgc.h.
double Soil_Bgc::leachLayers(const int n, const double z[], const double dz[], const double liq[],
                             const double avln[], const double draindepth, const double drain,
                             const double over, double ndrain[]) {
  double wl[MAX_SOI_LAY] = {0.0}, wa[MAX_SOI_LAY] = {0.0}, sl = 0.0, sa = 0.0;
  const int nn = (n < MAX_SOI_LAY) ? n : MAX_SOI_LAY;
  for (int i = 0; i < nn; i++) {
    ndrain[i] = 0.0;
    double fdz = 0.0;
    if ((z[i] + dz[i]) <= draindepth) { fdz = 1.0; }
    else if (z[i] < draindepth) { fdz = (draindepth - z[i]) / dz[i]; }
    wl[i] = fmax(0., liq[i]) * fdz; wa[i] = fmax(0., avln[i]) * fdz; sl += wl[i]; sa += wa[i];
  }
  if (nn <= 0) { return 0.0; }
  if (drain != 0.0) {
    if (sa > 0.0)      { for (int i = 0; i < nn; i++) { ndrain[i] = drain * (wa[i] / sa); } }
    else if (sl > 0.0) { for (int i = 0; i < nn; i++) { ndrain[i] = drain * (wl[i] / sl); } }
    else               { ndrain[0] = drain; }
  }
  ndrain[0] += over;
  double t = 0.0;
  for (int i = 0; i < nn; i++) { t += ndrain[i]; }
  return t;
}

// v5q-leach-curn (n_leach_curn_fix 1): drainage-zone AVLN from a given state; same zone / fdz /
// break as prepareIntegration(). See Soil_Bgc.h.
double Soil_Bgc::drainZoneAvln(const int n, const double z[], const double dz[], const double avln[],
                               const double draindepth) {
  double s = 0.0;
  const int nn = (n < MAX_SOI_LAY) ? n : MAX_SOI_LAY;
  for (int i = 0; i < nn; i++) {
    if ((z[i] + dz[i]) <= draindepth) { s += fmax(0., avln[i]); }
    else if (z[i] < draindepth) { s += fmax(0., avln[i]) * ((draindepth - z[i]) / dz[i]); }
    else { break; }
  }
  return s;
}

// NLOSS (n_don_leach 1): DON leaching per layer, see Soil_Bgc.h / ModelData.h.
double Soil_Bgc::donLayers(const int n, const double z[], const double dz[], const double liq[],
                           const double orgn[], const double draindepth, const double qdrain,
                           const double qover, const double sol, double don[]) {
  const int nn = (n < MAX_SOI_LAY) ? n : MAX_SOI_LAY;
  double wo[MAX_SOI_LAY] = {0.0}, so = 0.0, sl = 0.0;
  for (int i = 0; i < nn; i++) {
    don[i] = 0.0;
    double fdz = 0.0;
    if ((z[i] + dz[i]) <= draindepth) { fdz = 1.0; }
    else if (z[i] < draindepth) { fdz = (draindepth - z[i]) / dz[i]; }
    wo[i] = fmax(0., orgn[i]) * fdz; so += wo[i]; sl += fmax(0., liq[i]) * fdz;
  }
  if (nn <= 0 || !(sol > 0.0)) { return 0.0; }
  if (sl > 0.0 && so > 0.0 && qdrain > 0.0) {
    const double drain = sol * so / sl * qdrain;
    for (int i = 0; i < nn; i++) { don[i] = drain * (wo[i] / so); }
  }
  if (liq[0] > 0.0 && qover > 0.0) { don[0] += sol * fmax(0., orgn[0]) / liq[0] * qover; }
  double t = 0.0;
  for (int i = 0; i < nn; i++) { t += don[i]; }
  return t;
}

double Soil_Bgc::limitedExtraction(const double r, const double A, const double tau) {
  if (!(r > 0.0)) {
    return r;
  }
  const double cap = tau * r;
  if (A >= cap) {
    return r;
  }
  if (!(A > 0.0)) {
    return 0.0;
  }
  return r * (A / cap);
}

Soil_Bgc::Soil_Bgc(): nfeed(false), avlnflg(false), baseline(false),
                      d2wdebrisc(UIN_D), d2wdebrisn(UIN_D),
                      mossdeathc(UIN_D), mossdeathn(UIN_D), kdshlw(UIN_D),
                      kddeep(UIN_D), decay(UIN_D), nup(UIN_D), totdzliq(UIN_D),
                      totdzavln(UIN_D), totnetnmin(UIN_D), totnextract(UIN_D) {
  
  for (int i = 0; i < MAX_SOI_LAY; ++i) {
    ltrflc[i] = UIN_D;
    ltrfln[i] = UIN_D;
    ch4_prod_rawc_monthly[i] = UIN_D;
    ch4_prod_soma_monthly[i] = UIN_D;
    ch4_prod_sompr_monthly[i] = UIN_D;
    ch4_prod_somcr_monthly[i] = UIN_D;
    ch4_oxid_monthly[i] = UIN_D;
    rtnextract[i] = UIN_D;
  }
};


Soil_Bgc::~Soil_Bgc() {
};

/** Writes Carbon values from the bd structure (BGC Data) into each soil
 *  layer held in the Ground object.
*/
void Soil_Bgc::assignCarbonBd2LayerMonthly() {
  Layer* currl = ground->fstsoill;

  while(currl!=NULL) {
    if(currl->isSoil) {
      currl->rawc  =  bd->m_sois.rawc[currl->solind-1];
      currl->soma  =  bd->m_sois.soma[currl->solind-1];
      currl->sompr =  bd->m_sois.sompr[currl->solind-1];
      currl->somcr =  bd->m_sois.somcr[currl->solind-1];
    } else {
      break;
    }

    currl = currl->nextl;
  }

  ground->organic.shlwc = bd->m_soid.shlwc;
  ground->organic.deepc = bd->m_soid.deepc;
  // What about mineral C ??
}

/*
  Tridiagonal matrix algorithm used for solving the reaction-
  diffusion equation in CH4Flux function. Matrix is composed
  of the Crank-Nicolson discretization for the equation with
  A the lower diagonal, B the main diagonal, and C the upper
  diagonal, D is the right-hand side of the discretization to
  be solved for and X is the solution output following the 
  algorithm. There exist other Crank-Nicolson and tridiagonal
  solvers in DVM-DOS-TEM. This one was developed from work in
  Peat-dos-tem, published in Fan et al., 2013. This solver 
  has since been modified to work with DVM-DOS-TEM and thus
  remains independent to the other solvers present elsewhere
  in the code.
*/
void Soil_Bgc::TriSolver(int matrix_size, double *A, double *B, double *C, double *D, double *X) {
    // Forward elimination
    for (int i = 1; i < matrix_size; i++) { 
        double xmult = A[i] / B[i - 1];    // A[i] not A[i-1] used as  A[-1] is
        B[i] -= xmult * C[i - 1];          // unused given open upper boundary 
        D[i] -= xmult * D[i - 1];
    }

    // Backward substitution
    X[matrix_size - 1] = D[matrix_size - 1] / B[matrix_size - 1]; 
    for (int i = matrix_size - 2; i >= 0; i--) { 
        X[i] = (D[i] - C[i] * X[i + 1]) / B[i];
    }
}

/*
  This function is called to calculate methane fluxes and
  update the soil methane pool. Production (methanogenesis),
  oxidation (methanotrophy), and transport pathways, 
  diffusion, ebullition, and plant-mediation are calculated
  here. This function is fairly self-contained, with fluxes 
  and updates to the pool somewhat independent of the rest
  of the code. However, methane calculation rely heavily on 
  determination of the water table to delineate anoxic and
  oxic processes. Also, soil organic matter (SOM) stocks are 
  used to determine methane production with the subsequent 
  carbon removed from the SOM pools in Integrator.cpp. This 
  is a continuation from code developed by Y. Mi.  
*/
void Soil_Bgc::CH4Flux(const int mind, const int id) {
  if (ch4_conserve == 1) { CH4FluxConserve(mind, id); return; }
  // Initial atmospheric CH4 concentration upper boundary condition
  // Fan et al. 2010 supplement Eq. 13. Units: umol L^-1
  // Convert ppb to umolL^-1
  // 1 ppb = 1 nmol CH4 / 1 mol air
  // 1 nmol = 0.001 umol
  // C [umol/mol] = C [ppb] / 1000
  // Using the ideal gas law for air at 25degC and 1 atm
  // pV = nRT -> nRT/p = V [m3/mol] = 0.001 V [L/mol]
  // (8.31 * 298) / 101325 = 0.02444 [m3/mol] = 24.45 [L/mol]
  // C [umol/L] = C[umol/mol] / [L/mol] = [ppb] / 1000 / 24.45
  // C [umol/L] = C[ppb] / 24450
  const double upper_bound = ed->atmospheric_ch4 / 24450;
  // Defining hourly time step
  double dt = 1.0 / HR_IN_DAY;
  // Unit conversion factors
  // Rates are in umol L^-1 hr^-1 unless stated in variable name
  // To convert from umol L^-1 hr^-1 to g C m^-3 hr^-1:
  // 1 umol C = 12e-6 g C
  // 1 L^-1   = 1000  m^-3
  // multiplying by the layer thickness dz gives m^-2
  double convert_umolL_to_gm3 = 0.012;
  // From Fan Eq. 8, components of CH4 mass balance prior to solver
  // equal to prod - oxid - ebul - plant, units : umol L^-1 hr^-1
  // representing the reaction term in the reaction-diffusion equation
  double reaction_term = 0.0;
  // Diffusion-specific efflux from top soil layer to atmosphere
  // in units umolL^-1hr^-1, umolL^-1day^-1, gm^-2day^-1 respectively
  double diff_efflux = 0.0;
  double diff_efflux_daily = 0.0;
  double diff_efflux_gm2day = 0.0;
  // Individual layer fluxes production, ebullition, oxidation
  // plant-mediation declared in loop to sum pfts, units : umol L^-1 hr^-1
  double prod = 0.0;
  double ebul = 0.0;
  double ebul_efflux = 0.0;
  double oxid = 0.0;
  // Individual layer fluxes units : g m^-2 hr^-1
  double prod_gm2hr = 0.0;
  double ebul_gm2hr = 0.0;
  double ebul_efflux_gm2hr = 0.0;
  double oxid_gm2hr = 0.0;
  double plant_gm2hr = 0.0;
  // Flux components cumulated over a day in units of umol L^-1 day^-1
  double plant_daily = 0.0;
  double ebul_daily = 0.0;
  // Flux components cumulated over a day in units of g m^-2 day^-1
  double plant_gm2day = 0.0;
  double ebul_gm2day = 0.0;
  double ebul_efflux_gm2day = 0.0;
  double oxid_gm2day = 0.0;
  double efflux_gm2day = 0.0;
  // Bunsen solubility coefficient (bun_sol - SB) in vol CH4/ vol H2O. Fan et al. 2010
  // bun_sol is used as volume in the ideal gas law. What is referred to as the mass-based
  // Bunsen solubility coefficient (SM) in Fan et al. 2010 supplement Eq. 16 we are
  // referring to as the max concentration for which methane can remain dissolved
  // (i.e. not a bubble) this is first calculated in mol m^3 then converted to umol L^1
  double bun_sol = 0.0;
  double ch4_molm3_thresh = 0.0;
  double ch4_umolL_thresh = 0.0;
  // Pressure on ch4 used in Fan Eq. 16 for ebullition calculation
  // consisting of atmospheric (Pstd) and hydrostatic pressure (p_hydro)
  double p_hydro = 0.0;
  double pressure_ch4 = 0.0;

  updateKdyrly4all();

  // Defining number of soil layers
  int numsoill = cd->m_soil.numsl;
  // Defining number of layers for solving (including boundaries)
  int numlay = numsoill + 1;

  // Storing pool + reaction term * dt prior to solver for calculating efflux
  double prev_pool_R[MAX_SOI_LAY] = {0};

  // For storing methane movement data by layer for output
  double ch4_ebul_layer[MAX_SOI_LAY] = {0};
  double ch4_oxid_layer[MAX_SOI_LAY] = {0};

  // Tridiagonal matrix components
  double main_diagonal[numlay] = {0};
  double lower_diagonal[numlay] = {0};
  double upper_diagonal[numlay] = {0};
  double solver_rhs[numlay] = {0};
  // Outputting solution to solver
  double solution[numlay] = {0};

  // alpha constant in crank nicolson discretization, Ddt/2dx^2
  double alpha = 0.0;
  // Storing diffusion coefficient
  double diff[numlay] = {0};

  // ch4 production responses: kdc_ch4 * Tresp(q10) * SOM pool, Fan Eq. 9
  double prod_rawc_ch4[MAX_SOI_LAY] = {0};
  double prod_soma_ch4[MAX_SOI_LAY] = {0};
  double prod_sompr_ch4[MAX_SOI_LAY] = {0};
  double prod_somcr_ch4[MAX_SOI_LAY] = {0};

  // Temperature response (q10) for unsaturated and saturated layers
  double TResp_unsat = 0.0;
  double TResp_sat = 0;

  // Function of LAI to describe relative plant size for ch4 transport
  double fLAI[NUM_PFT];

  //Looping through pfts and assigning fgrow (0-1) from Fan Eq. 20
  for(int ip=0; ip<NUM_PFT; ip++){
    if(cd->m_vegd.ffoliage[ip]<=0){
      fLAI[ip] = 0;
    } else{
      fLAI[ip] = cd->m_vegd.ffoliage[ip];
    }
  }

  // Setting layer pointer to track current layer
  Layer *currl;

  // Setting layer pointer to track layer containing the water table
  Layer *wtlayer = ground->fstshlwl;

  int il; // manual layer index tracker

  for (int j = 1; j <= HR_IN_DAY; j++) { // Time-stepping loop
    // for (int j = 1; j <= HR_IN_DAY; j++) { // Time-stepping loop

    // PRE-CALCULATE DIFFUSION AND DETERMINE STABLE TIME STEP
    double dt_stable = dt; // Start with default dt = 1.0/24.0
    
    currl = ground->lstsoill;
    il = numsoill - 1;
    
    while (!currl->isMoss){
      // Calculate diffusion coefficient (same as later in code)
      double saturated_fraction = ((currl->z + currl->dz) - ed->d_sois.watertab) / currl->dz;
      saturated_fraction = fmax(0.0, fmin(1.0, saturated_fraction));
      
      double tortuosity_sat = 0.66 * currl->getVolWater() * pow(currl->getVolWater() / (currl->poro), 3.0);
      double tortuosity_unsat = 0.66 * currl->getVolAir() * pow(currl->getVolAir() / currl->poro, 3.0);
      double tortuosity = pow(tortuosity_sat, saturated_fraction) * pow(tortuosity_unsat, 1 - saturated_fraction);
      
      double ch4_diffusion_coefficient = pow(CH4DIFFW, saturated_fraction) * pow(CH4DIFFA, 1 - saturated_fraction);
      diff[il] = ch4_diffusion_coefficient * tortuosity * pow((currl->tem + 273.15) / 293.15, 1.75);
      
      // Check stability
      double alpha_test = (diff[il] * dt_stable) / (2 * currl->dz * currl->dz);
      if (alpha_test > 0.5){
        double dt_layer = 0.5 * 2 * currl->dz * currl->dz / diff[il];
        dt_stable = fmin(dt_stable, dt_layer);
      }
      
      currl = currl->prevl;
      il--;
    }
    
    // Apply the globally stable time step
    if (dt_stable < dt) {
      BOOST_LOG_SEV(glg, warn) << "CH4 alpha unstable, using dt = " << dt_stable << " instead of " << dt;
      dt = dt_stable;
    }

    double total_ch4_before = 0.0;

    // zeroing rate-limiters before loading from parameter files
    double krawc_ch4, ksoma_ch4, ksompr_ch4, ksomcr_ch4 = 0.0;

    currl = ground->lstsoill; // reset currl to bottom of the soil stack
    il = numsoill - 1;        // reset manual layer index tracker. From 1 to allow future moss layer inclusion

    // For the mass balance we include boundary conditions
    // final layer concentration to enforce zero flux or
    // closed boundary
    total_ch4_before += currl->ch4;

    while (!currl->isMoss){

      // Unit conversion factors
      // Rates are in umol L^-1 hr^-1 unless stated in variable name
      // To convert from umol L^-1 hr^-1 to g C m^-3 hr^-1:
      // 1 umol C = 12e-6 g C
      // 1 L^-1   = 1000  m^-3
      // multiplying by the layer thickness dz gives m^-2
      // converting umol L^-1 to g m^-2
      double convert_umolL_to_gm2 = convert_umolL_to_gm3 * currl->dz;
      // converting g m^-2 to umol L^-1
      double convert_gm2_to_umolL = 1 / convert_umolL_to_gm2;

      // Diffusion coefficient calculation:
      // Scaling factor for when layer contains the water table
      double saturated_fraction = ((currl->z + currl->dz) - ed->d_sois.watertab) / currl->dz;
      // If layer above water table 0.0, if below 1.0
      saturated_fraction = fmax(0.0, fmin(1.0, saturated_fraction));
      // Locate water table based on saturated fraction
      if (0.0 < saturated_fraction && saturated_fraction < 1.0){
        wtlayer = currl;
      }
      // Logarithmic interpolations between saturated and unsaturated tortuosity
      double tortuosity_sat = 0.66 * currl->getVolWater() * pow(currl->getVolWater() / (currl->poro), 3.0);
      double tortuosity_unsat = 0.66 * currl->getVolAir() * pow(currl->getVolAir() / currl->poro, 3.0);
      double tortuosity = pow(tortuosity_sat, saturated_fraction) * pow(tortuosity_unsat, 1 - saturated_fraction);

      // Logarithmic interpolations between diffusion coefficient in water and in air
      double ch4_diffusion_coefficient = pow(CH4DIFFW, saturated_fraction) * pow(CH4DIFFA, 1 - saturated_fraction);

      // ch4_diffusion_coefficient in the atmosphere (physical constant) scaled by temperature
      // Fan et al. 2013 supplement eq. 11
      diff[il] = ch4_diffusion_coefficient * tortuosity * pow((currl->tem + 273.15) / 293.15, 1.75);

      // alpha = (diff[il] * dt) / (2 * currl->dz * currl->dz);
      // Testing alpha stability (a < 0.5) and implementing
      // a time correction factor if needed
      // if (alpha > 0.5){
      //   BOOST_LOG_SEV(glg, warn) << " CH4 alpha unstable, implementing correction factor ";
      //   dt = 0.5 * 2 * currl->dz * currl->dz / diff[il];
      //   alpha = (diff[il] * dt) / (2 * currl->dz * currl->dz);
      // }

      // conditioning for very low values in solver
      // which can cause instabilities
      // if (alpha<1e-12){
      //   alpha = 1e-12;
      // }

      // Populating internal nodes of tridiagonal matrix
      lower_diagonal[il] = -alpha;
      upper_diagonal[il] = -alpha;
      main_diagonal[il] = 1 + 2 * alpha;

      // Ebullition:
      // Calculate ebullition before plant transport or oxidation which depend on
      // ch4 concentration. If bubble pops within a layer, there is time within
      // the calculation to oxidize, emit that ch4.
      // Here ebul is used to store any ebullition flux calculated, this is then
      // assigned to ebul_efflux if the watertable is at the surface of the soil
      // column, otherwise, ebul is reassigned to the layer containing the water
      // table. However, we may assume some preferential ebullition pathways,
      // so a fraction of ebullition results in efflux.
      // This assump- tion is supported by the fact that wetland soils are generally very porous,
      // the relative pore volume being often greater than 90% [Scheffer and Schachtschabel, 1982],
      // and the finding that the velocity of bubbles ascending in pure water lies in the order of
      // 1- 10 cm s -1 [e.g. Shafer and Zare, 1991].

      // Fan 2013 Eq. 15. Bunsen solubility coefficient (m3 CH4 / m3 water)
      // Yamamoto, S. - Solubility of Methane in Distilled Water and Seawater
      bun_sol = 0.05708 - 0.001545 * currl->tem + 0.00002069 * currl->tem * currl->tem;

      // Hydrostatic pressure P = rho * g * h
      p_hydro = DENLIQ * G * (currl->z + (currl->dz / 2.0) - ed->d_sois.watertab);
      // fmax catch so pressure is never lower than atmospheric pressure
      pressure_ch4 = fmax(Pstd, Pstd + p_hydro);

      // Converting volume to concentration per vol (n [mol / m3]) using ideal gas law pV=nRT
      ch4_molm3_thresh = pressure_ch4 * bun_sol / (GASR * (currl->tem + 273.15)); 
      // Converting mol / m3 to umol / L
      ch4_umolL_thresh = ch4_molm3_thresh * 1e6 * 1e-3 * currl->poro;

      if (currl->tem>0.0){// if not frozen ebullition can occur from this layer
        // only return positive ebullition values, negative could occur within the same layer
        // threshold is scaled as per Wania et al. 2010 on overprediction of threshold for ebullition
        ebul = fmax(0.0, saturated_fraction * (currl->ch4 - ch4_umolL_thresh * 0.125) * calpar.ch4_ebul_rate);
      } else {
        ebul = 0.0;
      }

      // if watertable is not at surface and in the same layer ignore flux
      // however if there is surface ponding calculated assume ebullition
      if (wtlayer != ground->fstsoill && wtlayer == currl){// && ed->d_soi2l.magic_puddle == 0.0){
        ebul = 0.0;
      }

      // if watertable at soil surface ch4 is emitted out of the system 
      // and the soil surface layer is not frozen
      if (wtlayer == ground->fstsoill && ground->fstmossl->tem > 0.0){
        ebul_efflux = ebul;
        ebul = 0.0;
      } else if (wtlayer != ground->fstsoill && ground->fstmossl->tem > 0.0){
        // ch4 is transfered out of current layer to layer containing water table
        // redistribution is necessary so transfered ch4 can be oxidized or emitted
        // via plant-mediate transport
        // ebul_efflux = 0.0;
        // currl->ch4 -= ebul;
        // wtlayer->ch4 += ebul;

        // OR 50% is emitted via preferential pathways - this number could be tuned to
        // represent the partitioning between plant, ebullition, and diffusion fluxes
        // ebul_efflux = 0.5 * ebul;
        // currl->ch4 -= ebul;
        // wtlayer->ch4 += ebul - 0.5 * ebul;
        // i.e. half ebullition is reassigned and half is emitted

        // This could also be calculated based on distance from soil surface:
        // the below equation cannot result in a fraction greater than 1, and
        // scales based on distance and porosity. If porosity is 0.9 (i.e. fibric)
        // frac_ebul will be equal >0.05 at 1m depth. For 0.7 porosity (i.e humic-
        // mineral) frac_ebul will be equal to <0.02 at 1m depth. This can be
        // adjusted and may need to be a parameter.
        double frac_ebul = exp(-(currl->z / currl->poro));
        ebul_efflux = frac_ebul * ebul;
        currl->ch4 -= ebul;
        wtlayer->ch4 += ebul - ebul_efflux;
      } // else ebul is only redistributing CH4 between unfrozen layers

      ebul_gm2hr = ebul * convert_umolL_to_gm2;
      ebul_efflux_gm2hr = ebul_efflux * convert_umolL_to_gm2;

      // summing ch4 for conservation testing, following ebullition calculation due to 
      // layer ch4 reassignment
      total_ch4_before += currl->ch4;

      // assiging calibrated rate limiting parameters
      krawc_ch4 = bgcpar.kdrawc_ch4[il];
      ksoma_ch4 = bgcpar.kdsoma_ch4[il];
      ksompr_ch4 = bgcpar.kdsompr_ch4[il];
      ksomcr_ch4 = bgcpar.kdsomcr_ch4[il];

      //Plant-mediation:
      double pft_transport[NUM_PFT] = {0};
      double plant = 0.0;

      for(int ip=0; ip<NUM_PFT; ip++){
        double layer_pft_froot = cd->m_soil.frootfrac[il][ip];

        // Fan 2013, Eq 19, rate constant for plant-aided CH4 transport
        // (hr^-1) = 1.0 in (Zhuang, 2004) for depth in cm, here depth in m
        // See [Shannon and White, 1994; Shannon et al., 1996; Dise, 1993, Walter 1998] 
        // for pft transport capacity
        if (currl->tem>0.0){
          pft_transport[ip] = calpar.ch4_transport_rate * layer_pft_froot * currl->ch4 * chtlu->transport_capacity[ip] * fLAI[ip] * ed->m_soid.rtdpthawpct;
        } else{
          pft_transport[ip] = 0.0;
        }

        // Catch for negative values
        if (pft_transport[ip] < 0.0){
          pft_transport[ip] = 0.0;
        }

        // accumulating across all pfts, assuming 50% oxidation in rhizosphere
        plant += 0.5 * pft_transport[ip];

        //Storing plant transport values for output
        bd->d_soi2a.ch4_transport[il][ip] = 0.5 * pft_transport[ip] * convert_umolL_to_gm2;
      }

      // unit conversion
      plant_gm2hr = plant * convert_umolL_to_gm2;

      //Oxidation:
      // Accounting for subzero microbial activity but reduced q10
      // Added prior to current development and shows improved seasonality
      if (currl->tem >= -2.0 && currl->tem < 0.00001){
        TResp_unsat = 0.25 * getQ10(calpar.oxidq10_ch4, calpar.oxidTref_ch4);
        TResp_sat = 0.25 * getQ10(calpar.prodq10_ch4, calpar.prodTref_ch4);
      } else if(currl->tem < -2.0){
        TResp_unsat = 0.0;
        TResp_sat = 0.0;
      } else{
        TResp_unsat = getQ10(calpar.oxidq10_ch4, currl->tem - calpar.oxidTref_ch4);
        TResp_sat = getQ10(calpar.prodq10_ch4, currl->tem - calpar.prodTref_ch4);
      }

        // Fan 2013 Eq 18, Vmax and km are Michaelis-Menten kinetics parameters.
        // Plant is added here to account for 50% rhizospheric oxidation in the same layer
        oxid = (1 - saturated_fraction) * (calpar.oxidVmax_ch4 * currl->ch4 * TResp_unsat / (calpar.oxidkm_ch4 + currl->ch4)) + plant;

        if (oxid < 0.000001){
          oxid = 0.0;
        }

        // unit conversion
        oxid_gm2hr = oxid * convert_umolL_to_gm2;

        // accumulating to monthly to add to RH output
        ch4_oxid_monthly[il] += oxid_gm2hr;

        // Production:
        // Fan Eq. 9: rate constant * carbon pool * Q10
        // Saturated fraction required carbon pool extraction d_soi2soi.ch4
        if (tmp_sois.rawc[il] > 0.0){
          prod_rawc_ch4[il] = saturated_fraction * (krawc_ch4 * tmp_sois.rawc[il] * TResp_sat);
          bd->d_soi2soi.ch4_rawc[il] += fmin(prod_rawc_ch4[il], tmp_sois.rawc[il]);
        } else {
          prod_rawc_ch4[il] = 0.0;
        }

        if (tmp_sois.soma[il] > 0.0){
          prod_soma_ch4[il] = saturated_fraction * (ksoma_ch4 * tmp_sois.soma[il] * TResp_sat);
          bd->d_soi2soi.ch4_soma[il] += fmin(prod_soma_ch4[il], tmp_sois.soma[il]);
        } else {
          prod_soma_ch4[il] = 0.0;
        }

        if (tmp_sois.sompr[il] > 0.0){
          prod_sompr_ch4[il] = saturated_fraction * (ksompr_ch4 * tmp_sois.sompr[il] * TResp_sat);
          bd->d_soi2soi.ch4_sompr[il] += fmin(prod_sompr_ch4[il], tmp_sois.sompr[il]);
        } else {
          prod_sompr_ch4[il] = 0.0;
        }

        if (tmp_sois.somcr[il] > 0.0){
          prod_somcr_ch4[il] = saturated_fraction * (ksomcr_ch4 * tmp_sois.somcr[il] * TResp_sat);
          bd->d_soi2soi.ch4_somcr[il] += fmin(prod_somcr_ch4[il], tmp_sois.somcr[il]);
        } else {
          prod_somcr_ch4[il] = 0.0;
        }

        prod_gm2hr = (prod_rawc_ch4[il] + prod_soma_ch4[il] + prod_sompr_ch4[il] + prod_somcr_ch4[il]);

        // Fan 2013 Eq. 9, converted back to umolL^-1hr^-1 for solver
        prod = (convert_gm2_to_umolL)*prod_gm2hr;

        // Accumulating to daily fluxes
        plant_gm2day += plant_gm2hr; // cumulated over 1 day, 24 time steps, Y.MI - in units of g m^-2 day^-1

        oxid_gm2day += oxid_gm2hr; // cumulated over 1 day, 24 time steps, Y.MI

        ebul_gm2day += ebul_gm2hr;               // cumulated over 1 time step, 1 hour - in units of g m^-2 day^-1
        ebul_efflux_gm2day += ebul_efflux_gm2hr; // cumulated over 1 time step, 1 hour - in units of g m^-2 day^-1

        // Accumulating ebullitions per layer across timesteps for output
        ch4_ebul_layer[il] += ebul_gm2hr;
        ch4_oxid_layer[il] += oxid_gm2hr;

        // modifying the reaction term to include inward and outward fluxes
        // only consider ebullition if it removes ch4 from the soil pool
        reaction_term = prod - oxid - ebul_efflux - plant;

        prev_pool_R[il] = currl->ch4 + reaction_term * dt;

        if (currl->prevl->isMoss){
          // impose atmospheric concentration for upper boundary
          solver_rhs[il] = alpha * upper_bound + (1 - 2 * alpha) * currl->ch4 + alpha * currl->nextl->ch4 + dt * reaction_term;
        } else if (currl->nextl->isRock){
        // impose closed boundary condition (i.e. zero flux) at lower boundary
        solver_rhs[il] = alpha * currl->prevl->ch4 + (1 - 2 * alpha) * currl->ch4 + alpha * currl->ch4 + dt * reaction_term;
      } else {
        // otherwise use standard discretization
        solver_rhs[il] = alpha * currl->prevl->ch4 + (1 - 2 * alpha) * currl->ch4 + alpha * currl->nextl->ch4 + dt * reaction_term;
      }

      currl = currl->prevl;
      il--; // Incrementing manual layer index tracker
      }

    // For the mass balance we include boundary conditions
    // atmospheric concentration for upper 
    total_ch4_before += upper_bound;
    
    // Populating external nodes
    // Open upper boundary condition
    main_diagonal[0] = 1.0;
    upper_diagonal[0] = 0.0;  // No coupling with the next layer
    lower_diagonal[0] = 0.0;  // Set to zero but not used in solver
    solver_rhs[0] = upper_bound;        // Fixed concentration at the upper boundary

    // Lower boundary condition (no flux)
    main_diagonal[numlay - 1] = 1.0;
    upper_diagonal[numlay - 1] = 0.0;
    lower_diagonal[numlay - 1] = -1.0;//0.0;
    solver_rhs[numlay - 1] = 0.0;//ground->lstsoill->ch4; // Match last soil layer

    // Track flux out of the upper boundary considering the properties of the first
    // non-moss soil layer
    double upper_flux = diff[1] * (prev_pool_R[1] - upper_bound) / ground->fstshlwl->dz;

    // Solve tridiagonal system

    // TriSolver(matrix_size, *A, *D, *C, *B, *X)

    // Matrix equation: A X = B, X = A^-1 B

    // |  d1  c1  0   0  .  0  |   | x1 |   | b1 |
    // |  a2  d2  c2  0  .  0  |   | x2 |   | b2 |
    // |  0  a3  d3  c3  0  0  |   | x3 |   | b3 |
    // |  .  .              .  | x | .. | = | .. |
    // |  .  .              .  |   | .. |   | .. |
    // |  .  .             cn  |   | .. |   | .. |
    // |  0  0  0  0   an  dn  |   | xn |   | bn |

    // B (or V) is known state, X (or V replaced) is solution,
    // A, D, C are used to construct tridiagonal matrix
    // A and C are equal subdiagonals
    // D is the main diagonal

    // generally for crank nicolson discretization:
    //  r = dt / (dx)^2
    //  a = -r/2, c = -r/2
    //  d = (1 + r)
    //  b = (r/2) (x^n_i+1) + (1-r)(x^n_i) + (r/2)(x^n_i-1)
    //  assuming dCh4/dt = d^2Ch4/dx^2
    //  see: https://www.quantstart.com/articles/Crank-Nicholson-Implicit-Scheme/

    // In our case this is not simply linear diffusion as
    // we have production, oxidation, plant-transport, and
    // ebullition transport processes. This is called the
    // Reaction-Diffusion equation, and is considered  by our
    // partial_delta_ch4 term which adds/subtracts
    // from our layer concentrations, and a varying diffusion
    // coefficient, and these must be considered
    // when we find our solution.

    // Assuming the reaction-diffusion equation is
    // dCh4/dt = d^2Ch4/dx^2 + f(u, x)

    // In our matrix form this looks similarly to
    // A X = B + f(u,x)
    // where f(u,x) = dt * (prod - oxid - plant - ebul)
    // to be converted to a pool for comparison with
    // current ch4 pool distribution. A is our
    // tridiagonal matrix which we can remove a factor
    // r / sigma from
    // Dg dt/dx**2 A X = B + f(u,x)
    // A X = (B + f(u,x)) * dx**2 / Dg * dt
    // where diagonals of matrix A become factors of
    // the inverse of r or sigma.

    TriSolver(numlay, lower_diagonal, main_diagonal, upper_diagonal, solver_rhs, solution);

    currl = ground->fstshlwl; //reset currl to top of the soil stack
    il = 1; //Reset manual layer index tracker. From 1 to allow moss layer in future

    // Conservation check
    double total_ch4_after = 0.0;

    total_ch4_after += upper_bound;

    while(currl && currl->isSoil){

      currl->ch4 = solution[il];
      total_ch4_after += currl->ch4;

      currl = currl->nextl;
      il++;

    }

    // summing additional final soil layer to account for boundary condition
    total_ch4_after += currl->prevl->ch4;
    // Adjust the conservation by summing the flux leaving the system
    total_ch4_after += upper_flux * dt;

    if (fabs(total_ch4_after - total_ch4_before) > 0.1 * total_ch4_before) {
      BOOST_LOG_SEV(glg, warn) << "CH4 conseveration violated! Difference: " << total_ch4_after - total_ch4_before;
    }

    diff_efflux_daily += upper_flux; // flux cumulated over 1 day, 24 time steps, Y.MI
  }

  //Storing daily CH4 movement for output
  for(int layer=0; layer<MAX_SOI_LAY; layer++){
    bd->d_soi2soi.ch4_ebul[layer] = ch4_ebul_layer[layer];
    bd->d_soi2a.ch4_oxid[layer] = ch4_oxid_layer[layer];
  }

  // Store ebullition and veg flux values (mostly for output)
  bd->d_soid.ch4ebulsum = ebul_gm2day;
    
  // If the moss layer is considered for CH4 in the future, the following will need
  //  to be modified to start at the moss layer and il should be set to 0.
  currl = ground->fstshlwl; // reset currl to top of the soil stack
  il = 1; //reset manual layer index tracker.
  while(currl && currl->isSoil){
    bd->daily_ch4_pool[id][il] = currl->ch4 * convert_umolL_to_gm3 * currl-> dz;
    il++;
    currl = currl->nextl;
  }

  Layer* topsoil = ground->fstshlwl;

  // diffusion efflux unit conversion - g m^-2 d^-1
  diff_efflux_gm2day = diff_efflux_daily * convert_umolL_to_gm3 * topsoil->dz;

  //Fan Eq. 21
  efflux_gm2day = plant_gm2day + diff_efflux_gm2day + ebul_efflux_gm2day;

  //Store ebullition and veg flux values (mostly for output)
  bd->daily_total_plant_ch4[id] = plant_gm2day;
 

  bd->d_soi2a.ch4efflux = efflux_gm2day;
  bd->d_soi2a.ch4efflux_ebul = ebul_efflux_gm2day;
  bd->d_soi2a.ch4effdiff = diff_efflux_gm2day;

  //Store daily values for output
  bd->daily_ch4_efflux[id] = bd->d_soi2a.ch4efflux;
  bd->daily_ch4_efflux_ebul[id] = bd->d_soi2a.ch4efflux_ebul;

  diff_efflux_daily = 0.0;
  plant_gm2day = 0.0;
  ebul_gm2day = 0.0;
  ebul_efflux_gm2day = 0.0;
}

/*
  Phase 3 v2 (ch4_conserve = 1): finite-volume Crank-Nicolson rows for nodes 1..nlast.
  Inputs indexed 1..nlast: diff (D), dz, c (concentration at time n), react (R).
  g_{a,b} = 1/(dz_a/(2 D_a) + dz_b/(2 D_b)); top interface to the atmospheric node
  g = 2 D_1/dz_1; zero flux below nlast. Row i:
  (1+a_i+b_i) c_i - a_i c_{i-1} - b_i c_{i+1} = a_i c_{i-1}^n + (1-a_i-b_i) c_i^n + b_i c_{i+1}^n + dt R_i,
  a_i = dt g_{i-1/2} / (2 dz_i), b_i = dt g_{i+1/2} / (2 dz_i). Interface fluxes are
  antisymmetric, so sum(dz_i c_i) changes only by dt sum(dz_i R_i) and the top flux.
*/
void Soil_Bgc::ch4FvCnRows(const int nlast, const double *diff, const double *dz_n,
                           const double *c, const double upper_bound, const double *react_n,
                           const double dt, double *lower_diagonal, double *main_diagonal,
                           double *upper_diagonal, double *solver_rhs) {
  auto g_if = [&](int a, int b2) -> double {
    if (diff[a] <= 0.0 || diff[b2] <= 0.0 || dz_n[a] <= 0.0 || dz_n[b2] <= 0.0) { return 0.0; }
    return 1.0 / (dz_n[a] / (2.0 * diff[a]) + dz_n[b2] / (2.0 * diff[b2]));
  };
  for (int i = 1; i <= nlast; i++) {
    const double dzi = dz_n[i];
    if (dzi <= 0.0) { continue; }
    const double g_up = (i == 1) ? ((diff[1] > 0.0) ? 2.0 * diff[1] / dzi : 0.0) : g_if(i - 1, i);
    const double g_dn = (i == nlast) ? 0.0 : g_if(i, i + 1);
    const double a = dt * g_up / (2.0 * dzi);
    const double b2 = dt * g_dn / (2.0 * dzi);
    const double c_up = (i == 1) ? upper_bound : c[i - 1];
    const double c_dn = (i == nlast) ? 0.0 : c[i + 1];
    const double ci = c[i];
    lower_diagonal[i] = -a;
    upper_diagonal[i] = -b2;
    main_diagonal[i] = 1.0 + a + b2;
    solver_rhs[i] = a * c_up + (1.0 - a - b2) * ci + b2 * c_dn + dt * react_n[i];
  }
}

void Soil_Bgc::CH4FluxConserve(const int mind, const int id) {
  // Initial atmospheric CH4 concentration upper boundary condition
  // Fan et al. 2010 supplement Eq. 13. Units: umol L^-1
  // Convert ppb to umolL^-1
  // 1 ppb = 1 nmol CH4 / 1 mol air
  // 1 nmol = 0.001 umol
  // C [umol/mol] = C [ppb] / 1000
  // Using the ideal gas law for air at 25degC and 1 atm
  // pV = nRT -> nRT/p = V [m3/mol] = 0.001 V [L/mol]
  // (8.31 * 298) / 101325 = 0.02444 [m3/mol] = 24.45 [L/mol]
  // C [umol/L] = C[umol/mol] / [L/mol] = [ppb] / 1000 / 24.45
  // C [umol/L] = C[ppb] / 24450
  const double upper_bound = ed->atmospheric_ch4 / 24450;
  // Phase 3 v2: dt is in hours, matching D (m2/hr) and rates (per hour).
  // The legacy path uses dt = 1/24 (a day fraction) and never sets alpha, which
  // under-applies the reaction by 24x and leaves diffusion off. Crank-Nicolson is
  // unconditionally stable, so we keep dt = 1 hour and set alpha from D.
  double dt = 1.0;
  // Unit conversion factors
  // Rates are in umol L^-1 hr^-1 unless stated in variable name
  // To convert from umol L^-1 hr^-1 to g C m^-3 hr^-1:
  // 1 umol C = 12e-6 g C
  // 1 L^-1   = 1000  m^-3
  // multiplying by the layer thickness dz gives m^-2
  double convert_umolL_to_gm3 = 0.012;
  // From Fan Eq. 8, components of CH4 mass balance prior to solver
  // equal to prod - oxid - ebul - plant, units : umol L^-1 hr^-1
  // representing the reaction term in the reaction-diffusion equation
  double reaction_term = 0.0;
  // Diffusion-specific efflux from top soil layer to atmosphere
  // in units umolL^-1hr^-1, umolL^-1day^-1, gm^-2day^-1 respectively
  double diff_efflux = 0.0;
  double diff_efflux_daily = 0.0;
  double diff_efflux_gm2day = 0.0;
  // Individual layer fluxes production, ebullition, oxidation
  // plant-mediation declared in loop to sum pfts, units : umol L^-1 hr^-1
  double prod = 0.0;
  double ebul = 0.0;
  double ebul_efflux = 0.0;
  double oxid = 0.0;
  // Individual layer fluxes units : g m^-2 hr^-1
  double prod_gm2hr = 0.0;
  double ebul_gm2hr = 0.0;
  double ebul_efflux_gm2hr = 0.0;
  double oxid_gm2hr = 0.0;
  double plant_gm2hr = 0.0;
  // Flux components cumulated over a day in units of umol L^-1 day^-1
  double plant_daily = 0.0;
  double ebul_daily = 0.0;
  // Flux components cumulated over a day in units of g m^-2 day^-1
  double plant_gm2day = 0.0;
  double ebul_gm2day = 0.0;
  double ebul_efflux_gm2day = 0.0;
  double oxid_gm2day = 0.0;
  double efflux_gm2day = 0.0;
  // Bunsen solubility coefficient (bun_sol - SB) in vol CH4/ vol H2O. Fan et al. 2010
  // bun_sol is used as volume in the ideal gas law. What is referred to as the mass-based
  // Bunsen solubility coefficient (SM) in Fan et al. 2010 supplement Eq. 16 we are
  // referring to as the max concentration for which methane can remain dissolved
  // (i.e. not a bubble) this is first calculated in mol m^3 then converted to umol L^1
  double bun_sol = 0.0;
  double ch4_molm3_thresh = 0.0;
  double ch4_umolL_thresh = 0.0;
  // Pressure on ch4 used in Fan Eq. 16 for ebullition calculation
  // consisting of atmospheric (Pstd) and hydrostatic pressure (p_hydro)
  double p_hydro = 0.0;
  double pressure_ch4 = 0.0;

  updateKdyrly4all();

  // Defining number of soil layers
  int numsoill = cd->m_soil.numsl;
  // Defining number of layers for solving (including boundaries)
  int numlay = numsoill + 1;

  // Storing pool + reaction term * dt prior to solver for calculating efflux
  double prev_pool_R[MAX_SOI_LAY + 1] = {0};

  // For storing methane movement data by layer for output
  double ch4_ebul_layer[MAX_SOI_LAY + 1] = {0};
  double ch4_oxid_layer[MAX_SOI_LAY + 1] = {0};

  // Tridiagonal matrix components
  double main_diagonal[numlay] = {0};
  double lower_diagonal[numlay] = {0};
  double upper_diagonal[numlay] = {0};
  double solver_rhs[numlay] = {0};
  // Outputting solution to solver
  double solution[numlay] = {0};

  // alpha constant in crank nicolson discretization, Ddt/2dx^2
  double alpha = 0.0;
  // Storing diffusion coefficient
  double diff[numlay] = {0};
  // Finite-volume CN (v2): per-node reaction term and layer thickness for the second pass.
  double react_n[numlay] = {0};
  double dz_n[numlay] = {0};

  // ch4 production responses: kdc_ch4 * Tresp(q10) * SOM pool, Fan Eq. 9
  double prod_rawc_ch4[MAX_SOI_LAY] = {0};
  double prod_soma_ch4[MAX_SOI_LAY] = {0};
  double prod_sompr_ch4[MAX_SOI_LAY] = {0};
  double prod_somcr_ch4[MAX_SOI_LAY] = {0};

  // Temperature response (q10) for unsaturated and saturated layers
  double TResp_unsat = 0.0;
  double TResp_sat = 0;

  // Function of LAI to describe relative plant size for ch4 transport
  double fLAI[NUM_PFT];

  //Looping through pfts and assigning fgrow (0-1) from Fan Eq. 20
  for(int ip=0; ip<NUM_PFT; ip++){
    if(cd->m_vegd.ffoliage[ip]<=0){
      fLAI[ip] = 0;
    } else{
      fLAI[ip] = cd->m_vegd.ffoliage[ip];
    }
  }

  // Setting layer pointer to track current layer
  Layer *currl;

  // Setting layer pointer to track layer containing the water table
  Layer *wtlayer = ground->fstshlwl;

  int il; // manual layer index tracker

  // Choose a substep so CN alpha stays <= 0.5. nsub is reset every call;
  // 24 * nsub steps always cover one day. Rates below are per hour, so they
  // are multiplied by dt (hours) when accumulating and when applied to pools.
  int nsub = 1;
  {
    Layer *scanl = ground->lstsoill;
    while (scanl && !scanl->isMoss) {
      double satf = ((scanl->z + scanl->dz) - ed->d_sois.watertab) / scanl->dz;
      satf = fmax(0.0, fmin(1.0, satf));
      double t_sat = 0.66 * scanl->getVolWater() * pow(scanl->getVolWater() / (scanl->poro), 3.0);
      double t_unsat = 0.66 * scanl->getVolAir() * pow(scanl->getVolAir() / scanl->poro, 3.0);
      double tort = pow(t_sat, satf) * pow(t_unsat, 1 - satf);
      double D0 = pow(CH4DIFFW, satf) * pow(CH4DIFFA, 1 - satf);
      double D = D0 * tort * pow((scanl->tem + 273.15) / 293.15, 1.75);
      double denom = 2.0 * scanl->dz * scanl->dz;
      if (denom > 0.0 && D > 0.0) {
        double a1 = D / denom; // alpha at dt = 1 hour
        // FV CN keeps RHS >= 0 when a+b <= 1; a+b <= 2 D dt / dz^2 = 4 a1, so use a1 <= 0.25.
        if (a1 > 0.25) {
          int need = (int)(a1 / 0.25 + 0.999999);
          if (need > nsub) { nsub = need; }
        }
      }
      scanl = scanl->prevl;
    }
    if (nsub > 200) { nsub = 200; }
  }
  dt = 1.0 / nsub;
  const int nsteps = HR_IN_DAY * nsub;
  for (int j = 1; j <= nsteps; j++) {

    // PRE-CALCULATE DIFFUSION (diagnostic only; dt is already 1/nsub)
    double dt_stable = dt;
    
    currl = ground->lstsoill;
    il = numsoill - 1;  // numsl includes moss; non-moss soil is 1..numsoill-1, node 0 is the atmospheric BC;
    
    while (!currl->isMoss){
      // Calculate diffusion coefficient (same as later in code)
      double saturated_fraction = ((currl->z + currl->dz) - ed->d_sois.watertab) / currl->dz;
      saturated_fraction = fmax(0.0, fmin(1.0, saturated_fraction));
      
      double tortuosity_sat = 0.66 * currl->getVolWater() * pow(currl->getVolWater() / (currl->poro), 3.0);
      double tortuosity_unsat = 0.66 * currl->getVolAir() * pow(currl->getVolAir() / currl->poro, 3.0);
      double tortuosity = pow(tortuosity_sat, saturated_fraction) * pow(tortuosity_unsat, 1 - saturated_fraction);
      
      double ch4_diffusion_coefficient = pow(CH4DIFFW, saturated_fraction) * pow(CH4DIFFA, 1 - saturated_fraction);
      diff[il] = ch4_diffusion_coefficient * tortuosity * pow((currl->tem + 273.15) / 293.15, 1.75);
      
      // Check stability
      double alpha_test = (diff[il] * dt_stable) / (2 * currl->dz * currl->dz);
      if (alpha_test > 0.5){
        double dt_layer = 0.5 * 2 * currl->dz * currl->dz / diff[il];
        dt_stable = fmin(dt_stable, dt_layer);
      }
      
      currl = currl->prevl;
      il--;
    }
    
    if (dt_stable < dt) {
      BOOST_LOG_SEV(glg, debug) << "CH4 would have reduced dt to " << dt_stable << " (not applied; CN step stays 1 hour)";
    }

    double total_ch4_before = 0.0;

    // zeroing rate-limiters before loading from parameter files
    double krawc_ch4, ksoma_ch4, ksompr_ch4, ksomcr_ch4 = 0.0;

    currl = ground->lstsoill; // reset currl to bottom of the soil stack
    il = numsoill - 1;  // numsl includes moss; non-moss soil is 1..numsoill-1, node 0 is the atmospheric BC;        // reset manual layer index tracker. From 1 to allow future moss layer inclusion

    // For the mass balance we include boundary conditions
    // final layer concentration to enforce zero flux or
    // closed boundary
    total_ch4_before += currl->ch4;

    while (!currl->isMoss){

      // Unit conversion factors
      // Rates are in umol L^-1 hr^-1 unless stated in variable name
      // To convert from umol L^-1 hr^-1 to g C m^-3 hr^-1:
      // 1 umol C = 12e-6 g C
      // 1 L^-1   = 1000  m^-3
      // multiplying by the layer thickness dz gives m^-2
      // converting umol L^-1 to g m^-2
      double convert_umolL_to_gm2 = convert_umolL_to_gm3 * currl->dz;
      // converting g m^-2 to umol L^-1
      double convert_gm2_to_umolL = 1 / convert_umolL_to_gm2;

      // Diffusion coefficient calculation:
      // Scaling factor for when layer contains the water table
      double saturated_fraction = ((currl->z + currl->dz) - ed->d_sois.watertab) / currl->dz;
      // If layer above water table 0.0, if below 1.0
      saturated_fraction = fmax(0.0, fmin(1.0, saturated_fraction));
      // Locate water table based on saturated fraction
      if (0.0 < saturated_fraction && saturated_fraction < 1.0){
        wtlayer = currl;
      }
      // Logarithmic interpolations between saturated and unsaturated tortuosity
      double tortuosity_sat = 0.66 * currl->getVolWater() * pow(currl->getVolWater() / (currl->poro), 3.0);
      double tortuosity_unsat = 0.66 * currl->getVolAir() * pow(currl->getVolAir() / currl->poro, 3.0);
      double tortuosity = pow(tortuosity_sat, saturated_fraction) * pow(tortuosity_unsat, 1 - saturated_fraction);

      // Logarithmic interpolations between diffusion coefficient in water and in air
      double ch4_diffusion_coefficient = pow(CH4DIFFW, saturated_fraction) * pow(CH4DIFFA, 1 - saturated_fraction);

      // ch4_diffusion_coefficient in the atmosphere (physical constant) scaled by temperature
      // Fan et al. 2013 supplement eq. 11
      diff[il] = ch4_diffusion_coefficient * tortuosity * pow((currl->tem + 273.15) / 293.15, 1.75);

      const double dz2 = 2.0 * currl->dz * currl->dz;
      alpha = (dz2 > 0.0) ? (diff[il] * dt) / dz2 : 0.0;
      if (!(alpha >= 0.0) || alpha > 1.0e6) { alpha = 0.0; }
      // Testing alpha stability (a < 0.5) and implementing
      // a time correction factor if needed
      // if (alpha > 0.5){
      //   BOOST_LOG_SEV(glg, warn) << " CH4 alpha unstable, implementing correction factor ";
      //   dt = 0.5 * 2 * currl->dz * currl->dz / diff[il];
      //   alpha = (diff[il] * dt) / (2 * currl->dz * currl->dz);
      // }

      // conditioning for very low values in solver
      // which can cause instabilities
      // if (alpha<1e-12){
      //   alpha = 1e-12;
      // }

      // Populating internal nodes of tridiagonal matrix
      lower_diagonal[il] = -alpha;
      upper_diagonal[il] = -alpha;
      main_diagonal[il] = 1 + 2 * alpha;

      // Ebullition:
      // Calculate ebullition before plant transport or oxidation which depend on
      // ch4 concentration. If bubble pops within a layer, there is time within
      // the calculation to oxidize, emit that ch4.
      // Here ebul is used to store any ebullition flux calculated, this is then
      // assigned to ebul_efflux if the watertable is at the surface of the soil
      // column, otherwise, ebul is reassigned to the layer containing the water
      // table. However, we may assume some preferential ebullition pathways,
      // so a fraction of ebullition results in efflux.
      // This assump- tion is supported by the fact that wetland soils are generally very porous,
      // the relative pore volume being often greater than 90% [Scheffer and Schachtschabel, 1982],
      // and the finding that the velocity of bubbles ascending in pure water lies in the order of
      // 1- 10 cm s -1 [e.g. Shafer and Zare, 1991].

      // Fan 2013 Eq. 15. Bunsen solubility coefficient (m3 CH4 / m3 water)
      // Yamamoto, S. - Solubility of Methane in Distilled Water and Seawater
      bun_sol = 0.05708 - 0.001545 * currl->tem + 0.00002069 * currl->tem * currl->tem;

      // Hydrostatic pressure P = rho * g * h
      p_hydro = DENLIQ * G * (currl->z + (currl->dz / 2.0) - ed->d_sois.watertab);
      // fmax catch so pressure is never lower than atmospheric pressure
      pressure_ch4 = fmax(Pstd, Pstd + p_hydro);

      // Converting volume to concentration per vol (n [mol / m3]) using ideal gas law pV=nRT
      ch4_molm3_thresh = pressure_ch4 * bun_sol / (GASR * (currl->tem + 273.15)); 
      // Converting mol / m3 to umol / L
      ch4_umolL_thresh = ch4_molm3_thresh * 1e6 * 1e-3 * currl->poro;

      if (currl->tem>0.0){// if not frozen ebullition can occur from this layer
        // only return positive ebullition values, negative could occur within the same layer
        // threshold is scaled as per Wania et al. 2010 on overprediction of threshold for ebullition
        ebul = fmax(0.0, saturated_fraction * (currl->ch4 - ch4_umolL_thresh * 0.125) * calpar.ch4_ebul_rate);
      } else {
        ebul = 0.0;
      }

      // if watertable is not at surface and in the same layer ignore flux
      // however if there is surface ponding calculated assume ebullition
      if (wtlayer != ground->fstsoill && wtlayer == currl){// && ed->d_soi2l.magic_puddle == 0.0){
        ebul = 0.0;
      }

      // if watertable at soil surface ch4 is emitted out of the system 
      // and the soil surface layer is not frozen
      if (wtlayer == ground->fstsoill && ground->fstmossl->tem > 0.0){
        ebul_efflux = ebul;
        ebul = 0.0;
      } else if (wtlayer != ground->fstsoill && ground->fstmossl->tem > 0.0){
        // ch4 is transfered out of current layer to layer containing water table
        // redistribution is necessary so transfered ch4 can be oxidized or emitted
        // via plant-mediate transport
        // ebul_efflux = 0.0;
        // currl->ch4 -= ebul;
        // wtlayer->ch4 += ebul;

        // OR 50% is emitted via preferential pathways - this number could be tuned to
        // represent the partitioning between plant, ebullition, and diffusion fluxes
        // ebul_efflux = 0.5 * ebul;
        // currl->ch4 -= ebul;
        // wtlayer->ch4 += ebul - 0.5 * ebul;
        // i.e. half ebullition is reassigned and half is emitted

        // This could also be calculated based on distance from soil surface:
        // the below equation cannot result in a fraction greater than 1, and
        // scales based on distance and porosity. If porosity is 0.9 (i.e. fibric)
        // frac_ebul will be equal >0.05 at 1m depth. For 0.7 porosity (i.e humic-
        // mineral) frac_ebul will be equal to <0.02 at 1m depth. This can be
        // adjusted and may need to be a parameter.
        double frac_ebul = exp(-(currl->z / currl->poro));
        ebul_efflux = frac_ebul * ebul;
        // Transfer only the retained bubble to the water-table layer, scaled
        // by dt (ebul is an hourly rate). ebul_efflux stays in reaction_term
        // so it is not subtracted from currl here and not added unscaled to wtlayer.
        const double ebul_retain = (ebul - ebul_efflux) * dt;
        currl->ch4 -= ebul_retain;
        wtlayer->ch4 += ebul_retain;
      } // else ebul is only redistributing CH4 between unfrozen layers

      ebul_gm2hr = ebul * convert_umolL_to_gm2;
      ebul_efflux_gm2hr = ebul_efflux * convert_umolL_to_gm2;

      // summing ch4 for conservation testing, following ebullition calculation due to 
      // layer ch4 reassignment
      total_ch4_before += currl->ch4;

      // assiging calibrated rate limiting parameters
      krawc_ch4 = bgcpar.kdrawc_ch4[il];
      ksoma_ch4 = bgcpar.kdsoma_ch4[il];
      ksompr_ch4 = bgcpar.kdsompr_ch4[il];
      ksomcr_ch4 = bgcpar.kdsomcr_ch4[il];

      //Plant-mediation:
      double pft_transport[NUM_PFT] = {0};
      double plant = 0.0;

      for(int ip=0; ip<NUM_PFT; ip++){
        double layer_pft_froot = cd->m_soil.frootfrac[il][ip];

        // Fan 2013, Eq 19, rate constant for plant-aided CH4 transport
        // (hr^-1) = 1.0 in (Zhuang, 2004) for depth in cm, here depth in m
        // See [Shannon and White, 1994; Shannon et al., 1996; Dise, 1993, Walter 1998] 
        // for pft transport capacity
        if (currl->tem>0.0){
          pft_transport[ip] = calpar.ch4_transport_rate * layer_pft_froot * currl->ch4 * chtlu->transport_capacity[ip] * fLAI[ip] * ed->m_soid.rtdpthawpct;
        } else{
          pft_transport[ip] = 0.0;
        }

        // Catch for negative values
        if (pft_transport[ip] < 0.0){
          pft_transport[ip] = 0.0;
        }

        // accumulating across all pfts, assuming 50% oxidation in rhizosphere
        plant += 0.5 * pft_transport[ip];

        //Storing plant transport values for output
        bd->d_soi2a.ch4_transport[il][ip] = 0.5 * pft_transport[ip] * convert_umolL_to_gm2;
      }

      // unit conversion
      plant_gm2hr = plant * convert_umolL_to_gm2;

      //Oxidation:
      // Accounting for subzero microbial activity but reduced q10
      // Added prior to current development and shows improved seasonality
      if (currl->tem >= -2.0 && currl->tem < 0.00001){
        TResp_unsat = 0.25 * getQ10(calpar.oxidq10_ch4, calpar.oxidTref_ch4);
        TResp_sat = 0.25 * getQ10(calpar.prodq10_ch4, calpar.prodTref_ch4);
      } else if(currl->tem < -2.0){
        TResp_unsat = 0.0;
        TResp_sat = 0.0;
      } else{
        TResp_unsat = getQ10(calpar.oxidq10_ch4, currl->tem - calpar.oxidTref_ch4);
        TResp_sat = getQ10(calpar.prodq10_ch4, currl->tem - calpar.prodTref_ch4);
      }

        // Fan 2013 Eq 18, Vmax and km are Michaelis-Menten kinetics parameters.
        // Plant is added here to account for 50% rhizospheric oxidation in the same layer
        oxid = (1 - saturated_fraction) * (calpar.oxidVmax_ch4 * currl->ch4 * TResp_unsat / (calpar.oxidkm_ch4 + currl->ch4)) + plant;

        if (oxid < 0.000001){
          oxid = 0.0;
        }

        // Positivity limiter (explicit sinks). Michaelis-Menten oxidation
        // (Vmax/km ~ 17 hr^-1 x Q10) and plant transport are explicit, and in
        // wet layers alpha (hence nsub) can be small, so sink*dt could exceed
        // the pool and drive ch4 < 0 (C0c/C0d). Scale oxidation, plant
        // transport and ebullition efflux together so they remove at most the
        // CH4 present at the start of the substep; the remainder stays in the
        // layer, so mass and the booked fluxes stay consistent.
        {
          const double sink = (oxid + plant + ebul_efflux) * dt; // oxid already holds 0.5*transport
          const double avail = fmax(currl->ch4, 0.0);
          if (sink > avail && sink > 0.0) {
            const double f = avail / sink;
            oxid *= f; plant *= f; ebul_efflux *= f;
            plant_gm2hr *= f;
            ebul_efflux_gm2hr = ebul_efflux * convert_umolL_to_gm2;
            for (int ip = 0; ip < NUM_PFT; ip++) { bd->d_soi2a.ch4_transport[il][ip] *= f; }
          }
        }

        // unit conversion
        oxid_gm2hr = oxid * convert_umolL_to_gm2;

        // accumulating to monthly to add to RH output
        ch4_oxid_monthly[il] += oxid_gm2hr * dt;

        // Production:
        // Fan Eq. 9: rate constant * carbon pool * Q10
        // Saturated fraction required carbon pool extraction d_soi2soi.ch4
        if (tmp_sois.rawc[il] > 0.0){
          prod_rawc_ch4[il] = saturated_fraction * (krawc_ch4 * tmp_sois.rawc[il] * TResp_sat);
          bd->d_soi2soi.ch4_rawc[il] += fmin(prod_rawc_ch4[il] * dt, tmp_sois.rawc[il]);
        } else {
          prod_rawc_ch4[il] = 0.0;
        }

        if (tmp_sois.soma[il] > 0.0){
          prod_soma_ch4[il] = saturated_fraction * (ksoma_ch4 * tmp_sois.soma[il] * TResp_sat);
          bd->d_soi2soi.ch4_soma[il] += fmin(prod_soma_ch4[il] * dt, tmp_sois.soma[il]);
        } else {
          prod_soma_ch4[il] = 0.0;
        }

        if (tmp_sois.sompr[il] > 0.0){
          prod_sompr_ch4[il] = saturated_fraction * (ksompr_ch4 * tmp_sois.sompr[il] * TResp_sat);
          bd->d_soi2soi.ch4_sompr[il] += fmin(prod_sompr_ch4[il] * dt, tmp_sois.sompr[il]);
        } else {
          prod_sompr_ch4[il] = 0.0;
        }

        if (tmp_sois.somcr[il] > 0.0){
          prod_somcr_ch4[il] = saturated_fraction * (ksomcr_ch4 * tmp_sois.somcr[il] * TResp_sat);
          bd->d_soi2soi.ch4_somcr[il] += fmin(prod_somcr_ch4[il] * dt, tmp_sois.somcr[il]);
        } else {
          prod_somcr_ch4[il] = 0.0;
        }

        prod_gm2hr = (prod_rawc_ch4[il] + prod_soma_ch4[il] + prod_sompr_ch4[il] + prod_somcr_ch4[il]);

        // Fan 2013 Eq. 9, converted back to umolL^-1hr^-1 for solver
        prod = (convert_gm2_to_umolL)*prod_gm2hr;

        // Accumulating to daily fluxes
        plant_gm2day += plant_gm2hr * dt;

        oxid_gm2day += oxid_gm2hr * dt;

        ebul_gm2day += ebul_gm2hr * dt;
        ebul_efflux_gm2day += ebul_efflux_gm2hr * dt;

        // Accumulating ebullitions per layer across timesteps for output
        ch4_ebul_layer[il] += ebul_gm2hr * dt;
        ch4_oxid_layer[il] += oxid_gm2hr * dt;

        // modifying the reaction term to include inward and outward fluxes
        // only consider ebullition if it removes ch4 from the soil pool
        reaction_term = prod - oxid - ebul_efflux - plant;

        prev_pool_R[il] = currl->ch4 + reaction_term * dt;
        react_n[il] = reaction_term;
        dz_n[il] = currl->dz;

        if (currl->prevl->isMoss){
          // impose atmospheric concentration for upper boundary
          solver_rhs[il] = alpha * upper_bound + (1 - 2 * alpha) * currl->ch4 + alpha * currl->nextl->ch4 + dt * reaction_term;
        } else if (currl->nextl->isRock){
        // impose closed boundary condition (i.e. zero flux) at lower boundary
        solver_rhs[il] = alpha * currl->prevl->ch4 + (1 - 2 * alpha) * currl->ch4 + alpha * currl->ch4 + dt * reaction_term;
      } else {
        // otherwise use standard discretization
        solver_rhs[il] = alpha * currl->prevl->ch4 + (1 - 2 * alpha) * currl->ch4 + alpha * currl->nextl->ch4 + dt * reaction_term;
      }

      currl = currl->prevl;
      il--; // Incrementing manual layer index tracker
      }

    // For the mass balance we include boundary conditions
    // atmospheric concentration for upper 
    total_ch4_before += upper_bound;
    
    // Populating external nodes
    // Open upper boundary condition
    main_diagonal[0] = 1.0;
    upper_diagonal[0] = 0.0;  // No coupling with the next layer
    lower_diagonal[0] = 0.0;  // Set to zero but not used in solver
    solver_rhs[0] = upper_bound;        // Fixed concentration at the upper boundary

    // Lower boundary condition (no-flux ghost at index numlay-1, below last soil)
    main_diagonal[numlay - 1] = 1.0;
    upper_diagonal[numlay - 1] = 0.0;
    lower_diagonal[numlay - 1] = -1.0;
    solver_rhs[numlay - 1] = 0.0;

    double upper_flux = 0.0;

    // Solve tridiagonal system

    // TriSolver(matrix_size, *A, *D, *C, *B, *X)

    // Matrix equation: A X = B, X = A^-1 B

    // |  d1  c1  0   0  .  0  |   | x1 |   | b1 |
    // |  a2  d2  c2  0  .  0  |   | x2 |   | b2 |
    // |  0  a3  d3  c3  0  0  |   | x3 |   | b3 |
    // |  .  .              .  | x | .. | = | .. |
    // |  .  .              .  |   | .. |   | .. |
    // |  .  .             cn  |   | .. |   | .. |
    // |  0  0  0  0   an  dn  |   | xn |   | bn |

    // B (or V) is known state, X (or V replaced) is solution,
    // A, D, C are used to construct tridiagonal matrix
    // A and C are equal subdiagonals
    // D is the main diagonal

    // generally for crank nicolson discretization:
    //  r = dt / (dx)^2
    //  a = -r/2, c = -r/2
    //  d = (1 + r)
    //  b = (r/2) (x^n_i+1) + (1-r)(x^n_i) + (r/2)(x^n_i-1)
    //  assuming dCh4/dt = d^2Ch4/dx^2
    //  see: https://www.quantstart.com/articles/Crank-Nicholson-Implicit-Scheme/

    // In our case this is not simply linear diffusion as
    // we have production, oxidation, plant-transport, and
    // ebullition transport processes. This is called the
    // Reaction-Diffusion equation, and is considered  by our
    // partial_delta_ch4 term which adds/subtracts
    // from our layer concentrations, and a varying diffusion
    // coefficient, and these must be considered
    // when we find our solution.

    // Assuming the reaction-diffusion equation is
    // dCh4/dt = d^2Ch4/dx^2 + f(u, x)

    // In our matrix form this looks similarly to
    // A X = B + f(u,x)
    // where f(u,x) = dt * (prod - oxid - plant - ebul)
    // to be converted to a pool for comparison with
    // current ch4 pool distribution. A is our
    // tridiagonal matrix which we can remove a factor
    // r / sigma from
    // Dg dt/dx**2 A X = B + f(u,x)
    // A X = (B + f(u,x)) * dx**2 / Dg * dt
    // where diagonals of matrix A become factors of
    // the inverse of r or sigma.

    // Conservative (finite-volume) Crank-Nicolson rows. The rows above used each
    // layer's own alpha for both neighbours, which is not mass conservative on a
    // non-uniform grid with depth-varying D: CH4 was created/destroyed inside the
    // column and showed up as negative "diffusion efflux" and a growing pool
    // (C0e). Interface conductance g = 1/(dz_a/(2 D_a) + dz_b/(2 D_b)); top
    // interface to the atmospheric node uses g = 2 D_1/dz_1; bottom is zero flux.
    // Row i: (1+a_i+b_i) c_i - a_i c_{i-1} - b_i c_{i+1} =
    //        a_i c_{i-1}^n + (1-a_i-b_i) c_i^n + b_i c_{i+1}^n + dt R_i,
    // a_i = dt g_{i-1/2} / (2 dz_i), b_i = dt g_{i+1/2} / (2 dz_i).
    {
      int nlast = 0;
      Layer* nodes[MAX_SOI_LAY + 2] = {0};
      Layer* l2 = ground->fstshlwl;
      int k = 1;
      while (l2 && l2->isSoil && k < numlay - 1) { nodes[k] = l2; nlast = k; l2 = l2->nextl; k++; }
      double cvec[MAX_SOI_LAY + 2] = {0};
      for (int i = 1; i <= nlast; i++) { cvec[i] = nodes[i]->ch4; }
      ch4FvCnRows(nlast, diff, dz_n, cvec, upper_bound, react_n, dt,
                  lower_diagonal, main_diagonal, upper_diagonal, solver_rhs);
      for (int i = 1; i <= nlast; i++) {
        if (dz_n[i] <= 0.0) { continue; }
        prev_pool_R[i] = cvec[i] + dt * react_n[i];  // final pre-solve state (after ebullition transfers)
      }
      // Decouple the ghost node below the last soil layer (zero-flux handled by b = 0).
      for (int i = nlast + 1; i < numlay; i++) {
        main_diagonal[i] = 1.0; lower_diagonal[i] = 0.0; upper_diagonal[i] = 0.0; solver_rhs[i] = 0.0;
      }
    }

    TriSolver(numlay, lower_diagonal, main_diagonal, upper_diagonal, solver_rhs, solution);

    currl = ground->fstshlwl; //reset currl to top of the soil stack
    il = 1; // fstshlwl is node 1; node 0 is the atmospheric Dirichlet boundary

    // Conservation check and conservative diffusion efflux.
    // prev_pool_R is concentration after the reaction term, before diffusion.
    // mass_pred - mass_sol is the CH4 that left the column by diffusion this hour
    // (umol L^-1 * m). Do not multiply by topsoil->dz again at output time.
    double total_ch4_after = 0.0;
    double mass_pred = 0.0;
    double mass_sol = 0.0;

    total_ch4_after += upper_bound;

    while(currl && currl->isSoil){

      currl->ch4 = solution[il];
      total_ch4_after += currl->ch4;
      mass_pred += prev_pool_R[il] * currl->dz;
      mass_sol  += currl->ch4 * currl->dz;

      currl = currl->nextl;
      il++;

    }

    // Diffusion efflux, positive to the atmosphere, umol L^-1 * m * hr^-1
    upper_flux = (dt > 0.0) ? (mass_pred - mass_sol) / dt : 0.0;

    if (fabs(total_ch4_after - total_ch4_before) > 0.1 * total_ch4_before) {
      BOOST_LOG_SEV(glg, warn) << "CH4 conseveration violated! Difference: " << total_ch4_after - total_ch4_before;
    }

    diff_efflux_daily += upper_flux * dt; // integrate hourly rate over nsteps = 24*nsub
  }

  //Storing daily CH4 movement for output
  for(int layer=0; layer<MAX_SOI_LAY; layer++){
    bd->d_soi2soi.ch4_ebul[layer] = ch4_ebul_layer[layer];
    bd->d_soi2a.ch4_oxid[layer] = ch4_oxid_layer[layer];
  }

  // Store ebullition and veg flux values (mostly for output)
  bd->d_soid.ch4ebulsum = ebul_gm2day;
    
  // If the moss layer is considered for CH4 in the future, the following will need
  //  to be modified to start at the moss layer and il should be set to 0.
  currl = ground->fstshlwl; // reset currl to top of the soil stack
  il = 1; //reset manual layer index tracker.
  while(currl && currl->isSoil){
    bd->daily_ch4_pool[id][il] = currl->ch4 * convert_umolL_to_gm3 * currl-> dz;
    il++;
    currl = currl->nextl;
  }

  Layer* topsoil = ground->fstshlwl;

  // diffusion efflux unit conversion - g m^-2 d^-1
  // upper_flux already includes layer dz (umol L^-1 * m / hr, summed over 24 h)
  diff_efflux_gm2day = diff_efflux_daily * convert_umolL_to_gm3;

  //Fan Eq. 21
  efflux_gm2day = plant_gm2day + diff_efflux_gm2day + ebul_efflux_gm2day;

  //Store ebullition and veg flux values (mostly for output)
  bd->daily_total_plant_ch4[id] = plant_gm2day;
 

  bd->d_soi2a.ch4efflux = efflux_gm2day;
  bd->d_soi2a.ch4efflux_ebul = ebul_efflux_gm2day;
  bd->d_soi2a.ch4effdiff = diff_efflux_gm2day;

  //Store daily values for output
  bd->daily_ch4_efflux[id] = bd->d_soi2a.ch4efflux;
  bd->daily_ch4_efflux_ebul[id] = bd->d_soi2a.ch4efflux_ebul;

  diff_efflux_daily = 0.0;
  plant_gm2day = 0.0;
  ebul_gm2day = 0.0;
  ebul_efflux_gm2day = 0.0;
}


/** Writes Carbon values from each of the Ground object's Layers into the bd 
    structure (BGC Data).
*/
void Soil_Bgc::assignCarbonLayer2BdMonthly() {
  Layer* currl = ground->fstsoill;
  int lstprocessedlayer = 0;

  while(currl!=NULL) {
    if(currl->isSoil) {
      lstprocessedlayer = currl->solind-1;
      bd->m_sois.rawc[currl->solind-1] = currl->rawc;
      bd->m_sois.soma[currl->solind-1] = currl->soma;
      bd->m_sois.sompr[currl->solind-1]= currl->sompr;
      bd->m_sois.somcr[currl->solind-1]= currl->somcr;
    } else {
      break;
    }

    currl = currl->nextl;
  }

  for(int il = lstprocessedlayer+1; il<MAX_SOI_LAY; il++) {
    bd->m_sois.rawc[il] = 0.0;
    bd->m_sois.soma[il] = 0.0;
    bd->m_sois.sompr[il] = 0.0;
    bd->m_sois.somcr[il] = 0.0;
  }
}

// v5q-layern-fix: same layer walk as assignCarbonBd2LayerMonthly, for orgn/avln
// (used only when model_settings.layer_n_remap_fix == 1). Refs: see Ground.h.
void Soil_Bgc::assignNitrogenBd2LayerMonthly() {
  Layer* currl = ground->fstsoill;
  while(currl!=NULL) {
    if(currl->isSoil) {
      currl->orgn = bd->m_sois.orgn[currl->solind-1];
      currl->avln = bd->m_sois.avln[currl->solind-1];
    } else {
      break;
    }
    currl = currl->nextl;
  }
}

// v5q-layern-fix: same layer walk as assignCarbonLayer2BdMonthly, for orgn/avln.
void Soil_Bgc::assignNitrogenLayer2BdMonthly() {
  Layer* currl = ground->fstsoill;
  int lstprocessedlayer = 0;
  while(currl!=NULL) {
    if(currl->isSoil) {
      lstprocessedlayer = currl->solind-1;
      bd->m_sois.orgn[currl->solind-1] = currl->orgn;
      bd->m_sois.avln[currl->solind-1] = currl->avln;
    } else {
      break;
    }
    currl = currl->nextl;
  }
  for(int il = lstprocessedlayer+1; il<MAX_SOI_LAY; il++) {
    bd->m_sois.orgn[il] = 0.0;
    bd->m_sois.avln[il] = 0.0;
  }
}

void Soil_Bgc::prepareIntegration(const bool &mdnfeedback,
                                  const bool &mdavlnflg,
                                  const bool &mdbaseline) {
  this->set_nfeed(mdnfeedback);
  this->set_avlnflg(mdavlnflg);
  this->set_baseline(mdbaseline);
  if (rh_frozen_mode == 1) { rhFrozenSetLayers(); }   // v5q-rh-frozen: texture, porosity per layer

  // moss death rate if any (from Vegetation_bgc.cpp)
  mossdeathc    = bd->m_v2soi.mossdeathc;
  mossdeathn    = bd->m_v2soi.mossdeathn;

  // litter-fall C/N from Vegetation_bgc.cpp
  double blwlfc = bd->m_v2soi.ltrfalc[I_root];
  double abvlfc = fmax(0., bd->m_v2soi.ltrfalcall - blwlfc);
  double blwlfn = bd->m_v2soi.ltrfaln[I_root];
  double abvlfn = fmax(0., bd->m_v2soi.ltrfalnall - blwlfn);

  // Maybe the "below" calc should be done like this?:
  // double abvlfc = bd->m_v2soi.ltrfalc[I_stem] + bd->m_v2soi.ltrfalc[I_leaf];
  // double abvlfn = bd->m_v2soi.ltrfaln[I_stem] + bd->m_v2soi.ltrfaln[I_leaf];

  if (tk_litter_fix) {
    // RTS (thermokarst, after an RTS initiation only; rts-regrow c5f4c45e/bc19d300): root litter goes
    // to layers by root fraction, but only non-moss layers take it. The part with no receiving layer
    // (root fraction in moss layers, or no root fraction at all, e.g. roots removed with a slump) was
    // dropped: route it with the above-ground litter into the first non-moss layer.
    double rtfrac_taken = 0.;
    for(int i=0; i<cd->m_soil.numsl; i++) {
      if (cd->m_soil.type[i] > 0) { rtfrac_taken += bd->m_v2soi.rtlfalfrac[i]; }
      else { ltrflc[i] = 0.; ltrfln[i] = 0.; }
    }
    if (rtfrac_taken < 1.) {
      abvlfc += (1. - rtfrac_taken) * blwlfc;
      abvlfn += (1. - rtfrac_taken) * blwlfn;
    }
  }

  for(int i=0; i<cd->m_soil.numsl; i++) {
    //FIX litterfall should be added to the shallow layer
    //There *must* be a shallow layer
    //if(fstshlwl!=NULL). if(currl->isShlw() && prevl != shlw)
    //  add abvlfc and this shallow layer's blwlfc fraction
    //else
    //  just root death?
    //else if fstshlwl==NULL and there is litterfall, ERROR
    //if (cd->m_soil.type[i]>0) { WRONG
    //soillayer sl = ground ;lksadjf; [i];

    const bool litter_layer = tk_litter_fix ?
        // RTS: the first non-moss layer (fibric, or the top humic/mineral layer when the RTS left no
        //   fibric layer; legacy dropped the above-ground litter then)
        (cd->m_soil.type[i]>0 && (i==0 || cd->m_soil.type[i-1]==0)) :
        ( (i==0 && cd->m_soil.type[i]==1) ||
          ((i>0 && cd->m_soil.type[i]==1) && (cd->m_soil.type[i-1]!=1)) );
    if( litter_layer ) {
      // always put the litterfall from vascular and moss in the
      // first non-moss soil layer
      ltrflc[i] = abvlfc + bd->m_v2soi.mossdeathc + bd->m_v2soi.rtlfalfrac[i] * blwlfc;
      ltrfln[i] = abvlfn + bd->m_v2soi.mossdeathn + bd->m_v2soi.rtlfalfrac[i] * blwlfn;

      abvlfc = 0.;
      abvlfn = 0.;
    } else if(cd->m_soil.type[i]>0) {
      // root death is directly put into each soil layer
      ltrflc[i] = bd->m_v2soi.rtlfalfrac[i] * blwlfc;
      ltrfln[i] = bd->m_v2soi.rtlfalfrac[i] * blwlfn;
    }

    if (ltrflc[i]>0. && ltrfln[i]> 0.) {
      bd->m_soid.ltrfcn[i] = ltrflc[i]/ltrfln[i];
    } else {
      bd->m_soid.ltrfcn[i] = 0.0;
    }
  }

  //SOM decompositin Kd will updated based on previous 12
  //  month accumulative littering C/N
  updateKdyrly4all();

  if (this->nfeed == 1) {
    // vegetation root N extraction
    // Root N extraction per layer, limited to the inorganic N present in each
    // layer, without changing the total extraction (which must equal the
    // vegetation N uptake to conserve N): extraction above a layer's available
    // N is moved to other layers in proportion to their remaining available N
    // (restored from de49c6d5). There is NO total cap: if the total extraction
    // exceeds the total available N in the column (or nothing can be moved),
    // the vegetation's per-layer extraction is used unchanged, as upstream.
    {
      double totex = 0., totav = 0., excess = 0., headroom = 0.;
      for (int i=0; i<cd->m_soil.numsl; i++) {
        double ex = fmax(0., bd->m_soi2v.nextract[i]);
        double av = fmax(0., bd->m_sois.avln[i]);
        totex += ex;
        totav += av;
        rtnextract[i] = fmin(ex, av);
        excess += ex - rtnextract[i];
        headroom += av - rtnextract[i];
      }
      if (excess > 0.) {
        if (totex <= totav && headroom > 0.) {
          for (int i=0; i<cd->m_soil.numsl; i++) {
            double av = fmax(0., bd->m_sois.avln[i]);
            rtnextract[i] += excess * (av - rtnextract[i]) / headroom;
          }
        } else if (n_uptake_shared_cap >= 1) {
          // NEXTRACT (c): keep a per-layer limit (fill every layer to its AVLN, spread only the rest). See NUptakeShare.h.
          double exl[MAX_SOI_LAY], avl[MAX_SOI_LAY];
          const int nn = (cd->m_soil.numsl < MAX_SOI_LAY) ? cd->m_soil.numsl : MAX_SOI_LAY;
          for (int i=0; i<nn; i++) { exl[i] = bd->m_soi2v.nextract[i]; avl[i] = bd->m_sois.avln[i]; }
          nushare::distribute(nn, exl, avl, rtnextract);
        } else {
          for (int i=0; i<cd->m_soil.numsl; i++) {
            rtnextract[i] = bd->m_soi2v.nextract[i];
          }
        }
      }
    }

    if (n_org_uptake == 1) {   // NORG: organic extraction from ORGN (see Soil_Bgc.h / NOrgUptake.h)
      for (int i=0; i<MAX_SOI_LAY; i++) { rtnextract_org[i] = 0.0; }
      for (int i=0; i<cd->m_soil.numsl && i<MAX_SOI_LAY; i++) {
        double x = fmax(0., bd->m_soi2v.nextract_org[i]);
        const double lim = fmax(0., bd->m_sois.orgn[i]);
        if (x > lim) { x = lim; ++norg_guard; }
        rtnextract_org[i] = x;
      }
    }

    //soil liq. water controlling factor for soil N
    //  minralization/immobilization and root N extraction
    for (int i=0; i<cd->m_soil.numsl; i++) {
      bd->m_soid.knmoist[i] = getKnsoilmoist(ed->m_soid.sws[i]);
    }

    //prepare total liq water and available N in soil zones above drainage depth
    //In this version of model, N leaching loss is assumed to with
    // drainage flow from all above-drainage profile as the
    // drainage zone - needs improvement here!
    totdzliq     = 0.;
    totdzavln    = 0.;

    for(int i=0; i<cd->m_soil.numsl; i++) {
      if((cd->m_soil.z[i]+cd->m_soil.dz[i]) <= ed->m_sois.draindepth) { //note: z is at the top of a layer
        totdzliq += fmax(0., ed->m_sois.liq[i]);
        totdzavln += fmax(0., bd->m_sois.avln[i]);
      } else {
        if (cd->m_soil.z[i]<ed->m_sois.draindepth) { //note: z is at the top of a layer
          double fdz = (ed->m_sois.draindepth - cd->m_soil.z[i])
                       /cd->m_soil.dz[i];
          totdzliq += fmax(0., ed->m_sois.liq[i])*fdz;
          totdzavln += fmax(0., bd->m_sois.avln[i])*fdz;
        } else {
          break;
        }
      }
    }

    setFireNRedepInput();
  }
  // v5q: biological N fixation into AVLN (bnf_scheme > 0 only). Refs: see Bnf.h.
  bd->m_a2soi.bnf = 0.0;      // output only (BNF = 0 when off); no model state reads it
  bd->m_a2soi.bnfveg = 0.0;   // output only (BNF_VEG)
  if (bnfp.scheme > 0) {
    bd->m_a2soi.avlninput = (this->nfeed == 1) ? bnf_soil_month : 0.0;
    bd->m_a2soi.bnfveg = (this->nfeed == 1) ? bnf_veg_delivered : 0.0;   // Phase 2 (0 unless bnf_to_plant 1)
    bd->m_a2soi.bnf = bd->m_a2soi.avlninput + bd->m_a2soi.bnfveg;
  }

  // dead standing C due to fire will put into ground debris
  d2wdebrisc = bd->m_v2soi.d2wdebrisc;

  if (this->nfeed == 1) {
    d2wdebrisn = bd->m_v2soi.d2wdebrisn;
  }
};

// Fire-emitted N re-deposition input of this month (nfeed only; called from prepareIntegration).
// fire_n_redep_fix 1: monthly share of the annual re-deposition rate FirData.fire_a2soi.orgn
//   (0 once Cohort resets it one FRI after the fire); deltastate() adds it to ORGN of the top
//   soil layer. 0 (legacy): gated on cd->fri, which is never set, so it is never applied.
void Soil_Bgc::setFireNRedepInput() {
  if (fire_n_redep_fix == 1) {
    bd->m_a2soi.orgninput = fd->fire_a2soi.orgn/12.;
  } else if(cd->yrsdist < cd->fri) {
    bd->m_a2soi.orgninput = fd->fire_a2soi.orgn/12.;
  }
}

void Soil_Bgc::afterIntegration() {
  if (frzrh::nrel == 2 && this->nfeed == 1) {   // S100 FRZRH v2: frozen-part net N (winter_nmin expressions) above the table -> held pool; to AVLN at thaw
    const int nl = std::min(cd->m_soil.numsl, (int)frzrh::NL);
    const double zt = rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr);
    for (int i = 0; i < nl; i++) {
      if (ed->m_sois.ts[i] > 0.0) { if (frzrh::hold[i] != 0.0) { bd->m_sois.avln[i] += frzrh::hold[i]; frzrh::yout += frzrh::hold[i]; frzrh::hold[i] = 0.0; } continue; }
      const double rhs = bd->m_soi2a.rhrawc[i] + bd->m_soi2a.rhsoma[i] + bd->m_soi2a.rhsompr[i] + bd->m_soi2a.rhsomcr[i];
      const double fz = rhs * (1.0 - fmin(1.0, fmax(0.0, tfd_thawshare[i]))) * fmin(1.0, fmax(0.0, fracAboveDepth(cd->m_soil.z[i], cd->m_soil.dz[i], zt)));
      if (!(fz > 0.0)) { continue; }
      const double c = bd->m_sois.rawc[i] + bd->m_sois.soma[i] + bd->m_sois.sompr[i] + bd->m_sois.somcr[i];
      const double ksn = winn::nimmobKsoil(winn::nimmob_mode, bd->m_soid.knmoist[i], bgcpar.rhmoistfrozen);
      const double h2o = winn::nimmobWater(winn::nimmob_mode, ed->m_sois.liq[i], ed->m_sois.ice[i]);
      const double nim = getNimmob(h2o, c, bd->m_sois.orgn[i], bd->m_sois.avln[i], ksn, bgcpar.kn2);
      const double net = getNetmin(nim, c, bd->m_sois.orgn[i], fz, bgcpar.nmincnsoil, decay, calpar.micbnup, 1.0);
      const double h0 = frzrh::hold[i];
      frz2::applyNet(net, bd->m_sois.orgn[i], frzrh::hold[i], bd->m_sois.avln[i]);
      if (frzrh::hold[i] > h0) { frzrh::yin += frzrh::hold[i] - h0; } else { frzrh::yout += h0 - frzrh::hold[i]; }
    }
    for (int i = nl; i < frzrh::NL; i++) { if (frzrh::hold[i] != 0.0 && nl > 0) { bd->m_sois.avln[nl - 1] += frzrh::hold[i]; frzrh::yout += frzrh::hold[i]; frzrh::hold[i] = 0.0; } }   // removed layers: held N to the deepest AVLN
  }
  if (frzrh::nrel == 1 && this->nfeed == 1) {   // S98 FRZRH (ii): frozen-part RH above the table releases N (pool N:C) into a held pool; to AVLN at thaw
    const int nl = std::min(cd->m_soil.numsl, (int)frzrh::NL);
    const double zt = rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr);
    for (int i = 0; i < nl; i++) {
      const double rh = bd->m_soi2a.rhrawc[i] + bd->m_soi2a.rhsoma[i] + bd->m_soi2a.rhsompr[i] + bd->m_soi2a.rhsomcr[i];
      const double c = bd->m_sois.rawc[i] + bd->m_sois.soma[i] + bd->m_sois.sompr[i] + bd->m_sois.somcr[i];
      frzrh::nrelLayer(rh, tfd_thawshare[i], fracAboveDepth(cd->m_soil.z[i], cd->m_soil.dz[i], zt), c, bd->m_sois.orgn[i], frzrh::hold[i], bd->m_sois.avln[i], ed->m_sois.ts[i] > 0.0);
    }
    for (int i = nl; i < frzrh::NL; i++) { if (frzrh::hold[i] != 0.0 && nl > 0) { bd->m_sois.avln[nl - 1] += frzrh::hold[i]; frzrh::yout += frzrh::hold[i]; frzrh::hold[i] = 0.0; } }   // removed layers: held N to the deepest AVLN
  }

  // Update layer values here instead of Integrator::y2cstate_soi()
  //  due to variable access.
  Layer* currl = ground->fstmossl;
  while(currl->nextl != NULL){
    currl->rawc = bd->m_sois.rawc[currl->solind-1];
    currl->soma = bd->m_sois.soma[currl->solind-1];
    currl->sompr = bd->m_sois.sompr[currl->solind-1];
    currl->somcr = bd->m_sois.somcr[currl->solind-1];

    currl->orgn = bd->m_sois.orgn[currl->solind-1];
    currl->avln = bd->m_sois.avln[currl->solind-1];

    currl = currl->nextl;
  }

  // Update total carbon pool array
  for(int i=0; i<cd->m_soil.numsl; i++) {
    bd->m_soid.tsomc[i] = bd->m_sois.rawc[i] + bd->m_sois.soma[i]
                          + bd->m_sois.sompr[i] + bd->m_sois.somcr[i];
  }
};

void Soil_Bgc::clear_del_structs(){
  //soistate_bgc del_sois
  del_sois.wdebrisc = 0.0;
  del_sois.wdebrisn = 0.0;

  //soi2soi_bgc del_soi2soi
  del_soi2soi.netnminsum = 0.0;
  del_soi2soi.nimmobsum = 0.0;

  //soi2atm_bgc del_soi2a
  del_soi2a.rhwdeb = 0.0;
  del_soi2a.rhrawcsum = 0.0;
  del_soi2a.rhsomasum = 0.0;
  del_soi2a.rhsomprsum = 0.0;
  del_soi2a.rhsomcrsum = 0.0;
  del_soi2a.rhsom = 0.0;

  //soi2lnd_bgc del_soi2l
  del_soi2l.doclost = 0.0;
  del_soi2l.avlnlost = 0.0;
  del_soi2l.orgnlost = 0.0;

  //atm2soi_bgc del_a2soi
  del_a2soi.orgcinput = 0.0;
  del_a2soi.orgninput = 0.0;
  del_a2soi.avlninput = 0.0;

  for(int il=0; il<MAX_SOI_LAY; il++){
    del_sois.rawc[il] = 0.0;
    del_sois.soma[il] = 0.0;
    del_sois.sompr[il] = 0.0;
    del_sois.somcr[il] = 0.0;
    del_sois.orgn[il] = 0.0;
    del_sois.avln[il] = 0.0;

    del_soi2soi.netnmin[il] = 0.0;
    del_soi2soi.nimmob[il] = 0.0;
    del_soi2soi.ch4_rawc[il] = 0.0;
    del_soi2soi.ch4_soma[il] = 0.0;
    del_soi2soi.ch4_sompr[il] = 0.0;
    del_soi2soi.ch4_somcr[il] = 0.0;

    del_soi2a.rhrawc[il] = 0.0;
    del_soi2a.rhsoma[il] = 0.0;
    del_soi2a.rhsompr[il] = 0.0;
    del_soi2a.rhsomcr[il] = 0.0;

    ch4_prod_rawc_monthly[il] = 0.0;
    ch4_prod_soma_monthly[il] = 0.0;
    ch4_prod_sompr_monthly[il] = 0.0;
    ch4_prod_somcr_monthly[il] = 0.0;
    ch4_oxid_monthly[il] = 0.0;
  }
};

void Soil_Bgc::initializeState() {

  // Set initiate state variable
  double shlwc = chtlu->initshlwc;
  double deepc = chtlu->initdeepc;
  double minec = chtlu->initminec;

  initSoilCarbon(shlwc, deepc, minec);
  assignCarbonLayer2BdMonthly();

  bd->m_sois.wdebrisc = 0;

  // Initial N based on input total and SOM C profile
  double sum_total_C = shlwc + deepc + minec;

  for (int il=0; il<MAX_SOI_LAY; il++ ) {
    double total_monthly_C = bd->m_sois.rawc[il] +
                             bd->m_sois.soma[il] +
                             bd->m_sois.sompr[il] +
                             bd->m_sois.somcr[il];

    // Available N should only be calculated where roots are actively
    // turning over (ie, root zone)
    bool root_presence = false;
    double sum_root_frac = 0.0;

    for (int ipft=0; ipft<NUM_PFT; ++ipft) {
      sum_root_frac += cd->m_soil.frootfrac[il][ipft];
    }

    if (sum_root_frac > 0.0) {
      root_presence = true;
    }

    if (total_monthly_C > 0.0 && sum_total_C > 0.0) {

      if (root_presence) {
        bd->m_sois.avln[il] = chtlu->initavln * total_monthly_C/sum_total_C;
      } else {
        bd->m_sois.avln[il] = 0.0;
      }

      bd->m_sois.orgn [il] = chtlu->initsoln * total_monthly_C/sum_total_C;

    } else {
      bd->m_sois.avln [il] = 0.0;
      bd->m_sois.orgn [il] = 0.0;
    }
  } // end soil layer loop
}

void Soil_Bgc::set_state_from_restartdata(const RestartData & rdata) {

  for (int il =0; il<MAX_SOI_LAY; il++) {

    if(rdata.rawc[il]>=0) {
      bd->m_sois.rawc[il] = rdata.rawc[il];
    } else {
      bd->m_sois.rawc[il] = 0;
    }

    if(rdata.soma[il]>=0) {
      bd->m_sois.soma[il] = rdata.soma[il];
    } else {
      bd->m_sois.soma[il] = 0;
    }

    if(rdata.sompr[il]>=0) {
      bd->m_sois.sompr[il]= rdata.sompr[il];
    } else {
      bd->m_sois.sompr[il] = 0;
    }

    if(rdata.somcr[il]>=0) {
      bd->m_sois.somcr[il]= rdata.somcr[il];
    } else {
      bd->m_sois.somcr[il] = 0;
    }

    if(rdata.orgn[il]>=0) {
      bd->m_sois.orgn[il] = rdata.orgn[il];
    } else {
      bd->m_sois.orgn[il] = 0;
    }

    if(rdata.avln[il]>=0) {
      bd->m_sois.avln[il] = rdata.avln[il];
    } else {
      bd->m_sois.avln[il] = 0;
    }

    for(int i=0; i<10; i++) {
      bd->prvltrfcnque[il].clear();
      double tmpcn = rdata.prvltrfcnA[i][il];

      if(tmpcn!=MISSING_D) {
        bd->prvltrfcnque[il].push_back(tmpcn);
      }
    }
  }

  ground->set_ch4_bylayer(&rdata.ch4[0]);

  bd->m_sois.wdebrisc = rdata.wdebrisc;
  bd->m_sois.wdebrisn = rdata.wdebrisn;
  orgri::atRestart(rdata.TYPEsoil, bd->m_sois.rawc, bd->m_sois.soma, bd->m_sois.sompr, bd->m_sois.somcr, bd->m_sois.orgn, MAX_SOI_LAY);   // S110
  assignCarbonBd2LayerMonthly();

  bnf_memory_from_restart(rdata);   // restart-state-carry
};

void Soil_Bgc::initializeParameter() {
  BOOST_LOG_SEV(glg, info) << "Initializing parameters in Soil_Bgc from chtlu (CohortLookup) values.";
  calpar.micbnup    = chtlu->micbnup;
  calpar.kdcrawc    = chtlu->kdcrawc;
  calpar.kdcsoma    = chtlu->kdcsoma;
  calpar.kdcsompr   = chtlu->kdcsompr;
  calpar.kdcsomcr   = chtlu->kdcsomcr;
  calpar.s2df_rawc = chtlu->s2df_rawc;
  calpar.s2df_soma = chtlu->s2df_soma;
  calpar.s2df_sompr = chtlu->s2df_sompr;
  calpar.s2df_somcr = chtlu->s2df_somcr;
  calpar.d2mf_rawc = chtlu->d2mf_rawc;
  calpar.d2mf_soma = chtlu->d2mf_soma;
  calpar.d2mf_sompr = chtlu->d2mf_sompr;
  calpar.d2mf_somcr = chtlu->d2mf_somcr;
  calpar.kdcrawc_ch4 = chtlu->kdcrawc_ch4;
  calpar.kdcsoma_ch4 = chtlu->kdcsoma_ch4;
  calpar.kdcsompr_ch4 = chtlu->kdcsompr_ch4;
  calpar.kdcsomcr_ch4 = chtlu->kdcsomcr_ch4;
  calpar.ch4_ebul_rate = chtlu->ch4_ebul_rate;
  calpar.ch4_transport_rate = chtlu->ch4_transport_rate;
  calpar.prodq10_ch4 = chtlu->prodq10_ch4;
  calpar.oxidq10_ch4 = chtlu->oxidq10_ch4;
  calpar.prodTref_ch4 = chtlu->prodTref_ch4;
  calpar.oxidTref_ch4 = chtlu->oxidTref_ch4;
  calpar.oxidkm_ch4 = chtlu->oxidkm_ch4;
  calpar.oxidVmax_ch4 = chtlu->oxidVmax_ch4;

  bgcpar.rhq10 = chtlu->rhq10;
  bgcpar.rhmoistfrozen = rmf_override_on ? rmf_override_val : chtlu->rhmoistfrozen;  // rhmoistfrozen_override
  bgcpar.moistmin = chtlu->moistmin;
  bgcpar.moistmax = chtlu->moistmax;
  bgcpar.moistopt = chtlu->moistopt;
  bgcpar.fsoma = chtlu->fsoma;
  bgcpar.fsompr = chtlu->fsompr;
  bgcpar.fsomcr = chtlu->fsomcr;
  bgcpar.som2co2 = chtlu->som2co2;
  bgcpar.lcclnc = chtlu->lcclnc;
  bgcpar.kn2 = chtlu->kn2;
  bgcpar.propftos = chtlu->propftos;
  bgcpar.fnloss = chtlu->fnloss;
  bgcpar.nmincnsoil = chtlu->nmincnsoil;

  BOOST_LOG_SEV(glg, info) << "Calculating parameter in Soil_Bgc from Jenkinson and Rayner (1977).";
  // Alternatively these can be estimated from Ks calibrated.
  // Jenkinson and Rayner (1977):
  //   1t plant C / ha / yr for 10,000yrs, will produce:
  //   0.48t RAWC + 0.28t SOMA + 11.3t SOMPR + 12.2t SOMCR = 24.26 tC
  bgcpar.eqrawc = 0.48 / (0.48 + 0.28 + 11.3 + 12.2);
  bgcpar.eqsoma = 0.28 / (0.48 + 0.28 + 11.3 + 12.2);
  bgcpar.eqsompr = 11.3 / (0.48 + 0.28 + 11.3 + 12.2);
  bgcpar.eqsomcr = 12.2 / (0.48 + 0.28 + 11.3 + 12.2);

  BOOST_LOG_SEV(glg, info) << "Calculating decay in Soil_Bgc.";
  decay = 0.26299 +
          (1.14757 * bgcpar.propftos) -
          (0.42956 * pow((double)bgcpar.propftos, 2.0));
}

void Soil_Bgc::initSoilCarbon(double & initshlwc, double & initdeepc,
                              double & initminec) {
  for(int il =0; il <MAX_SOI_LAY ; il++) {
    bd->m_sois.rawc[il] = 0.0;
    bd->m_sois.soma[il] = 0.0;
    bd->m_sois.sompr[il] = 0.0;
    bd->m_sois.somcr[il] = 0.0;
  }

  initOslayerCarbon(initshlwc, initdeepc);

  if (initminec<0.10) {
    initminec = 0.10;
  }

  initMslayerCarbon(initminec);
};

// initialize Organic Soil layers' carbon based on input layer thickness
void Soil_Bgc::initOslayerCarbon(double & shlwc, double & deepc) {
  Layer* currl = ground->fstsoill;
  double dbmtop = 0.0;
  double dbmbot = 0.0;
  double cumcarbontop = 0.0;
  double cumcarbonbot = 0.0;
  double cumcarbonshlw = 0.0;
  double cumcarbondeep = 0.0;

  while(currl!=NULL) {
    if(currl->isSoil) {
      if (currl->isMineral || currl->isRock) {
        break;
      }

      if (currl==ground->fstmossl
          || currl==ground->fstshlwl
          || currl==ground->fstdeepl) {
        dbmtop = 0.0;
        cumcarbontop = 0.0;
      }

      dbmbot = dbmtop+currl->dz;

      if(currl->isFibric) {
        cumcarbonbot = ground->soildimpar.coefshlwa
                       * pow(dbmbot*100., ground->soildimpar.coefshlwb*1.)
                       * 10000; //from gC/cm2 to gC/m2
        cumcarbonshlw += cumcarbonbot - cumcarbontop;
      } else if(currl->isHumic) {
        cumcarbonbot = ground->soildimpar.coefdeepa
                       * pow(dbmbot*100., ground->soildimpar.coefdeepb*1.)
                       * 10000; //from gC/cm2 to gC/m2
        cumcarbondeep += cumcarbonbot - cumcarbontop;
      }

      if( cumcarbonbot - cumcarbontop > 0.0 ) {
        if (currl->isOrganic) {
          currl->rawc  = bgcpar.eqrawc * (cumcarbonbot - cumcarbontop); //note: those eq-fractions of SOM pools must be estimated before
          currl->soma  = bgcpar.eqsoma * (cumcarbonbot - cumcarbontop);
          currl->sompr = bgcpar.eqsompr * (cumcarbonbot - cumcarbontop);
          currl->somcr = bgcpar.eqsomcr * (cumcarbonbot - cumcarbontop);
        } else if (currl->isMoss) {

          // moss layers are not 'normal' soil organic layers, so contain
          // no C in the normal soil C pools
          currl->rawc  = 0.0;
          currl->soma  = 0.0;
          currl->sompr = 0.0;
          currl->somcr = 0.0;

        } else {
          currl->rawc  = 0.0;
          currl->soma  = 0.0;
          currl->sompr = 0.0;
          currl->somcr = 0.0;
        }
      } else {
        currl->rawc  = 0.0;
        currl->soma  = 0.0;
        currl->sompr = 0.0;
        currl->somcr = 0.0;
      }

      cumcarbontop = cumcarbonbot;
      dbmtop = dbmbot;
    } else {
      break;
    }

    currl = currl->nextl;
  }

  //Above calculation will give all soil organic layer C content UPON two
  //  parameters and thickness, the following will adjust that by
  //  actual initial SOMC amount as an input
  double adjfactor = 1.0;
  currl = ground->fstshlwl;

  while(currl!=NULL) {
    if(currl->isSoil) {
      if(currl->isOrganic) {
        if (currl->isFibric) {
          adjfactor = shlwc/cumcarbonshlw;
        } else if (currl->isHumic) {
          adjfactor = deepc/cumcarbondeep;
        }

        currl->rawc  *= adjfactor;
        currl->soma  *= adjfactor;
        currl->sompr *= adjfactor;
        currl->somcr *= adjfactor;
      } else {
        break;
      }
    }

    currl = currl->nextl;
  }
};

void Soil_Bgc::initMslayerCarbon(double & minec) {
  double dbm = 0.;
  double prevcumcarbon = 0.;
  double cumcarbon = 0.;
  double ca =  ground->soildimpar.coefminea;
  double cb = ground->soildimpar.coefmineb;
  Layer* currl = ground->fstminel;
  double totsomc = 0.0;

  while(currl!=NULL) {
    if(currl->isSoil) {
      dbm += currl->dz;
      cumcarbon = ca*(pow(dbm*100,cb))*10000;

      // deep_carbon 1: down to deepc_minec_maxdepth (5 m, deep_carbon_v2 b8f142f6); legacy 2 m
      if(cumcarbon-prevcumcarbon>0.01 && dbm<=(deep_carbon == 1 ? deepc_minec_maxdepth : 2.0)) {  // somc will not exist more than 2 m intially
        currl->rawc  = bgcpar.eqrawc * (cumcarbon -prevcumcarbon);
        currl->soma  = bgcpar.eqsoma * (cumcarbon -prevcumcarbon);
        currl->sompr = bgcpar.eqsompr * (cumcarbon -prevcumcarbon);
        currl->somcr = bgcpar.eqsomcr * (cumcarbon -prevcumcarbon);
      } else {
        currl->rawc  = 0.0;    //
        currl->soma  = 0.0;
        currl->sompr = 0.0;
        currl->somcr = 0.0;
      }

      prevcumcarbon = cumcarbon;
      totsomc += currl->rawc+currl->soma+currl->sompr+currl->somcr;
    } else {
      break;
    }

    currl =currl->nextl;
  }

  //Above calculation will give all soil mineral layer C content UPON
  //  two parameters, the following will adjust that by actual
  //  initial MINEC amount as an input
  double adjfactor = 1.0;

  if (totsomc>0.) {
    adjfactor=minec/totsomc;
  }

  currl = ground->fstminel;

  while(currl!=NULL) {
    if(currl->isSoil) {
      currl->rawc *= adjfactor;
      currl->soma *= adjfactor;
      currl->sompr *= adjfactor;
      currl->somcr *= adjfactor;
    }

    currl =currl->nextl;
  }
};

// before delta and afterdelta are considered in Integrator
void Soil_Bgc::deltac() {
  double krawc = 0.0;     // for littering materials (in model, rawc)
  double ksoma = 0.0;     // for active SOM (in model, soma)
  double ksompr = 0.0;    // for PR SOM (in model, sompr)
  double ksomcr = 0.0;    // for CR SOM (in model, somcr)
  // v5q-rh-frozen (rh_frozen_mode 1): permafrost table depth, see Soil_Bgc.h
  const double rhf_zt = (rh_frozen_mode == 1)
                        ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;
  static_assert(MAX_SOI_LAY <= frzrh::NL, "FrozenGate98.h NL");
  const double frz_zt = (frzrh::deep_mode == 1) ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;   // S98 FRZRH (i): permafrost table

  for (int il =0; il<cd->m_soil.numsl; il++) {
    //HG: 01122023 - this condition allows for winter respiration
    //(Natali et al. 2019, Nature Climate Change)
    if (ed->m_sois.ts[il] < 0.0) {
      bd->m_soid.rhmoist[il] = bgcpar.rhmoistfrozen;
    } else {
      // Yuan: vwc normalized by total pore - this will allow
      // respiration (methane/oxidation) implicitly
      // BM: Not sure what this comment means? HG?
      bd->m_soid.rhmoist[il] = getRhmoist( ed->m_soid.sws[il],
                                           bgcpar.moistmin,
                                           bgcpar.moistmax,
                                           bgcpar.moistopt );
    }

    bd->m_soid.rhq10[il] = getRhq10(ed->m_sois.ts[il]);
    if (thawfrac_decomp == 1) {   // v5q-thawfrac-decomp: thawed-fraction-weighted modifier, see Soil_Bgc.h
      const double fthaw = thawFraction(ed->m_sois.frozenfrac[il], ed->m_sois.ts[il]);
      double E;
      if (rh_frozen_mode == 1) {   // v5q-rh-frozen: unfrozen-water rate above the permafrost table
        const double w_al = fracAboveDepth(cd->m_soil.z[il], cd->m_soil.dz[il], rhf_zt);
        const double efr_al = (w_al > 0.0) ? rhFrozenEfr(il, ed->m_sois.ts[il]) : 0.0;
        E = thawfracModifier(fthaw, ed->m_sois.ts[il], ed->m_soid.sws[il], tfd_thawshare[il],
                             w_al, efr_al);
      } else {
        E = thawfracModifier(fthaw, ed->m_sois.ts[il], ed->m_soid.sws[il], tfd_thawshare[il]);
      }
      if (frzrh::deep_mode == 1) {   // S98 FRZRH (i): no frozen respiration in the part of the layer below the permafrost table
        const double wab = fracAboveDepth(cd->m_soil.z[il], cd->m_soil.dz[il], frz_zt);
        const double efr_leg = bgcpar.rhmoistfrozen * getRhq10(fmin(ed->m_sois.ts[il], 0.0));
        E = frzrh::stopBelow(E, fthaw, wab, efr_leg, tfd_thawshare[il]);
      }
      bd->m_soid.rhmoist[il] = E / bd->m_soid.rhq10[il];   // rhq10 = Q10^(ts/10) > 0
    }
    krawc = bgcpar.kdrawc[il];
    ksoma = bgcpar.kdsoma[il];
    ksompr = bgcpar.kdsompr[il];
    ksomcr = bgcpar.kdsomcr[il];

    if(tmp_sois.rawc[il]>0.) {
      del_soi2a.rhrawc[il] = (krawc * tmp_sois.rawc[il]
                              * bd->m_soid.rhmoist[il] * bd->m_soid.rhq10[il]);
    } else {
      del_soi2a.rhrawc[il] = 0.;
    }

    if(tmp_sois.soma[il]>0) {
      del_soi2a.rhsoma[il] = ksoma*tmp_sois.soma[il]
                             * bd->m_soid.rhmoist[il] * bd->m_soid.rhq10[il];
    } else {
      del_soi2a.rhsoma[il] = 0.;
    }

    if(tmp_sois.sompr[il]>0) {
      del_soi2a.rhsompr[il] = ksompr*tmp_sois.sompr[il]
                              * bd->m_soid.rhmoist[il] * bd->m_soid.rhq10[il];
    } else {
      del_soi2a.rhsompr[il] = 0.;
    }

    if(tmp_sois.somcr[il]>0) {
      del_soi2a.rhsomcr[il] = ksomcr*tmp_sois.somcr[il]
                              * bd->m_soid.rhmoist[il] * bd->m_soid.rhq10[il];
    } else {
      del_soi2a.rhsomcr[il] = 0.;
    }

    del_soi2soi.ch4_rawc[il] = bd->m_soi2soi.ch4_rawc[il];
    del_soi2soi.ch4_soma[il] = bd->m_soi2soi.ch4_soma[il];
    del_soi2soi.ch4_sompr[il] = bd->m_soi2soi.ch4_sompr[il];
    del_soi2soi.ch4_somcr[il] = bd->m_soi2soi.ch4_somcr[il];

    if (tk_floor_on) {
      // RTS floor: oxygen limitation, then labile-limited cap on exposed mineral C (RTSFloor.h)
      double m = tk_rhmult[il];
      double r = (del_soi2a.rhrawc[il] + del_soi2a.rhsoma[il] + del_soi2a.rhsompr[il] + del_soi2a.rhsomcr[il]) * m;
      if (tk_navln_exempt) { tk_rh_precap[il] = r; }
      if (tk_cap_on && tk_capmask[il] && r > 0.0) {
        const double c = std::max(0.0, tmp_sois.rawc[il]) + std::max(0.0, tmp_sois.soma[il])
                       + std::max(0.0, tmp_sois.sompr[il]) + std::max(0.0, tmp_sois.somcr[il]);
        m *= RTSFloor::capLayerRH(tk_floorpar, tk_months, r, c) / r;
      }
      del_soi2a.rhrawc[il] *= m; del_soi2a.rhsoma[il] *= m;
      del_soi2a.rhsompr[il] *= m; del_soi2a.rhsomcr[il] *= m;
    }
  } // loop for each soil layer
  if (tk_floor_on && tk_rmin_target > 0.0) {
    // RTS floor minimum respiration (RTSFloor.h (4)): from the existing pools only
    double w[MAX_SOI_LAY];
    const int n = std::min(cd->m_soil.numsl, MAX_SOI_LAY);
    for (int il = 0; il < n; il++) { w[il] = bd->m_soid.rhmoist[il] * bd->m_soid.rhq10[il]; }
    RTSFloor::applyMinimum(tk_rmin_target, n, w, tmp_sois.rawc, tmp_sois.soma, tmp_sois.sompr, tmp_sois.somcr,
                           del_soi2a.rhrawc, del_soi2a.rhsoma, del_soi2a.rhsompr, del_soi2a.rhsomcr);
  }

  // for wood debris at ground surface
  del_soi2a.rhwdeb = 0.;

  if(tmp_sois.wdebrisc > 0) {
    double rhmoist_wd = 0.0;
    double rhq10_wd = 0.0;
    double wdkd = 0.0;

    for (int il =0; il<cd->m_soil.numsl; il++) {
      if(cd->m_soil.type[il] > 0) { // 0 moss 1 shlw, and 2 deep
        rhmoist_wd = bd->m_soid.rhmoist[il];
        rhq10_wd = bd->m_soid.rhq10[il];
        wdkd = bgcpar.kdrawc[il];
        break; // Taking the first non-moss layer's only for wood debris
      }
    }

    del_soi2a.rhwdeb = wdkd * tmp_sois.wdebrisc * rhmoist_wd * rhq10_wd;
  }
};

/** soil N budget */
void Soil_Bgc::deltan() {
  if (bageq::on) { bageq::zero(bageq::cur); }   // BAGEQ (section 80), diagnostic only
  if (this->nfeed == 1) { // soil-plant N cycle switched on
    // Total N immobilization and net mineralization
    totnetnmin = 0.0;
    // WINTERN (section 83): permafrost table for the seasonally frozen layer weight (winter_nmin 2), see include/WinterNmin.h
    const double winn_zt = (winn::mode == 2) ? rhFrozenTableDepth(ed->m_soid.ald, ed->y_soid.ald, cd->d2m_ald_prevyr) : 0.0;
    double pool_ge[MAX_SOI_LAY] = {0.0}, pool_ie[MAX_SOI_LAY] = {0.0};   // AVLNPOOL (section 90): thawed-part gross / immobilisation by layer
    double winn_fz[MAX_SOI_LAY] = {0.0};   // frozen-part net N by layer: added after the AVLN-budget check/rescale below (it is a within-layer ORGN->AVLN transfer)

    for(int i=0; i<cd->m_soil.numsl; i++) {
      double totc = tmp_sois.rawc[i] +
                    tmp_sois.soma[i] +
                    tmp_sois.sompr[i] +
                    tmp_sois.somcr[i];

      double rhsum = del_soi2a.rhrawc[i] +
                     del_soi2a.rhsoma[i] +
                     del_soi2a.rhsompr[i]+
                     del_soi2a.rhsomcr[i];

      if (tk_navln_exempt && tk_floor_on && tk_cap_on && tk_capmask[i]) { rhsum = std::max(rhsum, tk_rh_precap[i]); }  // RTS regrow

      double ksn = bd->m_soid.knmoist[i];
      if (nimmob_thawshare == 1) {   // NIMMOB_THAWSHARE 1: thawed-part moisture scalar, as decomposition
        ksn = nimmobKsoil(ksn, ed->m_soid.sws[i], thawFraction(ed->m_sois.frozenfrac[i], ed->m_sois.ts[i]),
                          nimmob_thawshare, thawfrac_moist_mode);
      }
      double nimmob = getNimmob(ed->m_sois.liq[i], totc,
                                tmp_sois.orgn[i], tmp_sois.avln[i],
                                ksn, bgcpar.kn2);
      if (nimmob_thawshare == 2) { nimmob *= nimmobScale(tfd_thawshare[i], nimmob_thawshare); }   // NIMMOB_THAWSHARE 2

      del_soi2soi.nimmob[i] = nimmob;
      if (thawfrac_decomp == 1) {   // v5q-thawfrac-decomp: thawed part (gate open) only, see Soil_Bgc.h
        const double ts_gate = (tfd_thawshare[i] > 0.0) ? 1.0 : ed->m_sois.ts[i];
        del_soi2soi.netnmin[i] = getNetmin(nimmob, totc, tmp_sois.orgn[i],
                                           rhsum * tfd_thawshare[i], bgcpar.nmincnsoil,
                                           decay, calpar.micbnup, ts_gate);
      } else {
      del_soi2soi.netnmin[i] = getNetmin(nimmob, totc, tmp_sois.orgn[i],
                                         rhsum ,bgcpar.nmincnsoil,
                                         decay, calpar.micbnup, ed->m_sois.ts[i]);
      }

      // WINTERN (section 83): N of the frozen part of the layer's decomposition (default off: winn::mode == 0 skips this block)
      double fz_gp = 0.0, fz_ip = 0.0, fz_ge = 0.0, fz_ie = 0.0, fz_rh = 0.0;
      if (winn::mode != 0 && thawfrac_decomp == 1) {
        const double wfz = winn::layerWeight(winn::mode, fracAboveDepth(cd->m_soil.z[i], cd->m_soil.dz[i], winn_zt));
        fz_rh = rhsum * (1.0 - tfd_thawshare[i]) * wfz;
        if (fz_rh > 0.0) {
          const double ksn_fz = winn::nimmobKsoil(winn::nimmob_mode, bd->m_soid.knmoist[i], bgcpar.rhmoistfrozen);
          const double h2o_fz = winn::nimmobWater(winn::nimmob_mode, ed->m_sois.liq[i], ed->m_sois.ice[i]);
          const double nimmob_fz = getNimmob(h2o_fz, totc, tmp_sois.orgn[i], tmp_sois.avln[i], ksn_fz, bgcpar.kn2);
          double nfz = getNetmin(nimmob_fz, totc, tmp_sois.orgn[i], fz_rh, bgcpar.nmincnsoil, decay, calpar.micbnup, 1.0);
          if (nfz < 0.0) { nfz = -limitedExtraction(-nfz, tmp_sois.avln[i], n_extract_tau); }   // immobilisation cannot exceed the layer's own AVLN (G1 limiter)
          winn_fz[i] = nfz;
          if (bageq::on) { bageq::split(nimmob_fz, totc, tmp_sois.orgn[i], fz_rh, bgcpar.nmincnsoil, decay, calpar.micbnup, 1.0, fz_gp, fz_ip, fz_ge, fz_ie); }
        } else { fz_rh = 0.0; }
      }

      if (bageq::on && i < bageq::NL) {   // BAGEQ (section 80): read-only split of the net just computed (same inputs as getNetmin)
        const bool tf = (thawfrac_decomp == 1);
        const double rh_u = tf ? rhsum * tfd_thawshare[i] : rhsum;
        const double ts_u = tf ? ((tfd_thawshare[i] > 0.0) ? 1.0 : ed->m_sois.ts[i]) : ed->m_sois.ts[i];
        double gp, ip, ge, ie;
        bageq::split(nimmob, totc, tmp_sois.orgn[i], rh_u, bgcpar.nmincnsoil, decay, calpar.micbnup, ts_u, gp, ip, ge, ie);
        bageq::cur[bageq::GROSS_PLAIN][i] = gp; bageq::cur[bageq::IMMOB_PLAIN][i] = ip;
        bageq::cur[bageq::GROSS_EFF][i] = ge;   bageq::cur[bageq::IMMOB_EFF][i] = ie;
        bageq::cur[bageq::GROSS_PLAIN][i] += fz_gp; bageq::cur[bageq::IMMOB_PLAIN][i] += fz_ip;   // WINTERN: frozen part added to the split sums
        bageq::cur[bageq::GROSS_EFF][i] += fz_ge;   bageq::cur[bageq::IMMOB_EFF][i] += fz_ie;
        bageq::cur[bageq::NET_RAW][i] = del_soi2soi.netnmin[i] + winn_fz[i]; bageq::cur[bageq::RH_USED][i] = rh_u + fz_rh;
      }

      if (avlnpool::mode == 1) {   // AVLNPOOL (section 90, T2): gross / immobilisation split of the thawed-part net (same inputs as getNetmin)
        const bool tf = (thawfrac_decomp == 1);
        const double rh_u = tf ? rhsum * tfd_thawshare[i] : rhsum;
        const double ts_u = tf ? ((tfd_thawshare[i] > 0.0) ? 1.0 : ed->m_sois.ts[i]) : ed->m_sois.ts[i];
        double gp, ip;
        bageq::split(nimmob, totc, tmp_sois.orgn[i], rh_u, bgcpar.nmincnsoil, decay, calpar.micbnup, ts_u, gp, ip, pool_ge[i], pool_ie[i]);
      }

      totnetnmin += del_soi2soi.netnmin[i];
    }

    //m_soi2v.nuptake IS calculated in Vegetation_Bgc.cpp and
    //  integrated in 'Cohort.cpp'
    // Use the per-layer root N extraction (see prepareIntegration()); its
    // total equals the vegetation N uptake.
    totnextract = 0.;

    if (nxLimiterOn()) {  // Fix G1 (v5n): AVLN part of the extraction (see deltastate)
      for (int il=0; il<cd->m_soil.numsl; il++) {
        if (bd->m_v2soi.rtlfalfrac[il] > 0. || n_rootless_fix == 2) {
          totnextract += limitedExtraction(rtnextract[il], tmp_sois.avln[il], n_extract_tau);
        } else {
          totnextract += rtnextract[il];
        }
      }
    } else {
    for (int il=0; il<cd->m_soil.numsl; il++) {
      totnextract += rtnextract[il];
    }
    }

    dg_nscale = 1.0; dg_totnetnmin_raw = totnetnmin; dg_totnextract = totnextract; dg_totdzavln = totdzavln; // v5n diag only
    if (resc::mode == 1 && avlnpool::mode == 1) {   // AVLNPOOL (section 90, T2): pooled limit over the thawed organic horizon (see include/AvlnPool.h)
      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);
      bool unf[MAX_SOI_LAY], inp[MAX_SOI_LAY]; double zt[MAX_SOI_LAY];
      for (int i = 0; i < nsl; i++) { unf[i] = (ed->m_sois.ts[i] > 0.0) || (thawfrac_decomp == 1 && tfd_thawshare[i] > 0.0); zt[i] = cd->m_soil.z[i]; }
      const int np = avlnpool::poolMask(nsl, cd->m_soil.type, unf, zt, avlnpool::maxdepth, inp);
      double pI = 0.0, pG = 0.0, pA = 0.0;
      for (int i = 0; i < nsl; i++) {
        if (inp[i]) { pI += std::max(0.0, pool_ie[i]); pG += std::max(0.0, pool_ge[i]); pA += std::max(0.0, tmp_sois.avln[i]); }
        else if (del_soi2soi.netnmin[i] < 0.0) { del_soi2soi.netnmin[i] = -limitedExtraction(-del_soi2soi.netnmin[i], tmp_sois.avln[i], n_extract_tau); }   // outside the pool: mode-1 own-AVLN limit
      }
      const double pD = pI - pG;   // net demand of the pool on AVLN
      const double pS = (np > 0 && pD > 0.0) ? pD - limitedExtraction(pD, pA, n_extract_tau) : 0.0;   // shortfall
      avlnpool::share(nsl, inp, pool_ie, tmp_sois.avln, pS, del_soi2soi.netnmin, avlnpool::xfer);
      totnetnmin = 0.0;
      for (int i = 0; i < cd->m_soil.numsl; i++) { totnetnmin += del_soi2soi.netnmin[i]; }
    } else if (resc::mode == 1) {   // RESC (section 85): immobilising layers limited by their own AVLN; the column-wide rescale below is skipped
      totnetnmin = limitImmobilisation(del_soi2soi.netnmin, tmp_sois.avln, cd->m_soil.numsl, n_extract_tau);
    }
    if (this->avlnflg == 1) { // open-N (inorganic) swithed on - note here ONLY 'lost' considered, while 'input' shall be from outside if any
      del_soi2l.avlnlost = 0.;  // N leaching out with drainage water

      if(totdzliq>0) {
        // v5q-leach-curn: 1 = drainage-zone AVLN of the current state (rate -> 0 as the zone
        // empties); 0 = legacy month-start totdzavln. Refs: see Soil_Bgc.h.
        const double dzavln = (n_leach_curn_fix == 1)
            ? drainZoneAvln(cd->m_soil.numsl, cd->m_soil.z, cd->m_soil.dz, tmp_sois.avln, ed->m_sois.draindepth)
            : totdzavln;
        del_soi2l.avlnlost = dzavln / totdzliq * bgcpar.fnloss * fnls::drain   // FNSPLIT (section 90): x 1.0 by default (exact)
                             * ed->m_soi2l.qdrain;
      }
      const double raw_drain = del_soi2l.avlnlost;   // v5q-ndrain (n_leach_fix 1 split only)

      if(ed->m_sois.liq[0]>0) { // N loss with surface runoff water
        del_soi2l.avlnlost += tmp_sois.avln[0] / ed->m_sois.liq[0]
                              * bgcpar.fnloss * fnls::over * ed->m_soi2l.qover;   // FNSPLIT (section 90): x 1.0 by default (exact)
      }
      const double raw_over = del_soi2l.avlnlost - raw_drain;

      if( del_soi2l.avlnlost > totdzavln - totnextract
          + totnetnmin + bd->m_a2soi.avlninput) {
        del_soi2l.avlnlost = totdzavln - totnextract
                             + totnetnmin + bd->m_a2soi.avlninput;
      }

      if (del_soi2l.avlnlost < 0) {
        del_soi2l.avlnlost = 0.0;
        double nminadj = del_soi2l.avlnlost +
                         totnextract - bd->m_a2soi.avlninput - totdzavln;

        // Rescale net N mineralization to close the inorganic N budget.
        // Skip it when total net mineralization is zero (nothing to scale;
        // dividing would give Inf, and 0*Inf = NaN) or the factor is not
        // finite, otherwise NaN propagates into the N pools.
        // Fix G3 (v5n, n_netnmin_rescale_guard): see Soil_Bgc.h; guard 0 = legacy.
        if (resc::mode == 0) {   // RESC: mode 1 skips the column-wide rescale
          dg_nscale = rescaleNetNmin(del_soi2soi.netnmin, cd->m_soil.numsl, nminadj,
                                     totnetnmin, n_netnmin_rescale_guard);
        }
      }
      if (n_leach_fix == 1) {   // v5q-ndrain: split the booked (capped) loss into drain / overland parts
        const double raw = raw_drain + raw_over;
        leach_over = (raw > 0.0) ? raw_over * (del_soi2l.avlnlost / raw) : 0.0;
        leach_drain = del_soi2l.avlnlost - leach_over;
      }
    } else { // End (this->avlnflg == 1)
      // N budget estimation of inorganic N loss
      del_soi2l.avlnlost = bd->m_a2soi.avlninput -
                           totnextract + totnetnmin;
      if (n_leach_fix == 1) { leach_drain = del_soi2l.avlnlost; leach_over = 0.0; }   // v5q-ndrain
    }

    if (winn::mode != 0) {   // WINTERN (section 83): frozen-part net N joins the layer netnmin after the budget check/rescale
      for (int i = 0; i < cd->m_soil.numsl; i++) { del_soi2soi.netnmin[i] += winn_fz[i]; }
    }

    if ( !this->baseline ) {
      del_soi2l.orgnlost = 0.0; // Dynamic Organic N lost - not yet done.
                                // this is the portal for future development.
    } else {
      // note: this will re-estimate the fire-emission re-deposition
      del_a2soi.orgninput = 0.;
      del_soi2l.orgnlost = 0.;
      double tsomcsum=bd->m_soid.rawcsum+bd->m_soid.somasum
                      +bd->m_soid.somprsum+bd->m_soid.somcrsum;
      double orgneven = tsomcsum/bgcpar.nmincnsoil;

      if ( orgneven >= bd->m_soid.orgnsum) {
        //This forces the C:N ratio in all the soil layers to be
        //equal to the C:N ratio in the parameter file.
        del_a2soi.orgninput += orgneven - bd->m_soid.orgnsum;
      } else {
        del_soi2l.orgnlost  += bd->m_soid.orgnsum - orgneven;
      }
    } // End baseline
    if (n_don_leach == 1) {   // NLOSS: realised DON leaching replaces the (never applied) baseline mismatch
      double don[MAX_SOI_LAY];
      del_soi2l.orgnlost = donLayers(cd->m_soil.numsl, cd->m_soil.z, cd->m_soil.dz, ed->m_sois.liq,
                                     tmp_sois.orgn, ed->m_sois.draindepth, ed->m_soi2l.qdrain,
                                     ed->m_soi2l.qover, n_don_sol, don);
    }
  } // end if (nfeed)
};

void Soil_Bgc::deltastate() {
  /////////////// Carbon pools in soil ///////////////////////////////////
  // (I) soil respiration and C pool internal transformation
  //Yuan: the following is modified, assuming that -
  // 1) Jenkinson et al, 1977, soil science 123: 298 - 305
  //    when C is respired, 1 C will produce:
  //      0.076 microbial biomass C,
  //      0.125 physically-resistant C,
  //      0.0035 chemically-resistant C
  //    and the rest are released as CO2
  //In this code, those fractions can be as inputs
  // the ratio of SOM products per unit of CO2 respired
  double somtoco2 = (double)bgcpar.som2co2;
  // the fraction of SOMA in total SOM product
  double fsoma    = (double)bgcpar.fsoma;
  // the fraction of SOMPR in total SOM product
  double fsompr   = (double)bgcpar.fsompr;
  // the fraction of SOMCR in total SOM product
  double fsomcr   = (double)bgcpar.fsomcr;

  // 2) If soil respiration known, then internal C pool transformation
  //      can be estimated as following
  for(int il=0; il<cd->m_soil.numsl; il++) {
    double rhsum = del_soi2a.rhrawc[il] +
                   del_soi2a.rhsoma[il] +
                   del_soi2a.rhsompr[il] +
                   del_soi2a.rhsomcr[il];

                   // Only calculate these pools for non-moss layers...
                   if (cd->m_soil.type[il] > 0)
    {
      // So note that: root death is the reason for deep SOM increment
      // ch4 processes are only calculated if ch4 is enabled in config file
      del_sois.rawc[il] = ltrflc[il] - del_soi2a.rhrawc[il] * (1.0+somtoco2) - del_soi2soi.ch4_rawc[il];

      del_sois.soma[il] = (rhsum * somtoco2 * fsoma) -
                          del_soi2a.rhsoma[il] * (1.0+somtoco2) - del_soi2soi.ch4_soma[il];

      del_sois.sompr[il] = (rhsum * somtoco2 * fsompr) -
                           del_soi2a.rhsompr[il] * (1.0+somtoco2) - del_soi2soi.ch4_sompr[il];

      del_sois.somcr[il] = rhsum * somtoco2 * fsomcr -
                           del_soi2a.rhsomcr[il] * (1.0+somtoco2) - del_soi2soi.ch4_somcr[il];
    }
  }

  //ground surface wood debris decrement, if any
  del_sois.wdebrisc = d2wdebrisc- del_soi2a.rhwdeb;
  double nsb_s2ddel = 0.0, nsb_d2mdel = 0.0;   // VEGLEAK2 diag (delivered SOM N, this evaluation)
  double del_orgn[MAX_SOI_LAY]= {0.0}; // soil org. N change with SOMC transformation and/or allocation
  if (deep_carbon == 1) {
    deepCarbonTransfer(del_orgn);   // deep-C burial scheme (see Soil_Bgc.h)
  } else {
  //(II) moving/mixing portion of C among layers
  //fibric-C (rawc) will NOT to move between layers
  double s2dfraction = 1.0;
  double mobiletoco2 = (double)bgcpar.fsoma*(double)bgcpar.som2co2;
  double xtopdlthick  = fmin(0.10, cd->m_soil.deepthick);  //Yuan: the max. thickness of deep-C layers, which shallow-C can move into
  double xtopmlthick  = 0.20;                              //Yuan: the max. thickness of mineral-C layers, which deep-C can move into
  double s2dcarbon1 = 0.0;  // read "soil to deep"?
  double s2dcarbon2 = 0.0;
  double s2dorgn    = 0.0;
  double d2mcarbon = 0.0;   // read "deep to mineral"?
  double d2morgn   = 0.0;
  double dlleft    = xtopdlthick;
  double mlleft    = xtopmlthick;
  double dcaddfrac = 0.0;
  double thickadded= 0.0;
  int d2m_donor[MAX_SOI_LAY] = {0};   // v5q-d2m-gate (gate 1/2): donor layers of step 3)

  for(int il=0; il<cd->m_soil.numsl; il++) {
    // 1) most of resistant-C increment into the fibric-horizon (generated
    //      above) will move down so that fibric horizon will be
    //      coarse-material dominated (active SOM will remain)
    if (cd->m_soil.type[il]<=1) {
      double s2dc_layer = 0.0; // Fix N2 (v5k): this layer's own contribution
      if (del_sois.sompr[il] > 0.) {
        s2dcarbon1 += del_sois.sompr[il]*s2dfraction;   //
        s2dc_layer += del_sois.sompr[il]*s2dfraction;
        del_sois.sompr[il] *= (1.0-s2dfraction); // <<-- NOTE: may set delta sompr to zero?
      }

      if (del_sois.somcr[il] > 0.) {
        s2dcarbon2 += del_sois.somcr[il]*s2dfraction;   //
        s2dc_layer += del_sois.somcr[il]*s2dfraction;
        del_sois.somcr[il] *= (1.0-s2dfraction);
      }

      if (this->nfeed == 1) {  // move orgn with SOMC as well
        double totsomc = tmp_sois.rawc[il] + tmp_sois.soma[il]
                         + tmp_sois.sompr[il] + tmp_sois.somcr[il];
        // Fix N2 (v5k) (c): legacy uses the cumulative C moved from all layers so far
        // Refs (N2): no published source; code bug in Soil_Bgc::deltastate (upstream 419a4eb3, fix commit 20b2723e); restores N mass conservation (N moves with C).
        double s2dc_n = (n_som_move_fix == 1) ? s2dc_layer : (s2dcarbon1 + s2dcarbon2);

        if (totsomc > s2dc_n) {
          del_orgn[il] = - s2dc_n / totsomc
                          * tmp_sois.orgn[il]; //assuming C/N same for all
                                               //  SOM components
        } else {
          del_orgn[il] = 0.0;
        }

        s2dorgn += (-del_orgn[il]); //note: del_orgn[il] above is not positive
      }

      // In case there is no existing deep humific layer
      if (il<(cd->m_soil.numsl-1) && cd->m_soil.type[il+1]>2) {
        // NOTE:
        // Should this been 'cd->m_soil.type[il+1] > 1'??
        // Also, not sure how this is supposed to work, since we are w/in the
        // fibric layer check - not sure how this code will ever execute...

        del_sois.sompr[il] += s2dcarbon1; // Let the humified SOM C staying
                                          // in the last fibrous layer,
        del_sois.somcr[il] += s2dcarbon2; // Which later on, if greater than a
                                          // min. value, will form a new
                                          // humic layer

        if (this->nfeed == 1) {
          del_orgn[il] += s2dorgn;
          if (nsb_on) { nsb_s2ddel += s2dorgn; }   // VEGLEAK2 diag
        }
      }

    // end soil type 0 or 1
    } else if (cd->m_soil.type[il]==2 && dlleft>0) {
      // Humic layers...
      // 2) s2dcarbon from above will move into the 'xtopdlthick';
      thickadded = fmin(cd->m_soil.dz[il], dlleft);
      dcaddfrac = thickadded / xtopdlthick;
      dlleft -= thickadded;
      del_sois.sompr[il] += dcaddfrac * s2dcarbon1;
      del_sois.somcr[il] += dcaddfrac * s2dcarbon2;

      if (this->nfeed == 1) {
        // Fix N2 (v5k) (b): thickness share, as for C
        del_orgn[il] += (n_som_move_fix == 1) ? dcaddfrac * s2dorgn : s2dorgn;
        if (nsb_on) { nsb_s2ddel += (n_som_move_fix == 1) ? dcaddfrac * s2dorgn : s2dorgn; }   // VEGLEAK2 diag
      }

      // 3) meanwhile, the most mobilable portion of increment in
      //    deep-C layers will move down
      //    Here,
      //    (1) the mobilable portion is assumed to equal the SOMA
      //        production ONLY in value
      //    if any suggestion on this fraction (i.e., mobiletoco2) from
      //    field work, it should be modified;
      //
      //    (2) the mobilable portion is assumed to be related to
      //        decomposition activity, rather than directly to the
      //        substrate itself, because theorectically this mobile SOM C
      //        should be related to microbial activity
      double rhsum = del_soi2a.rhrawc[il] + del_soi2a.rhsoma[il]
                     + del_soi2a.rhsompr[il] + del_soi2a.rhsomcr[il];

      if (d2m_transfer_gate != 0) {
        d2m_donor[il] = 1;   // v5q-d2m-gate: gate 1 transfers after the loop, gate 2 none (Soil_Bgc.h)
      } else if (rhsum > 0.0) {
        double totmobile = rhsum*mobiletoco2;
        d2mcarbon += totmobile;
        del_sois.rawc[il]  -= del_soi2a.rhrawc[il]*mobiletoco2;
        del_sois.soma[il]  -= del_soi2a.rhsoma[il]*mobiletoco2;
        del_sois.sompr[il] -= del_soi2a.rhsompr[il]*mobiletoco2;
        del_sois.somcr[il] -= del_soi2a.rhsomcr[il]*mobiletoco2;

        if (this->nfeed == 1) {
          double totsomc = tmp_sois.rawc[il] + tmp_sois.soma[il]
                           + tmp_sois.sompr[il] + tmp_sois.somcr[il];

          if (n_som_move_fix == 1) {
            // Fix N2 (v5k) (a): export accumulates; the N received from above is kept
            double dn = (totsomc > totmobile) ? totmobile/totsomc*tmp_sois.orgn[il] : 0.0;
            del_orgn[il] -= dn;
            d2morgn += dn;
          } else {
          if (totsomc > totmobile) {
            del_orgn [il] = - totmobile/totsomc*tmp_sois.orgn[il]; //assuming C/N same for all SOM components
          } else {
            del_orgn[il] = 0.0;
          }

          d2morgn += (-del_orgn[il]); //note: del_orgn[il] above is not positive
          }
        }
      }

    // end soil type 2 and 'dlleft>0'
    } else if (cd->m_soil.type[il]==3 && d2m_transfer_gate == 0) { // mineral layers... (legacy path only)
      // 4) d2mcarbon from above will move into the 'xtopmlthick';
      thickadded = fmin(cd->m_soil.dz[il], mlleft);
      dcaddfrac = thickadded/xtopmlthick;
      mlleft -= thickadded;
      double tsom = tmp_sois.soma[il] + tmp_sois.sompr[il] + tmp_sois.somcr[il];

      if (tsom > 0.0) {
        del_sois.soma[il]+= dcaddfrac*d2mcarbon*(tmp_sois.soma[il]/tsom);
        del_sois.sompr[il]+= dcaddfrac*d2mcarbon*(tmp_sois.sompr[il]/tsom);
        del_sois.somcr[il]+= dcaddfrac*d2mcarbon*(tmp_sois.somcr[il]/tsom);
      } else {
        del_sois.soma[il]+= dcaddfrac*d2mcarbon*fsoma;
        del_sois.sompr[il]+= dcaddfrac*d2mcarbon*fsompr;
        del_sois.somcr[il]+= dcaddfrac*d2mcarbon*fsomcr;
      }

      if (this->nfeed == 1) {
        del_orgn[il] = d2morgn * dcaddfrac;
        if (nsb_on) { nsb_d2mdel += d2morgn * dcaddfrac; }   // VEGLEAK2 diag
      }

      if (mlleft<=0.0) {
        break;
      }
    } // end soil type 3
  }

  // v5q-d2m-gate (d2m_transfer_gate 1): deep->mineral transfer only into thawed receiver
  // thickness (see Soil_Bgc.h). Donor C and N leave together (N at the donor C:N) or not at all;
  // receivers get C (legacy pool split) and N (+=) by eligible-thickness weight (sum 1).
  // Refs: Koven et al. 2009, doi:10.1029/2009GL040150 (no advective SOM transport in
  //   permafrost); Koven et al. 2013, doi:10.5194/bg-10-7109-2013 and Lawrence et al. 2019 (CLM5),
  //   doi:10.1029/2018MS001583: vertical SOM transport only within the active layer, gated on
  //   max(altmax, altmax_lastyear), none where ALT = 0 (CTSM SoilBiogeochemLittVertTransp code).
  //   The f-scaling of the dvmdostem transfer and the restart variable: no published source.
  if (d2m_transfer_gate == 1 || d2m_transfer_gate == 3) {   // S98: gate 3 uses the gate-1 receivers, full donor amount
    double w[MAX_SOI_LAY];
    const double zgate = d2mGateDepth(ed->y_soid.ald, cd->d2m_ald_prevyr);
    const double f = d2mGateReceivers(cd->m_soil.numsl, cd->m_soil.type, cd->m_soil.z,
                                      cd->m_soil.dz, xtopmlthick, zgate, w);
    const double fd = frzrh::donorFactor(d2m_transfer_gate, f);   // S98 GATE3
    double mc = 0.0, mn = 0.0;
    if (f > 0.0) {
      for (int il = 0; il < cd->m_soil.numsl; il++) {
        if (!d2m_donor[il]) { continue; }
        const double rhsum = del_soi2a.rhrawc[il] + del_soi2a.rhsoma[il]
                             + del_soi2a.rhsompr[il] + del_soi2a.rhsomcr[il];
        if (!(rhsum > 0.0)) { continue; }
        const double totmobile = fd*rhsum*mobiletoco2;
        const double totsomc = tmp_sois.rawc[il] + tmp_sois.soma[il]
                               + tmp_sois.sompr[il] + tmp_sois.somcr[il];
        if (!(totsomc > totmobile)) { continue; }   // C and N together or nothing
        const double cr = fd*del_soi2a.rhrawc[il]*mobiletoco2, ca = fd*del_soi2a.rhsoma[il]*mobiletoco2;
        const double cp = fd*del_soi2a.rhsompr[il]*mobiletoco2, cc = fd*del_soi2a.rhsomcr[il]*mobiletoco2;
        del_sois.rawc[il] -= cr; del_sois.soma[il] -= ca;
        del_sois.sompr[il] -= cp; del_sois.somcr[il] -= cc;
        mc += cr + ca + cp + cc;
        if (this->nfeed == 1) {
          const double dn = totmobile/totsomc*tmp_sois.orgn[il];
          del_orgn[il] -= dn;
          mn += dn;
        }
      }
      for (int il = 0; il < cd->m_soil.numsl; il++) {
        if (!(w[il] > 0.0)) { continue; }
        const double add = w[il]*mc;
        const double tsom = tmp_sois.soma[il] + tmp_sois.sompr[il] + tmp_sois.somcr[il];
        if (tsom > 0.0) {
          del_sois.soma[il]  += add*(tmp_sois.soma[il]/tsom);
          del_sois.sompr[il] += add*(tmp_sois.sompr[il]/tsom);
          del_sois.somcr[il] += add*(tmp_sois.somcr[il]/tsom);
        } else {
          del_sois.soma[il]  += add*fsoma;
          del_sois.sompr[il] += add*fsompr;
          del_sois.somcr[il] += add*fsomcr;
        }
        if (this->nfeed == 1) {
          if (nsb_on) { nsb_d2mdel += w[il]*mn; }   // VEGLEAK2 diag
          del_orgn[il] += w[il]*mn;   // += (legacy path assigns)
        }
      }
    }
    d2m_moved_c = mc; d2m_moved_n = mn; d2m_f = f;
  }
  if (nsb_on) {   // VEGLEAK2 diag: vertical SOM N transport of this evaluation (sum is 0 if it conserves)
    nsb_tr_cur = 0.0;
    for (int il = 0; il < MAX_SOI_LAY; il++) { nsb_trl_cur[il] = (il < cd->m_soil.numsl) ? del_orgn[il] : 0.0; nsb_tr_cur += nsb_trl_cur[il]; }
    nsb_s2d_cur = s2dorgn; nsb_s2ddel_cur = nsb_s2ddel; nsb_d2m_cur = d2morgn; nsb_d2mdel_cur = nsb_d2mdel;
    nsb_dl_cur = dlleft; nsb_ml_cur = mlleft; nsb_xd_cur = xtopdlthick;
  }
  } // end deep_carbon == 0 (legacy burial path)

  /////////////// Nitrogen pools in soil ///////////////////////////////////
  if (this->nfeed == 1) {
    double leach_nd[MAX_SOI_LAY] = {0.0};   // v5q-ndrain (n_leach_fix 1 only)
    double don_nd[MAX_SOI_LAY] = {0.0};     // NLOSS (n_don_leach 1 only)
    if (n_don_leach == 1) {
      donLayers(cd->m_soil.numsl, cd->m_soil.z, cd->m_soil.dz, ed->m_sois.liq, tmp_sois.orgn,
                ed->m_sois.draindepth, ed->m_soi2l.qdrain, ed->m_soi2l.qover, n_don_sol, don_nd);
    }
    if (n_leach_fix == 1) {
      leachLayers(cd->m_soil.numsl, cd->m_soil.z, cd->m_soil.dz, ed->m_sois.liq, tmp_sois.avln,
                  ed->m_sois.draindepth, leach_drain, leach_over, leach_nd);
    }
    double perc_d[MAX_SOI_LAY] = {0.0};   // AVLNPERC (section 90, T1): AVLN advection with infiltration water (see include/AvlnPerc.h)
    double perc_f[MAX_SOI_LAY] = {0.0};   // SINKBUD (section 94): T1 outflow per layer (only filled with n_sink_budget 1)
    if (avlnperc::mode == 1) {
      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);
      bool unf[MAX_SOI_LAY]; double zt[MAX_SOI_LAY], pf[MAX_SOI_LAY];
      for (int i = 0; i < nsl; i++) { unf[i] = (ed->m_sois.ts[i] > 0.0) || (thawfrac_decomp == 1 && tfd_thawshare[i] > 0.0); zt[i] = cd->m_soil.z[i]; }
      avlnperc::fluxes(nsl, tmp_sois.avln, ed->m_sois.liq, unf, zt, ed->m_soi2l.qinfl, ed->m_soi2l.qover, avlnperc::r, avlnperc::maxdepth, pf);
      avlnperc::layerDelta(nsl, pf, perc_d);
      if (sinkbud::mode >= 1) { for (int i = 0; i < nsl; i++) { perc_f[i] = pf[i]; } }   // SINKBUD (section 94; mode 2 section 97)
    }
    double sb_phi[MAX_SOI_LAY] = {0.0}, sb_rx[MAX_SOI_LAY] = {0.0}, sb_d2[MAX_SOI_LAY] = {0.0};   // SINKBUD (section 94, see include/SinkBudget.h)
    if (sbdiag::on) { sbdiag::zero_cur(); }   // SBDIAG (section 96, output only)
    if (sinkbud::mode >= 1) {   // SINKBUD2 (section 97): mode 2 uses the same budget
      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);
      bool inp[MAX_SOI_LAY] = {false};
      if (avlnpool::mode == 1) {   // same pool membership as deltan (AvlnPool.h poolMask, same inputs)
        bool unf[MAX_SOI_LAY]; double zt[MAX_SOI_LAY];
        for (int i = 0; i < nsl; i++) { unf[i] = (ed->m_sois.ts[i] > 0.0) || (thawfrac_decomp == 1 && tfd_thawshare[i] > 0.0); zt[i] = cd->m_soil.z[i]; }
        avlnpool::poolMask(nsl, cd->m_soil.type, unf, zt, avlnpool::maxdepth, inp);
      }
      double sb_a[MAX_SOI_LAY];
      for (int i = 0; i < nsl; i++) {
        sb_a[i] = tmp_sois.avln[i];
        if (bd->m_v2soi.rtlfalfrac[i] > 0. || n_rootless_fix == 2) {   // the layers where the loop below takes the extraction from AVLN
          sb_rx[i] = nxLimiterOn() ? limitedExtraction(rtnextract[i], tmp_sois.avln[i], n_extract_tau) : rtnextract[i];
        }
        if (inp[i] && i < avlnpool::NX) { const double v = del_soi2soi.netnmin[i] + avlnpool::xfer[i]; if (v < 0.0) { sb_d2[i] = -v; } }
      }
      sinkbud::budget(nsl, sb_a, sb_rx, sb_d2, perc_f, sb_phi, sinkbud2::tauFor(n_extract_tau));   // perc_f scaled in place; SINKBUD2: sink_budget_tau if set
      if (avlnperc::mode == 1) { avlnperc::layerDelta(nsl, perc_f, perc_d); }   // scaled T1 transfer (still sums to 0)
    }
    double nsb_nin = 0.0, nsb_ndr = 0.0;   // VEGLEAK2 diag
    for(int il = 0; il<cd->m_soil.numsl; il++) {
      // organic N pools
      //del_orgn[il] is from above SOM C mixing and moving
      del_sois.orgn[il] = ltrfln[il] - del_soi2soi.netnmin[il] + del_orgn[il];

      if (il==0) { //put the deposited orgn (here, mainly fire emitted
                   //  or budget estimation) into the first soil layer
        del_sois.orgn[il] += bd->m_a2soi.orgninput;
      }
      if (n_org_uptake == 1) { del_sois.orgn[il] -= rtnextract_org[il]; }   // NORG: organic N uptake
      if (n_don_leach == 1) { del_sois.orgn[il] -= don_nd[il]; }   // NLOSS: DON leaching

//      double dondrain = 0.0; // dissolved organic N drainage??
//
//      if (totdzliq > 0.01) {
//        if((cd->m_soil.z[il]+cd->m_soil.dz[il]) <= ed->m_sois.draindepth) { //note: z is at the top of a layer
//          dondrain = del_soi2l.orgnlost
//                     * (ed->m_sois.liq[il]/totdzliq);
//        } else {
//          if (cd->m_soil.z[il]<ed->m_sois.draindepth) { // note: z is at the top of a layer
//            double fdz = (ed->m_sois.draindepth - cd->m_soil.z[il]) / cd->m_soil.dz[il];
//            dondrain = del_soi2l.orgnlost * (ed->m_sois.liq[il]/totdzliq) * fdz;
//          }
//        }
//      }
//
//      del_sois.orgn[il] -= dondrain; // <==== When orgn ends up negative, the
//                                     // Integrator has a hard time converging!
//
//      // If del_sosi.orgn is a "pool" variable and not a "change in pool"
//      // variable, then it might be appropriate to force the values to zero:
//      // with something like this:
//      //if (del_sois.orgn[il] < 0) { del_sois.orgn[il] = 0.0; }

      // Inorganic N pools
      double ninput = 0.;

      if (il == tk_ninput_layer) {   // 0 (legacy) unless an RTS regrow moved it
        ninput = bd->m_a2soi.avlninput;
      }

      //Note: the internal N transport not estimated, but assuming that all
      //        N leaching loss are from all above-drainage zone upon liq
      //         water fraction
      //  This is not good for daily N process, but shall be reasonble
      //    for longer intervals, e.g. monthly
      double ndrain = 0.;

      if (n_leach_fix == 1) {   // v5q-ndrain: remove exactly the booked avlnlost (see Soil_Bgc.h)
        ndrain = leach_nd[il];
      } else if (totdzliq>0.01) {
        if((cd->m_soil.z[il]+cd->m_soil.dz[il]) <= ed->m_sois.draindepth) { //note: z is at the top of a layer
          ndrain = del_soi2l.avlnlost
                   *(ed->m_sois.liq[il]/totdzliq*ed->m_soi2l.qdrain);
        } else {
          if (cd->m_soil.z[il]<ed->m_sois.draindepth) { // note: z is at the top of a layer
            double fdz = (ed->m_sois.draindepth - cd->m_soil.z[il])
                         /cd->m_soil.dz[il];
            ndrain = del_soi2l.avlnlost
                     *(ed->m_sois.liq[il]/totdzliq*ed->m_soi2l.qdrain)*fdz;
          }
        }
      }
      if (nxLimiterOn() && (bd->m_v2soi.rtlfalfrac[il] > 0. || n_rootless_fix == 2)) {
        // Fix G1 (v5n): AVLN supplies r*min(1, AVLN/(tau*r)), ORGN the rest.
        // Refs (G1): see Soil_Bgc.h (n_extract_limiter).
        const double rx = limitedExtraction(rtnextract[il], tmp_sois.avln[il], n_extract_tau);
        del_sois.avln[il] = ninput + del_soi2soi.netnmin[il] - ndrain - rx;
        del_sois.orgn[il] -= rtnextract[il] - rx;
      } else if(bd->m_v2soi.rtlfalfrac[il] > 0.){
        del_sois.avln[il] = ninput + del_soi2soi.netnmin[il]
                            - ndrain - rtnextract[il];
      // Refs (N1): no published source; code bug in Soil_Bgc::deltastate (upstream 419a4eb3, fix commit 29d72af8); restores N mass conservation.
      } else if (n_rootless_fix == 2) { // Fix N1 (v5k): mineralised N -> AVLN, no roots
        del_sois.avln[il] = ninput + del_soi2soi.netnmin[il] - ndrain - rtnextract[il];
      } else {
        if (n_rootless_fix == 1) { // Fix N1 (v5k): no mineralisation -> N stays organic
          del_sois.orgn[il] += del_soi2soi.netnmin[il];
        }
        del_sois.avln[il] = 0;
        del_soi2soi.netnmin[il] = 0.0;
      }
      if (avlnperc::mode == 1 && perc_d[il] != 0.0) { del_sois.avln[il] += perc_d[il]; }   // AVLNPERC (section 90, T1): between-layer transfer (sums to 0)
      if (avlnpool::mode == 1 && il < avlnpool::NX && avlnpool::xfer[il] != 0.0) { del_sois.avln[il] += avlnpool::xfer[il]; }   // AVLNPOOL (section 90, T2): within-pool AVLN draw (sums to 0)
      if (sinkbud::mode == 2 && il < MAX_SOI_LAY) {   // SINKBUD2 (section 97, option a): unpaid extraction stays in AVLN (vegetation cut after the soil step), unpaid T2 draw reduces immobilisation (capped)
        const double brx = sinkbud2::backRx(sb_phi[il], sb_rx[il]);
        const double bd2 = sinkbud2::backD2(sb_phi[il], sb_d2[il], del_soi2soi.netnmin[il]);
        if (brx != 0.0 || bd2 != 0.0) { del_sois.avln[il] += brx + bd2; del_sois.orgn[il] -= bd2; }
        sbdiag::cur[0][il] = brx; sbdiag::cur[1][il] = bd2;   // integrated by the SBDIAG hooks (sbdiag::on >= 1 with mode 2)
      }
      if (sinkbud::mode == 1 && il < MAX_SOI_LAY) {   // SINKBUD (section 94): unpaid extraction + T2 draw stay in AVLN, taken from ORGN of the layer
        const double back = sinkbud::payback(sb_phi[il], sb_rx[il], sb_d2[il]);
        if (sbdiag::on && sb_phi[il] < 1.0) { sbdiag::cur[0][il] = (1.0 - sb_phi[il]) * sb_rx[il]; sbdiag::cur[1][il] = (1.0 - sb_phi[il]) * sb_d2[il]; }   // SBDIAG (section 96)
        if (back != 0.0) { del_sois.avln[il] += back; del_sois.orgn[il] -= back; }
      }
      if (nsb_on) { nsb_nin += ninput; nsb_ndr += ndrain; }   // VEGLEAK2 diag
    } // end of soil layer loop

    // wood debris
    if (tmp_sois.wdebrisc > 0.) {
      del_sois.wdebrisn = d2wdebrisn;
      del_sois.wdebrisn -=del_soi2a.rhwdeb*tmp_sois.wdebrisn/tmp_sois.wdebrisc;
      if (dwd_n_leak_fix == 1) {   // N released with the DWD respiration -> top-layer ORGN (see ModelData.h)
        del_sois.orgn[0] += del_soi2a.rhwdeb*tmp_sois.wdebrisn/tmp_sois.wdebrisc;
      }
    }
    if (nsb_on) {   // VEGLEAK2 diag: N derivative imbalance of this evaluation
      const int nsl = std::min(cd->m_soil.numsl, (int)MAX_SOI_LAY);
      double sd = (tmp_sois.wdebrisc > 0.) ? del_sois.wdebrisn : 0.0, ltr = 0.0, rtx = 0.0, rtxo = 0.0;
      for (int il = 0; il < nsl; il++) { sd += del_sois.orgn[il] + del_sois.avln[il]; ltr += ltrfln[il]; rtx += rtnextract[il];
        if (n_org_uptake == 1) { rtxo += rtnextract_org[il]; } }
      const double wdin = (tmp_sois.wdebrisc > 0.) ? d2wdebrisn : 0.0;
      const double imb = sd - (ltr + bd->m_a2soi.orgninput + nsb_nin - nsb_ndr - rtx - rtxo + wdin);
      if (nsb_ev == 0) {
        nsb_imb0 = imb; nsb_tr0 = nsb_tr_cur; nsb_s2d0 = nsb_s2d_cur; nsb_s2ddel0 = nsb_s2ddel_cur; nsb_d2m0 = nsb_d2m_cur;
        nsb_d2mdel0 = nsb_d2mdel_cur; nsb_dlleft0 = nsb_dl_cur; nsb_mlleft0 = nsb_ml_cur; nsb_xtopdl0 = nsb_xd_cur;
        nsb_ltr0 = ltr; nsb_rtx0 = rtx; nsb_rtxo0 = rtxo; nsb_nin0 = nsb_nin; nsb_ndr0 = nsb_ndr; nsb_wdin0 = wdin;
        nsb_dwd0 = (tmp_sois.wdebrisc > 0.) ? del_sois.wdebrisn : 0.0;
        for (int il = 0; il < MAX_SOI_LAY; il++) { nsb_trl0[il] = nsb_trl_cur[il];
          nsb_dorgn0[il] = (il < nsl) ? del_sois.orgn[il] : 0.0; nsb_davln0[il] = (il < nsl) ? del_sois.avln[il] : 0.0; }
      }
      ++nsb_ev; nsb_imbsum += imb; nsb_trsum += nsb_tr_cur; if (fabs(imb) > fabs(nsb_imbmax)) { nsb_imbmax = imb; }
    }
  } // end of 'if (this->nfeed == 1)'
};

double Soil_Bgc::getRhmoist(const double &vsm, const double &moistmin,
                            const double &moistmax, const double &moistopt) {
  double rhmoist;
  //set moistlim always 1
  rhmoist = (vsm - moistmin) * (vsm - moistmax);
  rhmoist /= rhmoist - (vsm-moistopt)*(vsm-moistopt);

  if ( rhmoist < 0.0 ) {
    rhmoist = 0.0;
  }

  return rhmoist;
};

double Soil_Bgc::getRhq10(const double & tsoil) {
  double rhq10;
  rhq10 =  pow( (double)bgcpar.rhq10, tsoil/10.0);
  return rhq10;
};

double Soil_Bgc::getQ10(const double & q10_param, const double & tsoil) {
  double Q10;
  Q10 = pow(q10_param, tsoil/10.0);
  return Q10;
};

double Soil_Bgc::getNimmob(const double & soilh2o, const double & soilorgc,
                           const double & soilorgn, const double & availn,
                           const double & ksoil, const double kn2) {
  double nimmob     = 0.0;
  double tempnimmob = 0.0;
  double tempkn2    = kn2;

  //what if put && availn>0 here
  if(soilorgc>0.0 && soilorgn>0.0 && soilh2o>0 && availn>0) {
    nimmob = (availn * ksoil) / soilh2o;
    tempnimmob = nimmob;
    nimmob /= (tempkn2 + nimmob);
  }

  return nimmob;
};

double Soil_Bgc::getNetmin(const double & nimmob, const double & soilorgc,
                           const double & soilorgn, const double & rh,
                           const double & tcnsoil,
                           const double & decay, const double & nup, 
			   const double & soilts) {
  double nmin = 0.0;
  if ( soilts > 0.0 ) {

    if ( soilorgc > 0.0 && soilorgn > 0.0 ) {
      nmin   = ((soilorgn / soilorgc) - (nup * nimmob * decay)) * rh;

      if ( nmin >= 0.0 ) {
        nmin *= (soilorgn/soilorgc) * tcnsoil;
      } else {
        nmin *= (soilorgc/soilorgn) / tcnsoil;
      }
    }
  }
  return nmin;
};

void Soil_Bgc::updateKdyrly4all() {
  double kdrawc  = calpar.kdcrawc;
  double kdsoma  = calpar.kdcsoma;
  double kdsompr = calpar.kdcsompr;
  double kdsomcr = calpar.kdcsomcr;

  for(int il=0; il<cd->m_soil.numsl; il++) {
    //adjust SOM component respiration rate (kdc) due to 
    //  litterfall C/N ratio changing
    if (this->nfeed == 1) {
      double ltrfalcn = 0.;
      deque <double> ltrfcnque = bd->prvltrfcnque[il];
      int numrec = ltrfcnque.size();

      for (int i=0; i<numrec; i++) {
        ltrfalcn += ltrfcnque[i]/numrec;
      }

      if (ltrfalcn > 0.0) {
        kdrawc  = getKdyrly(ltrfalcn, bgcpar.lcclnc, calpar.kdcrawc);
        kdsoma  = getKdyrly(ltrfalcn, bgcpar.lcclnc, calpar.kdcsoma);
        kdsompr = getKdyrly(ltrfalcn, bgcpar.lcclnc, calpar.kdcsompr);
        kdsomcr = getKdyrly(ltrfalcn, bgcpar.lcclnc, calpar.kdcsomcr);
      } else {
        kdrawc  = calpar.kdcrawc;
        kdsoma  = calpar.kdcsoma;
        kdsompr = calpar.kdcsompr;
        kdsomcr = calpar.kdcsomcr;
      }
    }

    bgcpar.kdrawc[il]  = kdrawc;
    bgcpar.kdsoma[il]  = kdsoma;
    bgcpar.kdsompr[il] = kdsompr;
    bgcpar.kdsomcr[il] = kdsomcr;

    if (cd->m_soil.type[il] == 0) { //moss
      bgcpar.kdrawc_ch4[il] = 0.0;
      bgcpar.kdsoma_ch4[il] = 0.0;
      bgcpar.kdsompr_ch4[il] = 0.0;
      bgcpar.kdsomcr_ch4[il] = 0.0;
    }
    else{
      bgcpar.kdrawc_ch4[il] = calpar.kdcrawc_ch4;
      bgcpar.kdsoma_ch4[il] = calpar.kdcsoma_ch4;
      bgcpar.kdsompr_ch4[il] = calpar.kdcsompr_ch4;
      bgcpar.kdsomcr_ch4[il] = calpar.kdcsomcr_ch4;
    }

  }
};

double Soil_Bgc::getKdyrly(double & yrltrcn, const double lcclnc,
                           const double & kdc) {
  double kd = kdc;
  kd = kdc * pow( (yrltrcn),-0.784 ) / pow( lcclnc,-0.784 );
  return kd;
};

double Soil_Bgc::getKnsoilmoist(const double & vsm) {
  double ksoil = 0.;

  if (vsm > 0.) {
    ksoil = pow(vsm, 3.0);
  }

  return ksoil;
};

void Soil_Bgc::setGround(Ground* groundp) {
  ground = groundp;
};

void Soil_Bgc::setCohortLookup(CohortLookup* chtlup) {
  chtlu = chtlup;
};

void Soil_Bgc::setCohortData(CohortData* cdp) {
  cd = cdp;
};

void Soil_Bgc::setEnvData(EnvData* edp) {
  ed = edp;
};

void Soil_Bgc::setBgcData(BgcData* bdp) {
  bd = bdp;
};

void Soil_Bgc::setFirData(FirData* fdp) {
  fd = fdp;
};

void Soil_Bgc::set_nfeed(int value) {
  BOOST_LOG_SEV(glg, info) << "Setting Soil_Bgc.nfeed to " << value;
  this->nfeed = value;
}

int Soil_Bgc::get_nfeed() {
  return this->nfeed;
}

void Soil_Bgc::set_avlnflg(int value) {
  BOOST_LOG_SEV(glg, info) << "Setting Soil_Bgc.avlnflg to " << value;
  this->avlnflg = value;
}

int Soil_Bgc::get_avlnflg() {
  return this->avlnflg;
}

void Soil_Bgc::set_baseline(int value) {
  BOOST_LOG_SEV(glg, info) << "Setting Soil_Bgc.baseline to " << value;
  this->baseline = value;
}

int Soil_Bgc::get_baseline() {
  return this->baseline;
}



// v5q-thawfrac-decomp (thawfrac_decomp 1), see Soil_Bgc.h.
// Refs: Koven et al. 2013, doi:10.5194/bg-10-7109-2013; Lawrence et al. 2019 (CLM5),
//   doi:10.1029/2018MS001583 (vertically resolved decomposition, frozen-soil limitation);
//   Yi et al. 2009, doi:10.1029/2008JG000841 (freeze/thaw fronts -> layer frozen fraction).
//   The linear thawed-fraction blend: no published source.
double Soil_Bgc::thawFraction(const double frozenfrac, const double ts) {
  if (!std::isfinite(frozenfrac) || frozenfrac < -0.5 || frozenfrac > 1.5) {
    return (ts < 0.0) ? 0.0 : 1.0;   // missing: legacy indicator
  }
  return 1.0 - fmin(1.0, fmax(0.0, frozenfrac));
}

// v5q-thawfrac-lmoist (thawfrac_moist_mode), see Soil_Bgc.h.
// Refs: Koven et al. 2013, doi:10.5194/bg-10-7109-2013; Lawrence et al. 2019 (CLM5),
//   doi:10.1029/2018MS001583; Yi et al. 2009, doi:10.1029/2008JG000841. The mode choice: no
//   published source.
double Soil_Bgc::thawedPartSws(const double sws, const double fthaw, const int mode) {
  if (mode == 1) { return sws; }                                  // layer-mean moisture
  return (fthaw < 1.0) ? fmin(1.0, sws / fthaw) : sws;            // liquid held in the unfrozen part
}

// NIMMOB_THAWSHARE (section 71), see Soil_Bgc.h. Refs: as thawfrac_decomp (Koven et al. 2013, doi:10.5194/bg-10-7109-2013).
double Soil_Bgc::nimmobKsoil(const double knmoist_legacy, const double sws, const double fthaw, const int mode, const int moist_mode) {
  if (mode != 1 || !(fthaw > 0.0 && fthaw < 1.0)) { return knmoist_legacy; }
  const double s = thawedPartSws(sws, fthaw, moist_mode);
  return (s > 0.) ? pow(s, 3.0) : 0.;   // as getKnsoilmoist
}

double Soil_Bgc::nimmobScale(const double thawshare, const int mode) {
  return (mode == 2) ? thawshare : 1.0;
}

double Soil_Bgc::thawfracModifier(const double fthaw, const double ts, const double sws,
                                  double & thawshare) {
  return thawfracModifier(fthaw, ts, sws, thawshare, 0.0, 0.0);
}

double Soil_Bgc::thawfracModifier(const double fthaw, const double ts, const double sws,
                                  double & thawshare, const double w_al, const double efr_al) {
  const double f = fmin(1.0, fmax(0.0, fthaw));
  double eth = 0.0;
  if (f > 0.0) {
    const double sws_th = thawedPartSws(sws, f, thawfrac_moist_mode);   // mode 0: sws/f, 1: layer mean
    eth = getRhmoist(sws_th, bgcpar.moistmin, bgcpar.moistmax, bgcpar.moistopt)
          * getRhq10(fmax(ts, 0.0));
  }
  double efr = bgcpar.rhmoistfrozen * getRhq10(fmin(ts, 0.0));
  if (w_al > 0.0) {   // v5q-rh-frozen (rh_frozen_mode 1) only; w_al = 0: legacy expression unchanged
    const double w = fmin(1.0, w_al);
    efr = (1.0 - w) * efr + w * efr_al;
  }
  const double E = f * eth + (1.0 - f) * efr;
  thawshare = (E > 0.0) ? (f * eth) / E : 0.0;
  return E;
}

// v5q-rh-frozen (rh_frozen_mode), see Soil_Bgc.h.
// Refs: Schaefer & Jafarov 2016, doi:10.5194/bg-13-1991-2016 (Eqs. 3-6, Table 1);
//   Romanovsky & Osterkamp 2000, doi:10.1002/1099-1530(200007/09)11:3<219::AID-PPP352>3.0.CO;2-7;
//   Nicolsky et al. 2009, doi:10.1016/j.coldregions.2008.03.003; Kurylyk & Watanabe 2013,
//   doi:10.1016/j.advwatres.2013.07.016 (unfrozen-water power law); active-layer gate as
//   d2m_transfer_gate: Koven et al. 2013, doi:10.5194/bg-10-7109-2013, Lawrence et al. 2019,
//   doi:10.1029/2018MS001583; frozen-soil respiration observed: Mikan et al. 2002,
//   doi:10.1016/S0038-0717(02)00168-2, Natali et al. 2019, doi:10.1038/s41558-019-0592-8.
//   The permafrost-table restriction and the forg = 1 choices: no published source.
// The curve itself lives in SJCurve.cpp (shared with the enthalpy thermal solver,
// thermal_solver = 1); these wrappers keep the Soil_Bgc API. Same arithmetic as before.
double Soil_Bgc::sjPhiPure(const double t, const double b) {
  return sjcurve::phiPure(t, b);
}

double Soil_Bgc::sjLayerPhi(const double t, const double forg, const double fc, const double fsi,
                            const double fsa) {
  return sjcurve::layerPhi(t, forg, fc, fsi, fsa);
}

double Soil_Bgc::sjOrgFraction(const double somc_gm2, const double dz) {
  return sjcurve::orgFraction(somc_gm2, dz);
}

double Soil_Bgc::rhFrozenTableDepth(const double ald_mon, const double ald_yr, const double ald_prevyr) {
  return fmax(d2mGateDepth(ald_yr, ald_prevyr), (ald_mon > 0.0) ? ald_mon : 0.0);   // MISSING -> 0
}

double Soil_Bgc::fracAboveDepth(const double z, const double dz, const double zt) {
  if (!(dz > 0.0)) { return (z < zt) ? 1.0 : 0.0; }
  return fmin(1.0, fmax(0.0, (zt - z) / dz));
}

double Soil_Bgc::totalSaturation(const double sws, const double iwc, const double por) {
  const double s = fmax(0.0, std::isfinite(sws) ? sws : 0.0)
                   + ((por > 0.0 && std::isfinite(iwc)) ? fmax(0.0, iwc) / por : 0.0);
  return fmin(1.0, s);
}

void Soil_Bgc::rhFrozenSetLayers() {
  for (int il = 0; il < MAX_SOI_LAY; il++) {
    rhf_fclay[il] = 0.0; rhf_fsilt[il] = 0.0; rhf_fsand[il] = 0.0; rhf_por[il] = 0.0; rhf_texok[il] = 0;
  }
  if (ground == NULL) { return; }
  int il = 0;
  for (Layer* l = ground->fstsoill; l != NULL && l->isSoil && il < MAX_SOI_LAY; l = l->nextl, il++) {
    if (SoilLayer* sl = dynamic_cast<SoilLayer*>(l)) { rhf_por[il] = sl->poro; }
    if (MineralLayer* ml = dynamic_cast<MineralLayer*>(l)) {
      rhf_fclay[il] = ml->pctclay; rhf_fsilt[il] = ml->pctsilt; rhf_fsand[il] = ml->pctsand;
      rhf_texok[il] = (rhf_fclay[il] + rhf_fsilt[il] + rhf_fsand[il] > 0.0) ? 1 : 0;
    }
  }
}

double Soil_Bgc::rhFrozenEfr(const int il, const double ts) {
  const double t = fmin(ts, 0.0);
  double forg = 1.0;   // moss/peat layers and mineral layers without texture: organic
  if (cd->m_soil.type[il] == 3 && rhf_texok[il] == 1) {
    forg = sjOrgFraction(tmp_sois.rawc[il] + tmp_sois.soma[il] + tmp_sois.sompr[il] + tmp_sois.somcr[il],
                         cd->m_soil.dz[il]);
  }
  const double phi = sjLayerPhi(t, forg, rhf_fclay[il], rhf_fsilt[il], rhf_fsand[il]);
  const double stot = totalSaturation(ed->m_soid.sws[il], ed->m_soid.iwc[il], rhf_por[il]);
  return phi * getRhmoist(stot, bgcpar.moistmin, bgcpar.moistmax, bgcpar.moistopt) * getRhq10(t);
}

// v5p daily_c_split (output only): same factors as Soil_Bgc::deltac.
double Soil_Bgc::ds_rh_weight(double ts, double sws) {
  double rhmoist;
  if (ts < 0.0) {
    rhmoist = bgcpar.rhmoistfrozen;
  } else {
    rhmoist = getRhmoist(sws, bgcpar.moistmin, bgcpar.moistmax, bgcpar.moistopt);
  }
  return dcsplit::clean(rhmoist * getRhq10(ts));
}

// v5q: biological N fixation (bnf_scheme > 0 only), see Bnf.h.
// Refs: Meyerholt et al. 2016, doi:10.5194/bg-13-1491-2016; Cleveland et al. 1999,
//   doi:10.1029/1999GB900014; Thornton et al. 2007, doi:10.1029/2006GB002868.
void Soil_Bgc::bnfBeginMonth(const int m, const bool nfeedon) {
  bnf_soil_month = 0.0;
  bnf_veg_month = 0.0;
  bnf_veg_delivered = 0.0;
  if (bnfp.scheme <= 0 || !nfeedon) { return; }
  double avln = 0.0;
  for (int i = 0; i < cd->m_soil.numsl; i++) { avln += fmax(0.0, bd->m_sois.avln[i]); }
  if (bnfp.to_plant == 1) {   // Phase 2: scheme part to the plants, free-living part to the soil
    bnf::month_parts(bnfp, bnfmem, m, avln, bnf_veg_month, bnf_soil_month);
  } else {
    bnf_soil_month = bnf::month_bnf(bnfp, bnfmem, m, avln);
  }
}

static_assert(bnf::MAX_PFT == NUM_PFT, "bnf::MAX_PFT must equal NUM_PFT");
void Soil_Bgc::bnfRecordPft(const int ip, const double npp) {
  if (bnfp.scheme <= 0) { return; }
  bnfmem.record_pft(ip, npp);
}

void Soil_Bgc::bnfRecordMonth(const int m, const double npp, const double et) {
  if (bnfp.scheme <= 0) { return; }
  bnfmem.record(m, npp, et);
}


// deep-C burial scheme (model_settings.deep_carbon 1), see Soil_Bgc.h. Ported from upstream
// deep_carbon_v2 (7f607479) with the fork's conservation fix (a59ce891, generalised) and the
// v5q switches (n_som_move_fix, d2m_transfer_gate) applied to it.
void Soil_Bgc::deepCarbonTransfer(double del_orgn[]) {
  const int numsl = cd->m_soil.numsl;
  const double xtopdlthick = cd->m_soil.deepthick;   // whole humic horizon
  const double xtopmlthick = deepc_xtopmlthick;
  double* dp[4];                                     // del_sois pools, order rawc soma sompr somcr
  double* tp[4];
  const int ord[4] = {2, 3, 1, 0};                   // deep_carbon_v2 order: sompr somcr soma rawc
  double s2d[4] = {0.0, 0.0, 0.0, 0.0}, s2d_orgn = 0.0;
  double d2m[4] = {0.0, 0.0, 0.0, 0.0}, d2m_orgn = 0.0;
  double dnr[MAX_SOI_LAY][4];                        // gate 1: per-layer donor amounts
  for (int il = 0; il < MAX_SOI_LAY; il++) { for (int k = 0; k < 4; k++) { dnr[il][k] = 0.0; } }
  // receiving mineral thickness actually present (<= xtopmlthick): normalises receiver weights
  double mtot = 0.0;
  {
    double left = xtopmlthick;
    for (int il = 0; il < numsl && left > 0.0; il++) {
      if (cd->m_soil.type[il] == 3) { const double t = fmin(cd->m_soil.dz[il], left); mtot += t; left -= t; }
    }
  }
  const bool d2m_on = (d2m_transfer_gate != 2) && (mtot > 0.0);
  double dlleft = xtopdlthick, mlleft = xtopmlthick;
  double moved_c = 0.0, moved_n = 0.0;

  for (int il = 0; il < numsl; il++) {
    dp[0] = &del_sois.rawc[il]; dp[1] = &del_sois.soma[il]; dp[2] = &del_sois.sompr[il]; dp[3] = &del_sois.somcr[il];
    tp[0] = &tmp_sois.rawc[il]; tp[1] = &tmp_sois.soma[il]; tp[2] = &tmp_sois.sompr[il]; tp[3] = &tmp_sois.somcr[il];
    const double totsomc = *tp[0] + *tp[1] + *tp[2] + *tp[3];
    if (cd->m_soil.type[il] <= 1) {
      // 1) fibric/moss -> humic
      const double before = s2d[0] + s2d[1] + s2d[2] + s2d[3];
      for (int j = 0; j < 4; j++) {
        const int k = ord[j];
        if (*dp[k] > 0.) { s2d[k] += *dp[k] * deepc_s2df[k]; *dp[k] *= (1.0 - deepc_s2df[k]); }
      }
      if (this->nfeed == 1) {
        const double tot = s2d[0] + s2d[1] + s2d[2] + s2d[3];
        if (n_som_move_fix == 1) {   // this layer's own C, at its C:N, subtracted (a59ce891)
          const double layc = tot - before;
          const double dn = (totsomc > 0.0 && layc > 0.0) ? fmin(layc / totsomc, 1.0) * fmax(tmp_sois.orgn[il], 0.0) : 0.0;
          del_orgn[il] -= dn; s2d_orgn += dn;
        } else {                     // deep_carbon_v2 bookkeeping (cumulative total, '=')
          del_orgn[il] = (totsomc > tot) ? -tot / totsomc * tmp_sois.orgn[il] : 0.0;
          s2d_orgn += (-del_orgn[il]);
        }
      }
      // no humic layer below: the buried C stays in the last fibric layer (as legacy)
      if (il < (numsl - 1) && cd->m_soil.type[il+1] > 2) {
        for (int j = 0; j < 4; j++) { const int k = ord[j]; *dp[k] += s2d[k]; }
        if (this->nfeed == 1) { del_orgn[il] += s2d_orgn; }
      }
    } else if (cd->m_soil.type[il] == 2 && dlleft > 0) {
      // 2) receive the fibric C by thickness share of the whole humic horizon
      const double thickadded = fmin(cd->m_soil.dz[il], dlleft);
      const double dcaddfrac = thickadded / xtopdlthick;
      dlleft -= thickadded;
      for (int j = 0; j < 4; j++) { const int k = ord[j]; *dp[k] += dcaddfrac * s2d[k]; }
      if (this->nfeed == 1) { del_orgn[il] += dcaddfrac * s2d_orgn; }
      // 3) humic -> mineral donor part
      if (!d2m_on) { continue; }
      double amt[4] = {0.0, 0.0, 0.0, 0.0};
      for (int k = 0; k < 4; k++) { if (*dp[k] > 0.) { amt[k] = *dp[k] * deepc_d2mf[k]; } }
      if (d2m_transfer_gate == 1 || d2m_transfer_gate == 3) {   // S98: gate 3 donors as gate 1
        for (int k = 0; k < 4; k++) { dnr[il][k] = amt[k]; }
        continue;
      }
      const double before = d2m[0] + d2m[1] + d2m[2] + d2m[3];
      for (int j = 0; j < 4; j++) {
        const int k = ord[j];
        if (*dp[k] > 0.) { d2m[k] += amt[k]; *dp[k] *= (1.0 - deepc_d2mf[k]); }
      }
      const double tot = d2m[0] + d2m[1] + d2m[2] + d2m[3];
      moved_c += tot - before;
      if (this->nfeed == 1) {
        if (n_som_move_fix == 1) {
          const double layc = tot - before;
          const double dn = (totsomc > 0.0 && layc > 0.0) ? fmin(layc / totsomc, 1.0) * fmax(tmp_sois.orgn[il], 0.0) : 0.0;
          del_orgn[il] -= dn; d2m_orgn += dn;
        } else {
          del_orgn[il] = (totsomc > tot) ? -tot / totsomc * tmp_sois.orgn[il] : 0.0;
          d2m_orgn += (-del_orgn[il]);
        }
      }
    } else if (cd->m_soil.type[il] == 3 && d2m_on && d2m_transfer_gate == 0) {
      // 4) mineral receivers: share deposited before the depth check (a59ce891); weights
      //    normalised by the receiving thickness present
      const double thickadded = fmin(cd->m_soil.dz[il], mlleft);
      const double dcaddfrac = thickadded / mtot;
      mlleft -= thickadded;
      for (int j = 0; j < 4; j++) { const int k = ord[j]; *dp[k] += dcaddfrac * d2m[k]; }
      if (this->nfeed == 1) { del_orgn[il] += dcaddfrac * d2m_orgn; }
      if (mlleft <= 0.0) { break; }
    }
  }
  moved_n = d2m_orgn;

  d2mcn::parseOnce();   // S108
  d2mcn::parseOnce109();   // S109
  if (d2m_on && (d2m_transfer_gate == 1 || d2m_transfer_gate == 3)) {   // v5q thaw gate applied to the deep-C transfer (S98: gate 3 = full donor amount)
    double w[MAX_SOI_LAY];
    const double zgate = d2mGateDepth(ed->y_soid.ald, cd->d2m_ald_prevyr);
    const double f = d2mGateReceivers(numsl, cd->m_soil.type, cd->m_soil.z, cd->m_soil.dz, xtopmlthick, zgate, w);
    const double fd = frzrh::donorFactor(d2m_transfer_gate, f);   // S98 GATE3
    double mc[4] = {0.0, 0.0, 0.0, 0.0}, mn = 0.0;
    if (f > 0.0) {
      for (int il = 0; il < numsl; il++) {
        const double dsum = dnr[il][0] + dnr[il][1] + dnr[il][2] + dnr[il][3];
        if (!(dsum > 0.0)) { continue; }
        const double totmobile = fd * dsum;
        const double totsomc = tmp_sois.rawc[il] + tmp_sois.soma[il] + tmp_sois.sompr[il] + tmp_sois.somcr[il];
        if (!(totsomc > totmobile)) { continue; }   // C and N together or nothing
        dp[0] = &del_sois.rawc[il]; dp[1] = &del_sois.soma[il]; dp[2] = &del_sois.sompr[il]; dp[3] = &del_sois.somcr[il];
        const double fr109 = (d2mcn::on == 1 && d2mcn::mode == 2) ? d2mcn::respFrac(totsomc, fmax(tmp_sois.orgn[il], 0.0), d2mcn::cn_tgt) : 0.0;   // S109 R
        if (fr109 > 0.0) { double* rp[4] = {&del_soi2a.rhrawc[il], &del_soi2a.rhsoma[il], &del_soi2a.rhsompr[il], &del_soi2a.rhsomcr[il]};
          for (int k = 0; k < 4; k++) { const double c = fd * dnr[il][k]; *dp[k] -= c; mc[k] += c * (1.0 - fr109); *rp[k] += c * fr109; } }
        else { for (int k = 0; k < 4; k++) { const double c = fd * dnr[il][k]; *dp[k] -= c; mc[k] += c; } }
        if (this->nfeed == 1) {
          const double dn = totmobile / totsomc * fmax(tmp_sois.orgn[il], 0.0);
          del_orgn[il] -= dn; mn += dn;
          if (d2mcn::on == 1 && d2mcn::mode != 2) { double ex = d2mcn::extraN(totmobile, dn, fmax(tmp_sois.orgn[il], 0.0), d2mcn::alpha, d2mcn::cn_tgt);   // S108
            if (d2mcn::mode == 1) { ex = d2mcn::guardCap(il, totsomc, totmobile, fmax(tmp_sois.orgn[il], 0.0), dn, ex); if (d2mcn::ref_dirty) d2mcn::saveRefs("output/restart-eq.nc.d2mcn.txt"); }   // S109 G
            del_orgn[il] -= ex; mn += ex; }
        }
      }
      for (int il = 0; il < numsl; il++) {
        if (!(w[il] > 0.0)) { continue; }
        del_sois.rawc[il] += w[il] * mc[0]; del_sois.soma[il] += w[il] * mc[1];
        del_sois.sompr[il] += w[il] * mc[2]; del_sois.somcr[il] += w[il] * mc[3];
        if (this->nfeed == 1) { del_orgn[il] += w[il] * mn; }
      }
    }
    moved_c = mc[0] + mc[1] + mc[2] + mc[3]; moved_n = mn; d2m_f = f;
  } else {
    d2m_f = (d2m_on && mtot > 0.0) ? 1.0 : 0.0;
  }
  d2m_moved_c = moved_c; d2m_moved_n = moved_n;
}


/** restart-state-carry: previous-year BNF memory -> restart (cur_* are 0 at a year-end restart). */
void Soil_Bgc::bnf_memory_to_restart(RestartData & rdata) const {
  for (int k = 0; k < 12; k++) { rdata.bnf_prev_npp[k] = bnfmem.prev_npp[k]; rdata.bnf_prev_et[k] = bnfmem.prev_et[k]; }
  for (int ip = 0; ip < NUM_PFT; ip++) { rdata.bnf_prev_pft_npp[ip] = bnfmem.prev_pft_npp[ip]; }
  rdata.bnf_have_prev = bnfmem.have_prev ? 1 : 0;
}

/** restart-state-carry: restore the previous-year BNF memory. Old restarts (no BNF vars) or a pixel
 *  that was never written (fill values) keep the in-memory state, which is the legacy behaviour. */
bool Soil_Bgc::bnf_memory_from_restart(const RestartData & rdata) {
  if (!rdata.has_bnf_state) { return false; }
  if (rdata.bnf_have_prev != 0 && rdata.bnf_have_prev != 1) { return false; }
  for (int k = 0; k < 12; k++) {
    if (rdata.bnf_prev_npp[k] == MISSING_D || rdata.bnf_prev_et[k] == MISSING_D) { return false; }
  }
  for (int ip = 0; ip < NUM_PFT; ip++) { if (rdata.bnf_prev_pft_npp[ip] == MISSING_D) { return false; } }
  for (int k = 0; k < 12; k++) { bnfmem.prev_npp[k] = rdata.bnf_prev_npp[k]; bnfmem.prev_et[k] = rdata.bnf_prev_et[k]; }
  for (int ip = 0; ip < NUM_PFT; ip++) { bnfmem.prev_pft_npp[ip] = rdata.bnf_prev_pft_npp[ip]; }
  bnfmem.have_prev = (rdata.bnf_have_prev == 1);
  return true;
}
