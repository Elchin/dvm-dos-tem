/*
 * Soil_Env.cpp
 *
 * Purpose: Calculating Soil thermal and hydrological processes
 *
 * History:
 *   June 28, 2011, by F.-M. Yuan:
 *     (1) Recoding based on DOS-TEM's code;
 *     (2) all unused functions are removed;
 *     (3) The soil moisture temperature calling is moved from "Ground.cpp"
 *         to here, so that "Ground.cpp" only for soil-domain operation
 *
 * Important:
 *   (1) Parameters are read from 'CohortLookup.cpp', and set
 *       to 'bgcpar' (struct::soipar_bgc)
 *   (2) Calibrated Parameters are also read from 'CohortLookup.cpp'
 *       initially, and set to 'calpar' (strut::soipar_cal)
 *
 *   (3) The calculation is for ONE community with multple PFT. So total
 *       water input must be from the total.
 *
 *   (4) THREE (3) data pointers must be initialized by calling
 *       corresponding 'set...' methods
 *          chtlu, ed, fd
 *
 *   (5) Daily time-step only, and all temporal integration is done in 'ed'
 *
 *   (6) For state variables, must use monthly ones (all monthly
 *       variables must NOT be empty)
 */

#include "../include/Soil_Env.h"
#include "../include/MossDyn.h"
#include "../include/Climate.h" // Option 4 (v5j) SEB: Climate::vp_hpa_fix
#include "../include/Snow_Env.h"

#include "../include/physicalconst.h"
#include "../include/TEMLogger.h"
extern src::severity_logger< severity_level > glg;

Soil_Env::Soil_Env() {
  floor_added_mm = 0.0;
  evap_unapplied_mm = 0.0;
  for (int i=0; i<MAX_SOI_LAY; i++) { uptake_applied[i] = 0.0; } // Fix (c) (v5j)
  ponding_max_mm = 4.0; //max ponding (surface water storage) (mm)
  frozen_infil_eice = -1.0;
  frozen_infil_mm = 0.0;
  soil_evap_beta = 0;
  org_drain_rate = 0.0; // Option 2 (v5h), off
  org_drain_thre_f = 0.275;
  org_drain_thre_h = 0.62;
  org_drain_depth = 0.3;
  seb_scheme = 0; // Option 4 (v5j) SEB, off
  seb_fc_last = 0.0;
  snowenvp = NULL;
  sebdiag.used = 0;
};

Soil_Env::~Soil_Env() {
};

void Soil_Env::initializeParameter() {
  envpar.psimax  = chtlu->psimax;
  envpar.evapmin = chtlu->evapmin;
  envpar.nfactor_s = chtlu->nfactor_s;
  envpar.nfactor_w = chtlu->nfactor_w;
  envpar.drainmax = chtlu->drainmax;
  envpar.rtdp4gdd = chtlu->rtdp4gdd;
  // wetland (phase 3): cd flags are already CMT-gated (Cohort::Cohort, model_settings.wetland)
  richards.groundwater_status = cd->groundwater_status;
  richards.runon_status = cd->runon_status;
  if(cd->runon_status){
    richards.max_ponding = chtlu->max_ponding_w;
    ponding_max_mm = chtlu->max_ponding_s;
  } else {
    richards.max_ponding = 100.0;
    ponding_max_mm = 4.0;
  }
  richards.inflow_factor = chtlu->inflow_factor;

};

void Soil_Env::initializeState() {
  bool sitein = false;

  if (sitein) {
    //in 'chtlu', intial soil tem and vwc are in each 10 cm
    //  thickness of layers for at most 10 layers
    //here, these 10 layers of 10 cm are thickness-weightedly assigned
    //  to the soil structure already set in 'ground.cpp'
    //  (which already in cd->m_soil)
    double Zsoil[10];
    double TSsoil[10];
    double VWCsoil[10];

    for (int i=0; i<10; i++) {
      Zsoil[i]=i*0.10;
      TSsoil[i]=chtlu->initts[i];
      VWCsoil[i]=chtlu->initvwc[i];
    }

    Layer* currl = ground->fstsoill;
    int ilint = 0;

    while(currl!=NULL) {
      if(currl->isSoil) {
        double ts  = 0.;
        double vwc = 0.;
        double dzleft = currl->dz;

        while (dzleft>0.) {
          if (currl->z<=Zsoil[ilint] && currl->z<=Zsoil[ilint]+0.10) {
            double dzdone = fmin(currl->dz, (Zsoil[ilint]+0.10)-currl->z);
            ts  += TSsoil[ilint]*dzdone/currl->dz;
            vwc += VWCsoil[ilint]*dzdone/currl->dz;
            dzleft -= dzdone;
          } else {
            ilint++;

            if (ilint>=9) {
              ilint=9; //assuming the 1.0m below is same
                       //  Ts/VWCsoil as the last 10 cm' input
              ts = TSsoil[ilint];
              vwc= VWCsoil[ilint];
              dzleft = 0.;
            }
          }
        }

        currl->tem = ts;

        if (currl->tem>0.) {
          currl->liq = fmax(currl->minliq, fmax(currl->maxliq,
                            vwc*currl->dz*DENLIQ));
          currl->ice = 0.;
          currl->frozen = -1;
        } else {
          currl->ice = fmax(0., fmax(currl->maxice, vwc*currl->dz*DENICE));
          currl->liq = 0.;
          currl->frozen = 1;
        }

        currl->age =0;
        currl->rho =0; //soil layer's actual density NOT used in model
      } else if (currl->isRock) {
        currl->tem = currl->prevl->tem;
        currl->liq = currl->prevl->liq;
        currl->ice = currl->prevl->ice;
        currl->frozen = currl->prevl->frozen;
        currl->age = MISSING_I;
        currl->rho = MISSING_D;
      } else {
        break;
      }

      currl = currl->nextl;
    }

    // end of 'sitein'
  } else {
    Layer* currl = ground->fstsoill;

    while(currl!=NULL) {
      if(currl->isSoil) {
        double psifc = -2.e6;  // filed capacity of -2MPsi
        psifc /=currl->psisat;
        double vwc = pow(abs(psifc), -1.0/currl->bsw);

        currl->tem = ed->d_atms.ta; // <== PROBLEM: what if ed->d_atms.ta is not set yet !??

        if (currl->tem > 0.0) { // Above freezing
          currl->liq = fmax(currl->minliq,
                            fmax(currl->maxliq, vwc*currl->dz*DENLIQ));
          currl->ice = 0.0;
          currl->frozen = -1;
        } else {                // Below freezing
          currl->ice = fmax(0.0, fmax(currl->maxice, vwc*currl->dz*DENICE));
          currl->liq = 0.0;
          currl->frozen = 1;
        }

        currl->age = 0;
        currl->rho = 0;    //soil layer's actual density NOT used in model
      } else if (currl->isRock) {
        currl->tem = currl->prevl->tem;
        currl->liq = currl->prevl->liq;
        currl->ice = currl->prevl->ice;
        currl->frozen = currl->prevl->frozen;
        currl->age = MISSING_I;
        currl->rho = MISSING_D;
      } else {
        break;
      }

      currl = currl->nextl;
    }
  }

  //fronts initialization, if any
  ground->frontsz.clear();
  ground->frontstype.clear();
  int frontFT[MAX_NUM_FNT];
  double frontZ[MAX_NUM_FNT];
  std::fill_n(frontFT, MAX_NUM_FNT, -9999);
  std::fill_n(frontZ, MAX_NUM_FNT, -9999.0);
  Layer* currl = ground->toplayer;
  int ilint = 0;

  while(currl!=NULL) {
    if(!currl->isSnow && currl->nextl!=NULL) {
      if (currl->frozen != currl->nextl->frozen) {
        frontZ[ilint]=currl->z+currl->dz*0.9999;
        frontFT[ilint]=currl->frozen;
        ilint+=1;
      }
    }

    currl=currl->nextl;
  }

  for(int ifnt = 0; ifnt<MAX_NUM_FNT; ifnt++) {
    if(frontZ[ifnt]>0.) {
      ground->frontsz.push_front(frontZ[ifnt]);
      ground->frontstype.push_front(frontFT[ifnt]);
    }
  }

  ground->setFstLstFrontLayers();
  enth_init_pending = true; // Option C (thermal_solver 1): project onto the curve on the first step
  enth_have_last = false;
  //misc. items
  ed->d_atms.dsr     = 0;
  ed->monthsfrozen   = 0;
  ed->rtfrozendays   = 0;
  ed->rtunfrozendays = 0;
  //
  ground->checkWaterValidity();
};

void Soil_Env::set_state_from_restartdata(const RestartData & rdata) {
  double TSsoil[MAX_SOI_LAY];
  double LIQsoil[MAX_SOI_LAY];
  double ICEsoil[MAX_SOI_LAY];
  int FROZENsoil[MAX_SOI_LAY];
  double FROZENFRACsoil[MAX_SOI_LAY];

  for (int i=0; i<MAX_SOI_LAY; i++) {
    TSsoil[i] = rdata.TSsoil[i];
    LIQsoil[i] = rdata.LIQsoil[i];
    ICEsoil[i] = rdata.ICEsoil[i];
    FROZENsoil[i] = rdata.FROZENsoil[i];
    FROZENFRACsoil[i] = rdata.FROZENFRACsoil[i];
  }

  Layer* currl = ground->fstsoill;
  int slind =-1;

  while(currl!=NULL) {
    if(currl->isSoil) {
      slind ++;
      currl->tem = TSsoil[slind];
      currl->liq = LIQsoil[slind];
      currl->ice = ICEsoil[slind];
      currl->frozenfrac = FROZENFRACsoil[slind];
      currl->frozen = FROZENsoil[slind];
    } else {
      break;
    }

    currl = currl->nextl;
  }

  //
  ed->d_atms.dsr     = rdata.dsr;
  ed->monthsfrozen   = rdata.monthsfrozen;
  ed->rtfrozendays   = rdata.rtfrozendays;
  ed->rtunfrozendays = rdata.rtunfrozendays;
  ed->d_soid.rtdpgdd = rdata.growingttime[0];
  // Phase 3 v2: optional puddle ice / liquid (MISSING_D or absent => 0 / leave liquid)
  puddle_ice_mm = (rdata.puddle_ice_mm >= 0.0) ? rdata.puddle_ice_mm : 0.0;
  if (rdata.magic_puddle >= 0.0) { ed->d_soi2l.magic_puddle = rdata.magic_puddle; }
  enth_init_pending = true; // Option C: project the restart state onto the curve (thermal_solver 1)
  enth_have_last = false;
};

// Ground (snow-soil) thermal process
void Soil_Env::updateDailyGroundT(const double & tdrv, const double & dayl) {
  double tsurface;
  tsurface = tdrv * ed->d_soid.nfactor;

  if(ground->toplayer->isSoil) {
    updateDailySurfFlux(ground->toplayer, dayl);
    ed->d_snw2a.swrefl = 0.0;
    ed->d_snw2a.sublim = 0.0;
  }

  // Option 4 (v5j) SEB: replace the n-factor surface temperature
  // by the daily SEB skin temperature (scheme 1: always; 2: snow only).
  if (seb_scheme > 0) {
    ground->seb_on = false;
    ground->seb_melt = 0.0;
    ground->seb_sublim = 0.0;
    sebdiag.used = 0;
    if (seb_scheme == 1 || ground->toplayer->isSnow) {
      tsurface = solveSEB(tdrv);
      ground->seb_on = true;
      ground->seb_ts = tsurface;
    }
  }

  // Option C: enthalpy solver (thermal_solver = 1); the legacy path below is unchanged.
  if (thermal_solver == 1) {
    updateDailyGroundT_enthalpy(tsurface);
    return;
  }

  // solution for snow-soil column thermal process
  int nstep = 1;

  if (ground->toplayer->isSoil) {
    //when there is an abrupt change of surface status, reduce timestep
    if((ground->fstsoill->frozen==1 and tsurface>0.0)
        || (ground->fstsoill->frozen==-1 and tsurface<0.0)
        || ground->fstsoill->frozen==0) {
      nstep = 24;
    }
  }

  double timestep=86400.0/nstep;
  bool meltsnow =false;

  if (ed->d_snw2soi.melt>0.) {
    meltsnow = true; //So, 'snow melting in snow water process'
                     //  must be done prior to this
  }

  stefan.initpce();

  if (energy_diag == 1) {   // energy-closure diagnostic (output only)
    energydiag = EnergyDiag();
    energydiag.used = 1; energydiag.tsurf = tsurface;
    energydiag.h0 = columnEnthalpy();
    tempupdator.edg_on = 1; tempupdator.edg_top = 0.0; tempupdator.edg_bot = 0.0;
  }

  for (int i=0; i<nstep ; i++) {
    double edg_sn0 = 0.0;
    if (energy_diag == 1) { edg_sn0 = snowEnthalpy(); }
    // 1) find the thawing/freezing fronts
    int tstate = ground->ststate;

    if(ground->fstfntl==NULL && ground->lstfntl==NULL ) {  // no front
      if((tstate == 1 && tsurface>0) // frozen soil and above-zero air
         || (tstate == -1 && tsurface<0) // unfrozen soil and below-zero air
         ||  tstate == 0) { // partially frozen soil column
        stefan.updateFronts(tsurface, timestep);
      }
    } else {
      stefan.updateFronts(tsurface, timestep);
    }

    // 2) ground (snow/soil) temperature solution
    ground->setFstLstFrontLayers(); // this must be called before the following
    // front_null_guard (default 1 = on; 0 = legacy): fronts but no front layer -> snap boundary fronts
    if (tempupdator.front_null_guard == 1 && ground->fstfntl == NULL && !ground->frontsz.empty()) {
      if (ground->snapBoundaryFronts() > 0) { ground->setFstLstFrontLayers(); }
    }
    if (energy_diag == 1) { energydiag.snowmk += snowEnthalpy() - edg_sn0; }
    tempupdator.updateTemps(tsurface, ground->toplayer, ground->botlayer,
                            ground->fstsoill, ground->fstfntl, ground->lstfntl,
                            timestep, meltsnow);
    // checking
    ground->checkWaterValidity();
  }

  ground->updateWholeFrozenStatus(); //for the whole column
  //3) at end of each day, 'ed' should be updated for thermal properties
  updateDailySoilThermal4Growth(ground->fstsoill, tsurface); //this is needed for growing
  updateLayerStateAfterThermal(ground->fstsoill, ground->lstsoill,
                               ground->botlayer); //this shall be done
                                                  //  before the following
  retrieveDailyFronts(); //update 'ed' with new soil thawing/freezing
                         //  fronts, and daily 'ald', 'cld'
  if (energy_diag == 1) {
    tempupdator.edg_on = 0;
    energydiag.h1 = columnEnthalpy();
    energydiag.gtop = tempupdator.edg_top; energydiag.gbot = tempupdator.edg_bot;
    energydiag.res = (energydiag.h1 - energydiag.h0) - (energydiag.gtop + energydiag.gbot) - energydiag.snowmk;
    energydiag.nfront = (int)ground->frontstype.size();
    int ns = 0; for (Layer* l = ground->toplayer; l != NULL; l = l->nextl) { if (l->isSnow) ns++; }
    energydiag.nsnow = ns;
  }
};

double Soil_Env::layerEnthalpy(Layer* l) {
  if (l == NULL) { return 0.0; }
  const double T = l->tem, liq = fmax(l->liq, 0.0), ice = fmax(l->ice, 0.0);
  double solid = 0.0;
  if (!l->isSnow) { solid = fmax(l->getMixVolHeatCapa() * l->dz - liq * SHCLIQ - ice * SHCICE, 0.0); }
  return solid * T + liq * SHCLIQ * T + ice * (SHCICE * T - LHFUS);
}

double Soil_Env::snowEnthalpy() const {
  double h = 0.0;
  for (Layer* l = ground->toplayer; l != NULL && l->isSnow; l = l->nextl) { h += layerEnthalpy(l); }
  return h;
}

double Soil_Env::columnEnthalpy() const {
  double h = 0.0;
  for (Layer* l = ground->toplayer; l != NULL; l = l->nextl) { h += layerEnthalpy(l); }
  return h;
}

/** Option 4 (v5j) SEB. Daily-mean skin energy balance of the top
* layer (snow or moss/soil), solved for Ts by safeguarded Newton/bisection:
*   (1-alb)*SW_g + eps*LW_g - eps*sigma*Ts^4 - H(Ts) - LE(Ts) - G(Ts) = 0
* SW_g: SW reaching the ground (same expression as updateDailySurfFlux);
* LW_g = (1-fc)*LW_sky + fc*sigma*Ta^4, fc = 1 - SW_g/SW_top (canopy-obscured
*   sky fraction, last lit-day value in polar night);
* H = rho*cp*CH*U*(Ts-Ta), CH = k^2/(ln(zu/z0) ln(zt/z0h)) * f(Ri_b),
*   z0h = z0/10, stable f = 1/(1+b*Ri_b), unstable f = min(3, sqrt(1+16|Ri_b|));
* LE: snow = Ls*rho*CH*U*0.622/p*(esat_ice(Ts)-ea) (sublimation);
*     soil = Lv*(soil evaporation + seb_tran_frac*transpiration) of today
*     (the model's own ET, fixed: keeps energy and water consistent);
* G = Lam*(Ts-T1), Lam = 1/(1/100 + 0.5*dz1/k1), i.e. the same top conductance
*   the temperature solver uses with its virtual boundary layer (cn = 100).
* Over snow Ts <= 0; a surplus at Ts = 0 melts snow (seb_melt).
*/
// Fix B2 (v5k): Richards::update returned early and applied nothing. The day's
// infiltration (mm/s) goes to the puddle (up to ponding_max_mm) and the rest to
// surface runoff, as in the frozen-top branch of updateDailySM; the soil
// evaporation (mm/s) is booked as unapplied (removed from reported ET).
// Uptake is left marked as not applied (uptake_applied stays 0).
void Soil_Env::rebookUnappliedRichards(const double infil, const double evap) {
  double in_mm = fmax(infil, 0.0) * SEC_IN_DAY;
  if (in_mm > 0.0) {
    double sp = space_in_puddle_mm();
    double add = fmin(sp, in_mm);
    ed->d_soi2l.magic_puddle += add;
    ed->d_soi2l.qover += in_mm - add;
    ed->d_soi2l.qinfl = 0;
  }
  evap_unapplied_mm = fmax(evap, 0.0) * SEC_IN_DAY;
}

double Soil_Env::solveSEB(const double & tdrv) {
// Refs (SEB): bulk transfer, Brutsaert 1982, doi:10.1007/978-94-017-1497-6; simplified stability functions after Louis 1979, doi:10.1007/BF00117978
//   (stable) and Dyer 1974, doi:10.1007/BF00240838 (unstable); LW: Prata 1996, doi:10.1002/qj.49712253306; Crawford & Duchon 1999,
//   doi:10.1175/1520-0450(1999)038<0474:AIPFEE>2.0.CO;2; snow emissivity Warren 1982, doi:10.1029/RG020i001p00067; esat WMO-No. 8 (2008);
//   safeguarded Newton, Press et al. 2007 (Numerical Recipes 3rd ed., sec. 9.4); see docs/daily-mode-REFERENCES.md.
  Layer* top = ground->toplayer;
  const bool snow = top->isSnow;
  const double sig = 5.67e-8, karman = 0.4, rd = 287.04, cp = 1004.64;
  const double ta = tdrv, TaK = ta + 273.15;
  const double p = seb_pres;
  const double rho = p / (rd * TaK);
  // vapor_press input is hPa; d_atmd.vp is already Pa when vp_hpa_fix = 1 (v5i)
  const double ea = fmax(ed->d_atmd.vp, 0.0) * ((Climate::vp_hpa_fix == 1) ? 1.0 : 100.0);
  // radiation
  double fpcsum = cd->m_vegd.fpcsum;
  double insw = ed->d_v2g.swthfl * fpcsum + ed->d_a2l.nirr * (1. - fpcsum);
  if (ed->d_a2l.nirr > 10.0) {
    seb_fc_last = fmin(0.9, fmax(0.0, 1.0 - insw / ed->d_a2l.nirr));
  }
  double fc = seb_fc_last;
  double alb, emis, z0;
  if (snow) {
    alb = 0.5 * snowenvp->getAlbedoVis(top->tem) + 0.5 * snowenvp->getAlbedoNir(top->tem);
    emis = seb_emis_snow; z0 = seb_z0_snow;
  } else {
    SoilLayer* sl = dynamic_cast<SoilLayer*>(top);
    alb = 0.5 * sl->getAlbedoVis() + 0.5 * sl->getAlbedoNir();
    emis = seb_emis_soil; z0 = seb_z0_soil;
  }
  double lwsky = ed->seb_lwdown;
  double lwin = (1.0 - fc) * lwsky + fc * sig * pow(TaK, 4.0);
  double swabs = (1.0 - alb) * insw;
  double U = (seb_wind >= 0.0) ? seb_wind : ed->seb_wind;
  U = fmax(U, seb_minwind);
  double chn = karman * karman / (log(seb_zwind / z0) * log(seb_ztemp / (0.1 * z0)));
  // ground conductance (same as the solver's top half-layer + virtual layer)
  double k1 = fmax(top->getThermalConductivity(), 1.0e-3);
  double dz1 = fmax(top->dz, 1.0e-4);
  double lam = 1.0 / (1.0 / 100.0 + 0.5 * dz1 / k1);
  double t1 = top->tem;
  // latent heat of snow-free ground: the model's own ET today (W/m2)
  double le_soil = 0.0;
  if (!snow) {
    le_soil = LHVAP * (fmax(ed->d_soi2a.evap, 0.0) + seb_tran_frac * fmax(ed->d_v2a.tran, 0.0)) / 86400.0;
  }
  double h_, le_, g_, lwout_;
  auto chu = [&](double ts) {
    double ri = 9.81 * seb_ztemp * (ta - ts) / (0.5 * (TaK + ts + 273.15) * U * U);
    double f;
    if (ri >= 0.0) { f = (seb_stab_b > 0.0) ? 1.0 / (1.0 + seb_stab_b * ri) : 1.0; }
    else { f = fmin(3.0, sqrt(1.0 - 16.0 * ri)); }
    return chn * f * U;
  };
  auto esat = [](double t) { // Pa, as Climate::calculate_saturated_vapor_pressure
    if (t > 0) { return 611.2 * exp(17.63 * t / (243.12 + t)); }
    if (Climate::svp_ice_fix == 1) { return 611.2 * exp(22.46 * t / (272.62 + t)); } // Fix B1 (v5k)
    return 611.2 * exp(17.27 * t / (272.62 + t));
  };
  auto F = [&](double ts) {
    double c = chu(ts);
    h_ = rho * cp * c * (ts - ta);
    if (snow) { le_ = LHSUB * rho * c * 0.622 / p * (esat(ts) - ea); }
    else { le_ = le_soil; }
    g_ = lam * (ts - t1);
    lwout_ = emis * sig * pow(ts + 273.15, 4.0) + (1.0 - emis) * lwin;
    return swabs + lwin - lwout_ - h_ - le_ - g_;
  };
  // F is monotonically decreasing in Ts: bracket and Newton with bisection safeguard
  double lo = ta - 60.0, hi = ta + 60.0;
  if (snow) { hi = fmin(hi, 0.0); lo = fmin(lo, hi - 1.0); }
  double ts, qmelt = 0.0; int it = 0;
  double flo = F(lo), fhi = F(hi);
  if (snow && fhi >= 0.0) {
    ts = 0.0; qmelt = fhi; // surplus at the melting point
  } else if (flo <= 0.0) {
    ts = lo;
  } else if (fhi >= 0.0) {
    ts = hi;
  } else {
    ts = fmin(hi, fmax(lo, ta));
    for (it = 0; it < 60; ++it) {
      double f0 = F(ts);
      if (fabs(f0) < 1.0e-6) { break; }
      if (f0 > 0.0) { lo = ts; } else { hi = ts; }
      double d = (F(ts + 1.0e-3) - f0) / 1.0e-3;
      double tn = (d < 0.0) ? ts - f0 / d : 0.5 * (lo + hi);
      if (!(tn > lo && tn < hi)) { tn = 0.5 * (lo + hi); }
      if (fabs(tn - ts) < 1.0e-7) { ts = tn; break; }
      ts = tn;
    }
  }
  F(ts); // final fluxes
  if (snow) {
    ground->seb_melt = fmax(qmelt, 0.0) * 86400.0 / LHFUS;   // mm/day
    ground->seb_sublim = fmax(le_, 0.0) * 86400.0 / LHSUB;   // mm/day
  }
  sebdiag.ta = ta; sebdiag.ts = ts; sebdiag.swin = insw; sebdiag.alb = alb;
  sebdiag.lwsky = lwsky; sebdiag.lwin = lwin; sebdiag.lwout = lwout_; sebdiag.h = h_;
  sebdiag.le = le_; sebdiag.g = g_; sebdiag.qmelt = qmelt; sebdiag.wind = U; sebdiag.fc = fc;
  sebdiag.lam = lam; sebdiag.t1 = t1; sebdiag.snow = snow ? 1 : 0; sebdiag.iters = it; sebdiag.used = 1;
  return ts;
}

void Soil_Env::updateDailySurfFlux(Layer* toplayer, const double & dayl) {
  // soil surface radiation budget
  double albvis = dynamic_cast<SoilLayer*>(toplayer)->getAlbedoVis();
  double albnir = dynamic_cast<SoilLayer*>(toplayer)->getAlbedoNir();
  double insw =  ed->d_v2g.swthfl * cd->m_vegd.fpcsum
                 + ed->d_a2l.nirr * (1.- cd->m_vegd.fpcsum);
  ed->d_soi2a.swrefl = insw *0.5 * albvis + insw *0.5*albnir;
  // soil evaporation
  double rad = insw-ed->d_soi2a.swrefl;
  double availliq =0;
  double totthick =0.10; // assuming occurred only from top 10 cm soil
  double dzsum =0;
  Layer* currl = toplayer;

  while(currl!=NULL) {
    if (currl->isSoil) {
      if(dzsum <totthick) {
        if(dzsum + currl->dz <totthick) {
          dzsum +=currl->dz;
          availliq += fmax(0., currl->liq-0.01*currl->maxliq);
        } else {
          availliq += fmax(0., currl->liq-0.01*currl->maxliq)
                      * (totthick-dzsum)/totthick;
          dzsum = totthick;
        }
      } else {
        break;
      }
    }

    currl= currl->nextl;
  }

  if(availliq<0.) {
    availliq = 0.;  //unit: kg/m2 or mm H2O
  }

  double evap =0.;

  if(availliq>0 && toplayer->frozen==-1 && toplayer->isSoil) {
    evap = getEvaporation(dayl, rad);
    // DRAFT (daily-structural 4/4): optional soil-moisture limitation of soil
    // evaporation (dry-surface resistance), using the first shallow organic
    // layer (moss layers are excluded from hydrology and copy its water).
    if(soil_evap_beta > 0 && ground->fstshlwl != NULL) {
      SoilLayer* sl = dynamic_cast<SoilLayer*>(ground->fstshlwl);
      if(sl != NULL && sl->poro > 0. && sl->bsw > 0. && sl->psisat < 0.) {
        double thfc = sl->poro * pow(-3400.0 / sl->psisat, -1.0 / sl->bsw);
        double thl = sl->getVolLiq();
        double x = fmin(1.0, fmax(thl, 0.0) / fmax(thfc, 1.0e-6));
        // Refs: Lee & Pielke 1992, doi:10.1175/1520-0450(1992)031<0480:ETSSSH>2.0.CO;2; theta_fc from Clapp & Hornberger 1978, doi:10.1029/WR014i004p00601.
        double beta = 0.25 * pow(1.0 - cos(M_PI * x), 2.0);
        evap *= beta;
      }
    }
    ed->d_soi2a.evap = fmin(availliq,evap);
  } else {
    ed->d_soi2a.evap = 0.;
  }
};

void Soil_Env::updateDailySoilThermal4Growth(Layer* fstsoill,
                                             const double &tsurface) {
  Layer* currl = fstsoill;
  double toprtdep = 0.; //top root zone depth
  double toptsrtdep  = 0.; // top root zone soil temperature
  double unfrzrtdep = 0.;

  while (currl!=NULL) {
    if(currl->isSoil) {
      if(toprtdep<envpar.rtdp4gdd) {
        double restrtdz = fmax(0., envpar.rtdp4gdd-toprtdep);
        toprtdep += fmin(currl->dz, restrtdz);
        toptsrtdep += currl->tem *fmin(currl->dz, restrtdz);

        // unfrozen thickness of root zone
        if(currl->frozen==-1) { //unfrozen
          unfrzrtdep+=currl->dz;
        } else if(currl->frozen==0) { //with front
          if(currl->prevl==NULL) {
            if (tsurface>0.) {
              unfrzrtdep +=(currl->frozenfrac*currl->dz);
            }
          } else if (currl->prevl->frozen==-1) {
            unfrzrtdep +=(currl->frozenfrac*currl->dz);
          }
        }
      }
    } else {
      break;
    }

    currl =currl->nextl;
  }

  if (toprtdep > 0.) {
    ed->d_soid.rtdpts = toptsrtdep/toprtdep;
  } else {
    ed->d_soid.rtdpts = MISSING_D;
  }

  //if(unfrzrtdep>=envpar.rtdp4growpct){  // Apparently this will not consistent with 'tsrtdp' (because if tsrt>0., not whole toprtzone unfrozen)
  if (ed->d_soid.rtdpts!=MISSING_D) {
    if(ed->d_soid.rtdpts>=0.10 ) {
      ed->d_soid.rtdpthawpct =1.;
    } else {
      ed->d_soid.rtdpthawpct =0.;
    }
  } else {
    ed->d_soid.rtdpthawpct = MISSING_D;
  }
};

//
void Soil_Env::updateLayerStateAfterThermal(Layer* fstsoill, Layer *lstsoill,
                                            Layer* botlayer) {
  Layer * currl=fstsoill;
  double unfrzcolumn=0.;

  while(currl!=NULL) {
    if(currl->isSoil) {
      unfrzcolumn+= (1. - currl->frozenfrac)*currl->dz;
    } else {
      break;
    }

    currl = currl->nextl;
  }

  ed->d_soid.unfrzcolumn = unfrzcolumn;
  ed->d_soid.tbotrock = botlayer->tem;

  if(lstsoill->frozen==-1) { //Yuan: -1 should be unfrozen
    ed->d_soid.permafrost =0;
  } else {
    ed->d_soid.permafrost =1;
  }
}

void Soil_Env::retrieveDailyFronts() {
  for (int il=0; il<MAX_NUM_FNT; il++) {
    ed->d_sois.frontsz[il]   = MISSING_D;
    ed->d_sois.frontstype[il]= MISSING_I;
  }

  int frntnum = ground->frontsz.size();

  for(int il=0; il<frntnum; il++) {
    ed->d_sois.frontsz[il]   = ground->frontsz[il];
    ed->d_sois.frontstype[il]= ground->frontstype[il];
  }

  // legacy daily active layer depth from the deepest thawing front
  //   (seasonal or permafrost); kept as 'aldflag' (output ALD_FLAG)
  ed->d_soid.aldflag = MISSING_D;

  for (int il=0; il<MAX_NUM_FNT; il++) {
    if (il==0 && ed->d_soid.unfrzcolumn<=0.) {
      ed->d_soid.aldflag = 0.;
      break;
    } else if (il==0 && ed->d_soid.unfrzcolumn>=cd->d_soil.totthick) {
      ed->d_soid.aldflag = cd->d_soil.totthick;
      break;
    } else if(ed->d_sois.frontsz[il]>0. && ed->d_sois.frontstype[il]==-1) {
      if(ed->d_soid.aldflag < ed->d_sois.frontsz[il]) { //assuming the deepest
                                                    //  thawing front
        ed->d_soid.aldflag = ed->d_sois.frontsz[il];
      }
    }
  }

  // daily active layer depth from the 0 degC isotherm: the deepest depth
  //   at which soil temperature is above 0 degC, with the 0 degC crossing
  //   interpolated linearly between the midpoints of the deepest
  //   above-zero soil layer and the soil layer below it. 0 if no soil layer
  //   is above 0 degC; the full soil column thickness if the deepest soil
  //   layer is above 0 degC.
  ed->d_soid.ald = 0.;
  {
    Layer* lastwarm = NULL;
    for (Layer* l = ground->fstsoill; l != NULL && l->isSoil; l = l->nextl) {
      if (l->tem > 0.) {
        lastwarm = l;
      }
    }
    if (lastwarm != NULL) {
      Layer* below = lastwarm->nextl;
      if (below == NULL || !below->isSoil) {
        ed->d_soid.ald = lastwarm->z + lastwarm->dz;
      } else {
        double zm1 = lastwarm->z + 0.5*lastwarm->dz;
        double zm2 = below->z + 0.5*below->dz;
        double t1 = lastwarm->tem;
        double t2 = below->tem; // <= 0 by construction
        double frac = (t1 - t2) > 0. ? t1/(t1 - t2) : 1.;
        ed->d_soid.ald = zm1 + frac*(zm2 - zm1);
      }
    }
  }

  // determine the daily thaw depth 
  ed->d_soid.alc = 0.;

  for (int il =0; il<MAX_NUM_FNT; il++) {
    if (il==0 && ed->d_soid.unfrzcolumn==0.) {
      ed->d_soid.alc = 0.;
      break;
    } else if (il==0 && ed->d_soid.unfrzcolumn>=cd->d_soil.totthick) {
      ed->d_soid.alc = cd->d_soil.totthick;
      break;
    } else if(ed->d_sois.frontsz[il]>0. && ed->d_sois.frontstype[il]==1) {
      if(ed->d_soid.alc < ed->d_sois.frontsz[il]) { //assuming the deepest
                                                    //  freezing front
        ed->d_soid.alc = ed->d_sois.frontsz[il];
      }
    }
  }
};

// soil moisture calculation
void Soil_Env::updateDailySM(double weighted_veg_tran) {
  // define the soil water module's domain
  //Skip moss for all soil moisture calculations
  Layer * fstsoill = ground->getTopOrganicLayer();
  if (fstsoill == NULL) {
    fstsoill = ground->fstminel;
  }
  if (fstsoill == NULL) {
    BOOST_LOG_SEV(glg, warn) << "No fibric/deep/mineral soil layer for updateDailySM; skipping hydrology.";
    return;
  }
  Layer * lstsoill = ground->lstsoill;
  Layer * drainl = ground->drainl;
  double draindepth = ground->draindepth;
  int topind = fstsoill->solind;
  floor_added_mm = 0.0;
  clamp_removed_mm = 0.0;
  evap_unapplied_mm = 0.0;
  for (int il=0; il<MAX_SOI_LAY; il++) { uptake_applied[il] = 0.0; } // Fix (c) (v5j), bookkeeping only

  // First, data connection
  //trans[MAX_SOI_LAY] = {0};
  double melt, evap, rnth;

  for (int il=0; il<MAX_SOI_LAY; il++) {
    // mm/day
    //CLM3 Equation 7.80
    root_water_up[il] = ed->d_soid.r_e_i[il] * weighted_veg_tran;

    if(root_water_up[il] != root_water_up[il]){
      BOOST_LOG_SEV(glg, warn) << "NaN in root_water_up in updateDailySM";
    }
  }

  evap  = ed->d_soi2a.evap; // mm/day: summed for soil evaporation
  //Testing: turn off evap
  //evap = 0.0;

  // mm/day note: rthfl and rdrip are already fpc adjusted
  rnth  = (ed->d_v2g.rthfl + ed->d_v2g.rdrip) +
          (1.0 - cd->m_vegd.fpcsum) * ed->d_a2l.rnfl;

  melt  = ed->d_snw2soi.melt; // mm/day

  //Calculate surface runoff
  ed->d_soi2l.qover  = 0.0;
  ed->d_soi2l.qdrain = 0.0;
  // Water-leak fix (v5f): water expelled by freeze expansion / organic layer
  // shrinkage since the last call leaves the column as subsurface drainage.
  // Solver 1: expelLayerIce already paid Lf in the source layer and put the
  // drained remainder in expelled_water_mm. Solver 0: Stefan already booked
  // pce_f; do not pay again or move the mass into the surface puddle (that
  // stripped deep ice and created a talik on E0s).
  kept_soil_mm = 0.0; kept_puddle_mm = 0.0; kept_qover_mm = 0.0;
  if (keep_expelled_active()) {
    keepExpelledWater();   // wetland.keep_expelled_water: poorly drained cells keep it (see below)
  } else {
    ed->d_soi2l.qdrain += ground->expelled_water_mm;
  }
  ground->expelled_water_mm = 0.0;
  ground->expelled_zm_mm = 0.0;
  //Update water table for runoff calculation
  ed->d_sois.watertab = getWaterTable(lstsoill);
  // RTS (thermokarst; rts-regrow, from feature/thermokarst-prototype): surface settled since last
  // step -> shallow the WTD by the collapse to preserve absolute water-table elevation. No-op unless
  // excess ice has melted (tk_subsidence stays 0 when thermokarst = 0).
  if (ground->tk_subsidence > ground->tk_prev_subsidence) {
    ed->d_sois.watertab = fmax(0.0, ed->d_sois.watertab -
                               (ground->tk_subsidence - ground->tk_prev_subsidence));
    ground->tk_prev_subsidence = ground->tk_subsidence;
  }
  // wetland (phase 3): run-on (cd->runon_status, CMT-gated per cohort) adds an inflow equal to
  // the cell's own would-be runoff (upstream regional_wetland_deepc design) and sets local
  // runoff to 0; the inflow is booked in runon_in_mm for the water balance. runon_status
  // false is the pre-merge path.
  // runon_energy_mode 1 (phase 3 v2): do not recycle the cell's own runoff (no lateral source
  // is available here, so runon_in_mm is 0); qover follows the pre-merge runoff path.
  runon_in_mm = 0.0;
  puddle_heat_Jm2 = 0.0;
  puddle_atm_Jm2 = 0.0;
  infil_h_spec = 0.0;
  richards.qgw_mm = 0.0;   // diagnostic only (Richards may not run today)
  richards.mass_err_mm = 0.0; richards.infil_in_mm = 0.0; richards.evap_in_mm = 0.0; richards.diag_nal = richards.diag_nlay = richards.diag_nfrz = richards.diag_nsub = 0;   // diagnostic only
  // mode 2 (diagnostic): same energy treatment as mode 1 but keeps the upstream recycling.
  const bool recycle_runon = cd->runon_status && (runon_energy_mode != 1);
  if( (rnth + melt) > 0 ) {
    if(recycle_runon){
      ed->d_soi2l.qover = 0.0;
    }else{
      ed->d_soi2l.qover = getRunoff(fstsoill, drainl, rnth, melt);
    }
  } else {
    ed->d_soi2l.qover = 0.0;
  }

  //Calculate infiltration (mm/day)
  double infil = 0.0;
  if(recycle_runon){
    runon_in_mm = getRunoff(fstsoill, drainl, rnth, melt);
    infil = rnth + melt + runon_in_mm;
  }else{
    infil = rnth + melt - ed->d_soi2l.qover;
  }

  //Get unsaturated space potentially available for liq infiltration (mm)
  double space_for_liq = 0.0;
  Layer *currl = fstsoill;
  if(drainl != NULL && ground->frnttype[0] != 1){//no infil if top of ground frozen
    int drainind = drainl->solind;
    while(currl != NULL && currl->solind <= drainind && currl->solind>=0){
      double thetai = currl->getVolIce();
      double thetal = currl->getVolLiq();
      double avail_poro = fmax(fmin(currl->poro - thetai - thetal, currl->poro), 0.0);
      space_for_liq += avail_poro * DENLIQ * currl->dz;
      currl = currl->nextl;
    }
  }
  //Modify available pore space by the liquid that will be
  // infiltrating on this day.
  space_for_liq -= infil;
  space_for_liq = fmax(space_for_liq, 0.0);

  // Add runoff to surface water storage (magic puddle). Capacity is ponding_max
  // minus liquid plus ice so frozen ponding cannot be refilled on top of itself.
  double space_in_puddle = space_in_puddle_mm();
  
  double add_to_puddle = fmax(fmin(ed->d_soi2l.qover, space_in_puddle), 0.0);
  ed->d_soi2l.magic_puddle += add_to_puddle;
  //Subtracting surface water storage from runoff
  ed->d_soi2l.qover -= add_to_puddle;
  // keep_expelled_water: expelled water that fit neither the soil nor the puddle (qover is reset
  // by the runoff step above, so it is booked here)
  if (kept_qover_mm > 0.0) { ed->d_soi2l.qover += kept_qover_mm; }

  // runon_energy_mode 1: freeze/thaw the puddle at Tair before any puddle water infiltrates
  // (frozen ponding stays as ice and cannot enter the soil). Gated on runon_status.
  const double infil_before_puddle = infil;
  if (puddle_energy_on()) { updatePuddlePhase(); }

  //If there is space remaining in the soil, and water in
  // the puddle, transfer water from the puddle
  // to the infiltration value.
  if(space_for_liq > 0.0 && ed->d_soi2l.magic_puddle > 0.0){
    //limit puddle contribution by max infiltration rate (CLM 5 eq 7.27)
    //with fmax = 0.25, fover = 0.5 m-1
    double fsat = 0.25 * pow(10.0, (-0.5 * 0.5 * ed->d_sois.watertab));
    double qinmax_layer = 1.e3; //initiate large to take min later
    currl = fstsoill;
    //Following CLM FORTRAN code and CLM 5
    //Use first three layers
    while(currl != NULL && currl->solind < topind + 3 && currl->solind>=0){
      double theta_ice = currl->getVolIce();
      double frac_ice = theta_ice / currl->poro;
      double imped_exp = -richards.e_ice * frac_ice;
      qinmax_layer = fmin(pow(10.0, imped_exp) * currl->hksat, qinmax_layer);
      currl = currl->nextl;
    }
    //CLM 5 eq 7.37:
    double qinmax = (1.0 - fsat) * qinmax_layer;
    qinmax *= SEC_IN_DAY; //convert to mm/day
    qinmax = fmax(qinmax, 0.5); //minimum of 0.5 mm/day

    double puddle2grnd = fmax(fmin(space_for_liq, ed->d_soi2l.magic_puddle), 0.0);
    puddle2grnd = fmax(fmin(puddle2grnd, qinmax), 0.0);
    infil += puddle2grnd;
    ed->d_soi2l.magic_puddle -= puddle2grnd;
    if(ed->d_soi2l.magic_puddle < 0.0){
      ed->d_soi2l.magic_puddle = 0.0;
    }
  }

  ed->d_soi2l.qinfl = infil;
  if (puddle_energy_on() && infil > 0.0) {
    // Rain and run-on at max(Tair, 0 C); snow melt at 0 C (liquid reference h = 0);
    // puddle liquid (only present at Tair > 0 after updatePuddlePhase) at max(Tair, 0).
    const double h_liq = SHCLIQ * fmax(ed->d_atms.ta, 0.0);
    const double src = rnth + melt + runon_in_mm;
    const double h_src = (src > 0.0) ? (rnth * h_liq + runon_in_mm * h_liq) / src : 0.0;
    const double from_puddle = fmax(infil - infil_before_puddle, 0.0);
    const double from_src = infil - from_puddle;
    infil_h_spec = (from_src * h_src + from_puddle * h_liq) / infil;
  }

  // moss_water_scheme 1: the moss layer's own interception / drainage / rise / evaporation (mm/day)
  if (moss_water_scheme == 1) { mossWaterStep(fstsoill, infil, evap); }

  //Soil water dynamics at daily time step

  // root_water_up has MAX_SOI_LAY elements; the old bound (MAX_SOI_LAY+1) wrote one element
  // past the end of the array (into the following member, richards.num_al).
  for (int i=0; i<MAX_SOI_LAY; i++) {
    root_water_up[i] /= SEC_IN_DAY; // mm/day to mm/s
  }

  infil /= SEC_IN_DAY; // mm/day to mm/s
  evap /= SEC_IN_DAY;  // mm/day to mm/s

  // water drainage condition
  double baseflow = 1.0; // fraction of bottom drainage (free) into water system:
                         //  0 - 1 upon drainage condition

  if(cd->drainage_type == 1) { // 0: well-drained; 1: poorly-drained
    baseflow = 0.0;
  }

  //This prevents Richards from executing in a talik. In the case of
  // a closed talik, there should be no water exiting other than
  // transpiration, and in the case of an open talik, our equations
  // may need modification. 
  const bool moss_unfrozen = (ground->fstmossl == NULL || ground->fstmossl->frozen != 1);
  if(fstsoill->frozen != 1 && moss_unfrozen){
    richards.update(fstsoill, drainl, draindepth, baseflow,
                    ed->d_sois.watertab, root_water_up, evap,
                    infil, cd->cell_slope);
    ed->d_soi2l.qdrain += richards.qdrain;
    // Refs (B2): no published source; code bug (Richards::update early return, upstream 419a4eb3, fix commit 07f6c8d0); restores water mass conservation (continuity in Richards 1931, doi:10.1063/1.1745010).
    if ((richards_infil_fix == 1 || richards.guard_tripped) && richards.early_return) {   // bug R2 guard re-books too
      rebookUnappliedRichards(infil, evap); // Fix B2 (v5k); infil, evap in mm/s here
    } else
    { // Fix (c) (v5j), bookkeeping only: Richards applies uptake to fstsoill..drainl
      Layer* ul = fstsoill;
      while (ul != NULL && ul->isSoil && drainl != NULL && ul->indl <= drainl->indl) {
        int k = ul->solind - topind;
        if (k >= 0 && k < MAX_SOI_LAY) { uptake_applied[k] = 1.0; }
        ul = ul->nextl;
      }
    }

    for(int il=0; il<MAX_SOI_LAY; il++){
      ed->d_soi2l.layer_drain[il] = richards.layer_drain[il];
    }
    checkSoilLiquidWaterValidity(fstsoill, topind);
  }
  else{
    //No percolation. Add any infil back to ponding/qover
    //Soil evaporation is not removed from the soil in this branch; record it so the
    //reported evaporation can be limited to what was actually extracted.
    evap_unapplied_mm = evap * SEC_IN_DAY;
    // DRAFT (daily-structural 2/4): optional infiltration into frozen soil,
    // limited by ice impedance, pore space and refreezing (cold content).
    frozen_infil_mm = 0.0;
    if(frozen_infil_eice >= 0.0){
      double in_mm = fmax(infil, 0.0) * SEC_IN_DAY;
      double supply = in_mm + fmax(ed->d_soi2l.magic_puddle, 0.0);
      if(supply > 0.0){
        double fi = frozenInfiltration(fstsoill, supply);
        double from_today = fmin(fi, in_mm);
        ed->d_soi2l.magic_puddle = fmax(ed->d_soi2l.magic_puddle - (fi - from_today), 0.0);
        if(infil > 0.0){
          infil = (in_mm - from_today) / SEC_IN_DAY;
        }
        frozen_infil_mm = fi;
      }
    }
    if(infil > 0.0){
      infil *= SEC_IN_DAY;// -->mm/day
      //Add to ponding
      space_in_puddle = space_in_puddle_mm();
      add_to_puddle = fmin(space_in_puddle, infil);
      ed->d_soi2l.magic_puddle += add_to_puddle;
      infil -= add_to_puddle;
      // wetland (phase 3) run-on water-loss fix: upstream skipped this when run-on was on
      // (water deleted); the excess always leaves as surface runoff (pre-merge behaviour).
      ed->d_soi2l.qover += infil;
      ed->d_soi2l.qinfl = 0;
      infil_h_spec = 0.0;
      if (puddle_energy_on()) { updatePuddlePhase(); }
    }
    if(frozen_infil_eice >= 0.0){
      ed->d_soi2l.qinfl = frozen_infil_mm; // mm/day, DRAFT
    }
    if(weighted_veg_tran > 0){
      //Subtract transpiration from each layer
      currl = fstsoill;
      while(currl!=NULL && currl->isSoil){
        if(currl->frozen < 1){
          double uptake = root_water_up[currl->solind-topind] * SEC_IN_DAY;
          currl->liq -= uptake;
          int k = currl->solind - topind; // Fix (c) (v5j), bookkeeping only
          if (k >= 0 && k < MAX_SOI_LAY) { uptake_applied[k] = 1.0; }
        }
        currl = currl->nextl;
      }
      checkSoilLiquidWaterValidity(fstsoill, topind);
    }
  }
  // Option 2 (v5h): lateral drainage of thawed near-surface
  // organic layers (off unless org_drain_rate > 0). Same thawed-top condition
  // as the Richards branch above.
  if(org_drain_rate > 0.0 && fstsoill->frozen != 1
     && ground->fstmossl->frozen != 1){
    ed->d_soi2l.qdrain += orgLateralDrain();
  }
  //for moss layers excluded from hydrological process, match
  //water to first shallow layer.
  if (moss_water_scheme != 1) { // moss_water_scheme 1: the moss keeps its own water (mossWaterStep)
  currl = fstsoill->prevl;
  while (currl!=NULL && currl->isMoss) {
    double lwc = fstsoill->getVolLiq();
    currl->liq = currl->dz*(1.0-currl->frozenfrac) * lwc * DENLIQ;
    currl=currl->prevl;
  }
  }
  if(ed->d_soi2l.qdrain < 0){
   BOOST_LOG_SEV(glg, warn) << "qdrain is negative!";
  };
  if (puddle_energy_on()) { applyPuddleHeatToSoil(); }
}


// Option 2 (v5h): see ModelData::org_drain_rate.
// Refs: Quinton & Marsh 1999, doi:10.1002/(SICI)1099-1085(199911)13:16<2563::AID-HYP942>3.0.CO;2-D; Letts et al. 2000, doi:10.1080/07055900.2000.9649643; cf. CLM5 Tech Note sec. 2.7.4.
double Soil_Env::orgLateralDrain() {
  double total = 0.0;
  double rate = fmin(org_drain_rate, 1.0);
  Layer* currl = ground->fstshlwl;
  while(currl != NULL && currl->isSoil && currl->isOrganic
        && currl->z < org_drain_depth){
    if(currl->frozen == -1){
      double thre = currl->isHumic ? org_drain_thre_h : org_drain_thre_f;
      thre = fmin(fmax(thre, 0.0), currl->poro);
      double liq_re = fmax(thre * DENLIQ * currl->dz, currl->minliq);
      double excess = currl->liq - liq_re;
      if(excess > 0.0){
        double d = rate * excess;
        currl->liq -= d;
        total += d;
        if(currl->indl >= 0 && currl->indl < MAX_SOI_LAY){
          ed->d_soi2l.layer_drain[currl->indl] += d;
        }
      }
    }
    currl = currl->nextl;
  }
  return total;
}

double Soil_Env::getPenMonET(const double & ta, const double& vpd,
                             const double &irad, const double &rv,
                             const double & rh) {
  double et; // out , mmH2O/m2s= kgH2o/m2s
  double CP =1004.64 ; // specific heat capacity of dry air [J/kgK)
  double tk = ta+273.15;
  double pa = 101300;// pressure , Pa
  double rho = 1.292- (0.00428 * ta); // air density  kg/m3
  double EPS=0.6219; // ratio of mole weights
  double SBC= 5.67e-8; //Stefan-boltzmann constant W/m2K4
  /*resistance to raiative heat transfer through air*/
  double rr = rho * CP /(4.0 * SBC * tk* tk*tk);
  /* resistance to convective heat tranfer: rh*/
  /*resistance to latent heat transfer rv*/
  /*combined resistance to convectie and radiative heat transfer,
   * parallel resistances:rhr= (rh*rr)/(rh+rr)*/
  double rhr = (rh*rr)/(rh+rr);
  /*latent heat of vaporization as a function of ta*/
  double lhvap = 2.5023e6 -2430.54 *ta;
  double dt =0.2;
  double t1 = ta+dt;
  double t2 =ta-dt;
  /*saturated vapor pressure at t1, t2*/
  double pvs1 = 610.7 *exp(17.38 *t1/(239.+t1));
  double pvs2 = 610.7 *exp(17.38 *t2/(239.+t2));
  /*slope of pvs vs. T curve at T*/
  double slope = (pvs1-pvs2)/(t1-t2);
  /*evapotranspiration*/
  et = (slope*irad+ rho*CP *vpd/rhr)/((pa * CP *rv)/(lhvap*EPS *rhr)+slope);
  return et/lhvap;
};

double Soil_Env::getEvaporation(const double & dayl, const double &rad) {
  //dayl , dayl length  , hour
  //rad, radiation pass through vegetation, MJ/m2day
  double evap=0.;
  double tair = ed->d_atms.ta;
  double vpdpa = ed->d_atmd.vpd;
  double daylsec = dayl*3600;

  if (daylsec < 0.1) { //0.1 sec for mathematical purpose,
                       //  otherwise 'daytimerad' below will be 'inf'
    return 0.;
  }

  double daytimerad = rad*86400/daylsec; //w/m2
  /* correct conductances for temperature and pressure based on Jones (1992)
  with standard conditions assumed to be 20 deg C, 101300 Pa */
  double rcorr = 1.0/(pow((tair+273.15)/293.15, 1.75) );
  double rbl = 107 * rcorr;
  double pmet = getPenMonET( tair, vpdpa, daytimerad,rbl, rbl);
  double dsr = ed->d_atms.dsr;

  if (dsr<=1.0) {
    dsr=1.0;
  }

  double ratiomin =envpar.evapmin;
  evap = pmet *  daylsec;

  if(ed->d_v2g.rdrip + ed->d_v2g.rthfl+ ed->d_snw2soi.melt >= evap) {
    evap *=0.6;
  } else {
    /* calculate the realized proportion of potential evaporation
    as a function of the days since rain */
    double ratio =0.3/pow(dsr, 2.0) ;

    if(ratio<ratiomin) {
      ratio  = ratiomin;
    }

    evap *=ratio;
  }

  return evap;
};

//Heather March 2019 - new water table logic based on CLM5 documentation
//and FORTRAN code

double Soil_Env::getWaterTable(Layer* lstsoill) {
  double wtd = 0.0;
  if(ground->ststate==1 || ground->fstsoill->frozen==1){ //soil column is frozen, so no water table
    return wtd;
  }
  Layer* currl = lstsoill; // default is to start at the bottom

  //if column is partly thawed, just start at the lowest active layer
  // to avoid taliks
  if(ground->ststate== 0){
    currl = ground->fstfntl;
  }

  while(currl!=NULL && currl->isSoil){
    double dz_unfrozen = 0.0;//thickness of thawed part of the layer
    if(currl == ground->fstfntl){ //if top thaw front is in this layer, only use the dz above it
      dz_unfrozen = ground->frontsz[0] - currl->z; //this gets the proper thickness even if the middle of the layer is frozen (i.e. it has two fronts)
    }
    else{
      dz_unfrozen = currl->dz * (1-currl->frozenfrac);
    }
    //volumetric liquid of the relevant thawed part (only top thawed part if there are two fronts)
    double effliq = currl->liq * (dz_unfrozen/(currl->dz*(1-currl->frozenfrac))); //get liq in this unfrozen part of layer
    double volliq = effliq/DENLIQ/dz_unfrozen;

    //saturation of the thawed part
    double saturation = fmin(volliq/currl->poro, 1.0);

    //CLM 4.5 suggests the watertable is at the depth where
    //saturation reaches 0.90
    double sat_level = 0.90;
    if(saturation >= sat_level){
      //thawed part of this layer is fully saturated - move up to
      //find watertable
      currl = currl->prevl;
    } else {
      //saturation of this layer < 0.90, so watertable is below the
      //top of this layer. Interpolate within the thawed part of this layer
      //(for partly frozen or fully thawed bottom layer) or between between
      //currl and currl->nextl to find perched water table height.
      double nextl_sat = 1.0; //assume frozen or null or rock layers act saturated
      double m, b;
      if(currl->nextl != NULL && currl->frozen == -1 && !currl->nextl->isRock){
        //determine saturation of next layer
        double nextl_dz_unfrozen = currl->nextl->dz
            * (1-currl->nextl->frozenfrac);
        double nextl_volliq = currl->nextl->liq/DENLIQ/nextl_dz_unfrozen;
        nextl_sat = fmin(nextl_volliq/currl->nextl->poro, 1.0);
        m = (currl->nextl->z - currl->z)/(nextl_sat - saturation);
        b = currl->nextl->z - m * nextl_sat;
      }
      else{//current layer is partly frozen or next layer is null or rock
        m = dz_unfrozen/(nextl_sat - saturation);
        b = currl->z + dz_unfrozen - m * nextl_sat;
      }
      wtd = fmax(m * sat_level + b, 0.0);
      if(ground->fstfntl != NULL && wtd > ground->frontsz[0] && ground->frontstype[0] == -1){
        BOOST_LOG_SEV(glg, info) << "Water table depth is below thaw front; setting equal to thaw depth";
        wtd = ground->frontsz[0];
      }
      if(wtd > ground->lstsoill->z + ground->lstsoill->dz){ //wtd is in rock layer
        BOOST_LOG_SEV(glg, info) << "Water table depth is below soil column; setting equal to soil depth";
        wtd = ground->lstsoill->z + ground->lstsoill->dz;
      }
      return wtd;
    }
  }
  return wtd;
}

// DRAFT (daily-structural 2/4): infiltration of surface water into frozen
// soil layers (top shallow/moss layer frozen, Richards not run).
// Each layer passes at most 10^(-E*F_ice)*hksat (CLM5 eq. 7.37 / Swenson et al.
// 2012 impedance; min over the layers above). Water entering a layer below 0 C
// refreezes (added as ice, layer warmed by the latent heat, capped at 0 C), so
// absorption is limited by the layer's cold content and pore space; layers at or
// above 0 C take it as liquid. Water not absorbed returns to the surface.
// Returns mm infiltrated.
// Refs: Swenson et al. 2012, doi:10.1029/2012MS000165; CLM5 Tech Note eq. 2.7.48 (Omega = 6); see docs/daily-mode-REFERENCES.md.
double Soil_Env::frozenInfiltration(Layer* fstsoill, double supply_mm) {
  double absorbed = 0.0;
  double flux = supply_mm;   // mm/day reaching the current layer
  double qmax = 1.0e30;      // impedance-limited flux (mm/day)
  Layer* l = fstsoill;
  while(l != NULL && l->isSoil && flux > 1.0e-9){
    double fice = l->poro > 0. ? fmin(fmax(l->getVolIce() / l->poro, 0.0), 1.0) : 1.0;
    qmax = fmin(qmax, pow(10.0, -frozen_infil_eice * fice) * l->hksat * SEC_IN_DAY);
    flux = fmin(flux, qmax);
    double space = fmax(l->poro - l->getVolIce() - l->getVolLiq(), 0.0) * DENLIQ * l->dz;
    double take = fmin(flux, space);
    if(l->tem < 0.0){
      double hcap = l->getHeatCapacity() * l->dz; // J/m2/K
      double cold = hcap * (-l->tem) / LHFUS;     // mm that can refreeze
      take = fmin(take, cold);
      if(take > 0.0){
        l->ice += take;
        l->tem = fmin(l->tem + take * LHFUS / hcap, 0.0);
      }
    } else if(take > 0.0){
      l->liq += take;
    }
    absorbed += take;
    flux -= take;
    l = l->nextl;
  }
  return absorbed;
}

double Soil_Env::getRunoff(Layer* toplayer, Layer* drainl,
                           const double & rnth,const double & melt) {
  double runoff = 0.; // overland runoff
  double s, dz, por;
  double  thetai;
  double  thetal;
  double sums=0.;
  double ztot=0.;
  int numl =0;
  Layer* currl = toplayer;
  if (drainl == NULL || !toplayer->isSoil) {
    runoff = rnth+melt;
  } else {
    while (currl!=NULL) {
      por = currl->poro;
      dz = currl->dz;
      thetai = currl->getVolIce();
      thetal = currl->getVolLiq();
      s = (thetai + thetal)/por;
      s = fmin((double)s , 1.0);
      sums+=s * dz;
      ztot +=dz;
      currl=currl->nextl;
      numl++;

      if(numl>=drainl->solind) {
        break;
      }
    }
    double avgs = sums/ztot;
    //Water table depth
    double wtd = getWaterTable(ground->lstsoill);
    //Saturated fraction, from CLM3/Oleson 2004, equation 7.53
    double frasat = WFACT * min(1.0,exp(-wtd));
    //CLM3/Oleson 2004, equation 7.59.
    runoff = (frasat  + (1.-frasat)*pow((double)avgs, 4.) )
             * (rnth +melt); //So, unit same as "rainfall/snowmelt)"
  }
  return runoff;
}

/*! calculates the factor which provides controls from soil on transpiration
 *  Oleson, T. R., 2004
 *  */
double Soil_Env::getSoilTransFactor(double r_e_ij[MAX_SOI_LAY],
                                  Layer* fstsoill,
                                  const double rootfr[MAX_SOI_LAY]) {
  //TODO rename function? btran is not the soil trans factor,
  // r_e_i is
  double psimax, psi, psisat;
  //double rresis;
  double wilting_factor[MAX_SOI_LAY] = {0};
  double betaT_elements[MAX_SOI_LAY] = {0};
//  for(int il=0; il<MAX_SOI_LAY; il++){
//    wilting_factor[il] = 0.;
//    betaT_elements[il] = 0.;
//  }
  double betaT = 0.;
  psimax = envpar.psimax;
  int layind = -1;
  //double sumbtran = 0.;

  //Skipping moss layer(s)
  Layer * currl = fstsoill;
  while(currl->isMoss && currl->nextl != NULL){
    currl = currl->nextl;
  }

  while(currl!=NULL) {
    if(currl->isSoil) {
      layind++;

      if(currl->tem>=0.01) {
        psisat = currl->psisat;
        psi = dynamic_cast<SoilLayer*>(currl)->getMatricPotential();
        psi = fmax(psimax, psi);
        psi = fmin(psisat, psi);
        //CLM3 Equation 8.11
        wilting_factor[layind] = (psimax - psi)/(psimax + psisat);
        //rresis = (1.0 - psi/psimax)/(1.0 - psisat/psimax);
        //btran_elements is the individual pieces for the summation
        // in CLM3 Equation 8.10
        //rootfr uses a modified index because element 0 is for
        // the moss layer
        betaT_elements[layind] = rootfr[layind+1] * wilting_factor[layind];
        //sumbtran   += rootfr[sind] * rresis;
      }
      else {
        wilting_factor[layind] = 0;
        betaT_elements[layind] = 0;
      }
    }

    currl=currl->nextl;
  }

  //Summing for CLM3 Equation 8.10
  for(int il=0; il<MAX_SOI_LAY; il++){
    betaT += betaT_elements[il];
  }
  //Logging limit violations
  if(betaT < 0){//1.e-10){
    BOOST_LOG_SEV(glg, warn) << "BetaT is out of range";
  }

  //CLM3 Equation 7.83
  //Effective root fraction per PFT per layer
  for(int il=0; il<MAX_SOI_LAY; il++){

    if(betaT > 0){
      r_e_ij[il] = (rootfr[il+1] * wilting_factor[il]) / betaT;
    }
    else{
      r_e_ij[il] = 0;
    }

    if(r_e_ij[il] != r_e_ij[il]){
      BOOST_LOG_SEV(glg, warn) << "NaN in r_e_ij";
    }

  }

/*  if (sumbtran > 1.0) {
    for (int il=0; il<cd->d_soil.numsl; il++) {
      btran[sind] /= sumbtran;
    }
  }*/
  return betaT;
}

double Soil_Env::liqCapByIce(const Layer* l) {
  return fmax(0.0, (l->poro * l->dz - fmax(l->ice, 0.0) / DENICE) * DENLIQ);
}

void Soil_Env::checkSoilLiquidWaterValidity(Layer *topsoill, int topind){
  //Following logic from CLM 4.5 pg 176
  //First determine lowest active layer and fill needed arrays
  //(only active layers might have liquid water)
  double effminliq[MAX_SOI_LAY] ={0};
  double effmaxliq[MAX_SOI_LAY] = {0};
  Layer *currl = topsoill;
  Layer *last_active_layer = NULL;
  while(currl != NULL && currl->isSoil){
    if (currl->frozen == 0){
      last_active_layer = currl;
      break;
    };
    currl = currl->nextl;
  }
  if(last_active_layer == NULL){ //if the whole column is thawed
    last_active_layer = ground->lstsoill;
  }
  currl = topsoill;
  while(currl != NULL && currl->isSoil && currl->solind <= last_active_layer->solind){
    int ind = currl->solind;
    if(currl->frozen == 1 && thermal_solver == 1){
      // Option C (thermal_solver 1): a fully frozen cell still holds its freezing-curve (SJ2016)
      // unfrozen water, which belongs to the thermal state, not to the mobile water. Keep it inert:
      // no excess (effmax = liq) and no deficit (effmin = liq). With effmax = 0 here, a whole-column
      // freeze (no frozen == 0 layer, so last_active_layer = lstsoill) dumped all of it to
      // puddle/qover; the next thermal step re-made it from ice at fixed H (strong cooling, ice loss).
      effminliq[ind] = fmax(currl->liq, 0.0);
      effmaxliq[ind] = fmax(currl->liq, 0.0);
      currl = currl->nextl;
    }
    else if(currl->frozen == 1){
      effminliq[ind] = 0.0;
      effmaxliq[ind] = 0.0;
      if (currl->liq != currl->liq){ // check for NaNs
        BOOST_LOG_SEV(glg, warn) << "Soil layer " << currl->indl << " liquid is nan";
      }
      currl = currl->nextl;
    }
    else{
      if (currl->liq != currl->liq){ // check for NaNs
        BOOST_LOG_SEV(glg, warn) << "Soil layer " << currl->indl << " liquid is nan";
      }
      effminliq[ind] = currl->minliq * (1-currl->frozenfrac);
      effmaxliq[ind] = currl->maxliq * (1-currl->frozenfrac);
      if (frozen_liq_cap == 1 && currl->ice > 0.0) {
        // frozen_layer_liq_cap: liquid cannot exceed the pore space left by the ice volume
        effmaxliq[ind] = fmin(effmaxliq[ind], liqCapByIce(currl));
        effminliq[ind] = fmin(effminliq[ind], effmaxliq[ind]);
      }
      currl = currl->nextl;
    }
  }
  //Upward pass: redistribute excess water to layers above
  currl = last_active_layer;
  double excess_liq = 0;
  while(currl != NULL && currl->solind >= topind && currl->isSoil){
    int ind = currl->solind;
    if (currl->liq > effmaxliq[ind]){
      excess_liq = currl->liq - effmaxliq[ind];
      Layer *layer_above = currl->prevl;
      while(layer_above != NULL && layer_above->solind >=topind && excess_liq > 0){
        int ind2 = layer_above->solind;
        if(layer_above->liq < effmaxliq[ind2]){
          double space_for_liq = effmaxliq[ind2] - layer_above->liq;
          double sink_liq = fmin(space_for_liq, excess_liq);
          layer_above->liq += sink_liq;
          currl->liq -= sink_liq;
          excess_liq -= sink_liq;
        }
        layer_above = layer_above->prevl;
      }
    }
    //if that didn't disperse all water, dump excess to magic puddle or qover
    if (currl->liq > effmaxliq[ind]){
      double sink_liq = currl->liq - effmaxliq[ind];
      currl->liq -= sink_liq;
      double space_in_puddle = space_in_puddle_mm();
      double to_puddle = fmin(sink_liq, space_in_puddle);
      ed->d_soi2l.magic_puddle += to_puddle;
      sink_liq -= to_puddle;
      ed->d_soi2l.qover += sink_liq; // wetland (phase 3) run-on water-loss fix (see updateDailySM)
    }
    currl = currl->prevl;
  }

  //Downward pass: bring layers up to minliq by pulling from below
  currl = topsoill;
  double needed_liq = 0;
  while(currl != NULL && currl->solind <= last_active_layer->solind && currl->isSoil){
    if (currl->nextl != NULL) {
      if (currl->nextl->isSoil) {
        int ind = currl->solind;
        if (currl->liq < effminliq[ind]){
          needed_liq = effminliq[ind] - currl->liq;
          Layer *layer_below = currl->nextl;
          while(layer_below != NULL && layer_below->solind <= last_active_layer->solind && layer_below->solind>=0 && needed_liq >0){
            int ind2 = layer_below->solind;
            if(layer_below->liq > effminliq[ind2]){
              double avail_liq = layer_below->liq - effminliq[ind2];
              double take_liq = fmin(needed_liq, avail_liq);
              layer_below->liq -= take_liq;
              currl->liq += take_liq;
              needed_liq -= take_liq;
            }
            layer_below = layer_below->nextl;
          }
        }
        //if that didn't work, pull excess from qdrain, magic puddle, and/or
        //qover if possible
        if(currl->liq < effminliq[ind]){
          needed_liq = effminliq[ind] - currl->liq;
          //pull from magic puddle
          double take_liq = fmin(ed->d_soi2l.magic_puddle, needed_liq);
          currl->liq += take_liq;
          needed_liq -= take_liq;
          ed->d_soi2l.magic_puddle -= take_liq;
          //pull from qdrain
          take_liq = fmin(ed->d_soi2l.qdrain, needed_liq);
          currl->liq += take_liq;
          needed_liq -= take_liq;
          ed->d_soi2l.qdrain -= take_liq;
          //pull from qover
          take_liq = fmin(ed->d_soi2l.qover, needed_liq);
          currl->liq += take_liq;
          needed_liq -= take_liq;
          ed->d_soi2l.qover -= take_liq;
        }
      } // end nextl->isSoil
    } // end nextl != NULL
    currl = currl->nextl;

  }

  //Downward pass: bring bottom layer up to minliq by pulling from top down
  currl = last_active_layer;
  needed_liq = 0;
  int ind = currl->solind;
  if (currl->liq < effminliq[ind]){
    needed_liq = effminliq[ind] - currl->liq;
    Layer *layer_above = topsoill;
    //While modifying solind comparisons to avoid rock layer issues,
    // we skipped this because layer_above should never be rock. TODO:
    // check that this is reasonable to assume.
    while(layer_above != NULL && layer_above->solind < last_active_layer->solind && needed_liq >0){
      int ind2 = layer_above->solind;
      if(layer_above->liq > effminliq[ind2]){
        double avail_liq = layer_above->liq - effminliq[ind2];
        double take_liq = fmin(needed_liq, avail_liq);
        layer_above->liq -= take_liq;
        currl->liq += take_liq;
        needed_liq -= take_liq;
      }
      layer_above = layer_above->nextl;
    }
  }
  //if that didn't work, pull excess from qdrain, magic puddle, and/or
  //qover if possible
  if(currl->liq < effminliq[ind]){
    needed_liq = effminliq[ind] - currl->liq;
    //pull from magic puddle
    double take_liq = fmin(ed->d_soi2l.magic_puddle, needed_liq);
    currl->liq += take_liq;
    needed_liq -= take_liq;
    ed->d_soi2l.magic_puddle -= take_liq;
    //pull from qdrain
    take_liq = fmin(ed->d_soi2l.qdrain, needed_liq);
    currl->liq += take_liq;
    needed_liq -= take_liq;
    ed->d_soi2l.qdrain -= take_liq;
    //pull from qover
    take_liq = fmin(ed->d_soi2l.qover, needed_liq);
    currl->liq += take_liq;
    needed_liq -= take_liq;
    ed->d_soi2l.qover -= take_liq;
  }

  //Final check, force, and raise error
  currl = topsoill;
  while (currl != NULL and currl->solind <= last_active_layer->solind and currl->isSoil){
    ind = currl->solind;
    if (currl->liq != currl->liq){ // check for NaNs
      BOOST_LOG_SEV(glg, warn) << "Layer " << currl->indl << " liquid is nan";
    }
    if (currl->liq < effminliq[ind] || currl->liq > effmaxliq[ind]){
      if(currl->liq < effminliq[ind]){
        //too little liq, enforce limits; if difference is more than 1mm, raise error
        if((effminliq[ind] - currl->liq) > 1.0){
          BOOST_LOG_SEV(glg, warn) << "Layer " << currl->indl << " liquid forced up to minimum: difference "
                                  << effminliq[ind] - currl->liq << " mm";
        }
        floor_added_mm += effminliq[ind] - currl->liq; // demand that could not be supplied
        currl->liq =effminliq[ind];
      }
      else{
        //too much liq, enforce limits; if difference is more than 1mm, raise error
        if((currl->liq - effmaxliq[ind]) > 1.0){
          BOOST_LOG_SEV(glg, warn) << "Layer " << currl->indl << " liquid forced down to maximum: difference "
                                  << currl->liq - effmaxliq[ind] << " mm";
        }
        clamp_removed_mm += currl->liq - effmaxliq[ind]; // diagnostic only
        currl->liq = effmaxliq[ind];
      }
    }
    currl = currl->nextl;
  }
}

// refresh snow-soil 'ed' from double-linked layer matrix after
// Thermal/Hydrological processes are done
void Soil_Env::retrieveDailyTM(Layer* toplayer, Layer *lstsoill) {
  //first empty the 'ed' arrays: the reason is that NOT ALL will be
  //  refreshed below (e.g., layer is melted or burned)
  for (int i=0; i<MAX_SNW_LAY ; i++) {
    ed->d_snws.tsnw[i]  = MISSING_D;
    ed->d_snws.snwice[i]= MISSING_D;
    ed->d_snws.snwliq[i]= MISSING_D;
    ed->d_snwd.tcond[i] = MISSING_D;
  }

  for(int il =0; il<MAX_SOI_LAY; il++) {
    ed->d_sois.frozen[il]     = MISSING_I;
    ed->d_sois.frozenfrac[il] = MISSING_D;
    ed->d_sois.ts[il]  = MISSING_D;
    ed->d_sois.liq[il] = MISSING_D;
    ed->d_sois.ice[il] = MISSING_D;
    ed->d_soid.vwc[il] = MISSING_D;
    ed->d_soid.lwc[il] = MISSING_D;
    ed->d_soid.iwc[il] = MISSING_D;
    ed->d_soid.sws[il] = MISSING_D;
    ed->d_soid.aws[il] = MISSING_D;
    ed->d_soid.tcond[il] = MISSING_D;
    ed->d_soid.hcond[il] = MISSING_D;
  }

  for (int i=0; i<MAX_ROC_LAY ; i++) {
    ed->d_sois.trock[i]  = MISSING_D;
  }

  for (int i=0; i<MAX_NUM_FNT ; i++) {
    ed->d_sois.frontstype[i]  = MISSING_I;
    ed->d_sois.frontsz[i]     = MISSING_D;
  }

  //
  Layer * curr2=toplayer;
  int soilind = 0;
  double soldep   = 0.;
  double soltave  = 0.;
  double solicesum= 0.;
  double solliqsum= 0.;
  int snwind = 0;
  double snwdep  = 0.;
  double snwtave = 0.;
  int rockind = 0;

  while(curr2!=NULL) {
    if(curr2->isSoil) {
      ed->d_sois.frozen[soilind] = curr2->frozen;
      ed->d_sois.frozenfrac[soilind] = curr2->frozenfrac;
      ed->d_sois.ts[soilind]  = curr2->tem;
      ed->d_sois.liq[soilind] = curr2->liq;
      ed->d_sois.ice[soilind] = curr2->ice;
      ed->d_soid.vwc[soilind]= curr2->getVolWater();
      ed->d_soid.iwc[soilind]= curr2->getVolIce();
      ed->d_soid.lwc[soilind]= curr2->getVolLiq();
      ed->d_soid.sws[soilind]= curr2->getVolLiq()/curr2->poro;
      if (curr2->poro-curr2->getVolIce() < 0.00000000000001) {
        ed->d_soid.aws[soilind]          = 0.00000000000001;
      } else {
        ed->d_soid.aws[soilind]= curr2->getVolLiq()
                                 / (curr2->poro-curr2->getVolIce());  // FIX THIS: divide by zero when poro == getVolIce()!
      }
      ed->d_soid.tcond[soilind] = curr2->tcond;
      ed->d_soid.hcond[soilind] = curr2->hcond;
      // some cumulative variables for whole soil column
      soldep   += curr2->dz;
      soltave  += curr2->tem*curr2->dz;
      solicesum+= curr2->ice;
      solliqsum+= curr2->liq;
      soilind++;
    } else if (curr2->isSnow) {
      ed->d_snwd.tcond[snwind] = curr2->tcond;
      ed->d_snws.tsnw[snwind]  = curr2->tem;
      ed->d_snws.snwliq[snwind]= curr2->liq;
      ed->d_snws.snwice[snwind]= curr2->ice;
      snwdep  += curr2->dz;
      snwtave += curr2->tem*curr2->dz;
      snwind++;
    } else if (curr2->isRock) {
      ed->d_sois.trock[rockind] = curr2->tem;
      ed->d_soid.tbotrock = curr2->tem;
      rockind++;
    }

    curr2 = curr2->nextl;
    //if (curr2->indl>) break;
  }

  if (soldep > 0.) {
    ed->d_soid.tsave = soltave/soldep;
  }

  ed->d_soid.liqsum = solliqsum;
  ed->d_soid.icesum = solicesum;

  if (snwdep > 0.) {
    ed->d_snws.tsnwave = snwtave/snwdep;
  }

  ed->d_sois.draindepth = ground->draindepth;
}

void Soil_Env::setGround(Ground* grndp) {
  ground = grndp;
  stefan.setGround(grndp);
  tempupdator.setGround(grndp);
};

void Soil_Env::setCohortLookup(CohortLookup * chtlup) {
  chtlu =chtlup;
};

void Soil_Env::setCohortData(CohortData* cdp) {
  cd = cdp;
};

void Soil_Env::setEnvData(EnvData* edp) {
  ed = edp;
};

/////////////////////////////////////////////////////////////////////////
// The following codes NOT used

// Phase 3 v2 (runon_energy_mode 1): the puddle can freeze and thaw. Liquid cannot be below
// 0 C, so the puddle is taken to be in daily equilibrium with Tair. Latent heat is booked
// to the top soil (both solvers). Frozen puddle water cannot infiltrate.
bool Soil_Env::puddle_energy_on() const {
  return runon_energy_mode >= 1 && cd != NULL && cd->runon_status;
}

double Soil_Env::puddle_total_mm() const {
  const double liq = (ed != NULL) ? fmax(ed->d_soi2l.magic_puddle, 0.0) : 0.0;
  return liq + fmax(puddle_ice_mm, 0.0);
}

double Soil_Env::space_in_puddle_mm() const {
  return fmax(ponding_max_mm - puddle_total_mm(), 0.0);
}

void Soil_Env::updatePuddlePhase() {
  if (!puddle_energy_on() || ed == NULL) { return; }
  const double Tair = ed->d_atms.ta;
  double liq = fmax(ed->d_soi2l.magic_puddle, 0.0);
  double ice = fmax(puddle_ice_mm, 0.0);
  // The puddle sits on top of the soil and changes phase at Tair: a few cm of
  // ponded water freezes by losing heat to the cold air above it and melts with
  // air/radiation energy. Its latent heat is therefore exchanged with the
  // atmosphere (puddle_atm_Jm2, diagnostic), not with the soil. Booking it into
  // the top soil (E1r/E1t) put ~17 MJ/m2 of Lf into the soil every autumn and
  // kept the CMT06 column above 0 C (Ttop DJF +2 C, 5.4 m talik).
  if (Tair < 0.0 && liq > 0.0) {
    puddle_atm_Jm2 += liq * LHFUS;           // released to the atmosphere
    puddle_ice_mm = ice + liq;
    ed->d_soi2l.magic_puddle = 0.0;
  } else if (Tair > 0.0 && ice > 0.0) {
    puddle_atm_Jm2 -= ice * LHFUS;           // taken from the atmosphere to melt
    ed->d_soi2l.magic_puddle = liq + ice;
    puddle_ice_mm = 0.0;
  }
}

void Soil_Env::applyPuddleHeatToSoil() {
  if (!puddle_energy_on() || ground == NULL) { return; }
  // Solver 1: heat is applied in enthRemapWater (after the moisture window) so it is
  // booked in bwater. Solver 0 has no enthalpy budget: apply Lf as a temperature change now.
  if (thermal_solver == 1) { return; }
  if (puddle_heat_Jm2 == 0.0 && infil_h_spec == 0.0) { return; }
  const double Q = puddle_heat_Jm2 + infil_h_spec * fmax(ed->d_soi2l.qinfl, 0.0);
  applyHeatToNearSurfaceSoil(Q);
}

// Puddle freeze/thaw Lf used to be dumped entirely into fstsoill. On thin or
// dry organic layers that sent t_top to thousands of C (E0r/E1r, ~1% of days).
// Spread Q over the top ~0.3 m (daily conduction depth) in proportion to heat
// capacity; skip zero-capacity layers; if the window is empty, go deeper.
void Soil_Env::applyHeatToNearSurfaceSoil(double Q) {
  if (Q == 0.0 || ground == NULL || ground->fstsoill == NULL) { return; }
  const double ZWIN = 0.30;
  Layer* ls[MAX_SOI_LAY];
  double Cs[MAX_SOI_LAY];
  int n = 0;
  double z = 0.0, Ctot = 0.0;
  for (Layer* l = ground->fstsoill; l != NULL && l->isSoil && n < MAX_SOI_LAY; l = l->nextl) {
    const double C = (thermal_solver == 1)
      ? (enthLayerCs(l) + fmax(l->liq, 0.0) * SHCLIQ + fmax(l->ice, 0.0) * SHCICE)
      : (l->getHeatCapacity() * l->dz);
    if (C > 0.0) { ls[n] = l; Cs[n] = C; Ctot += C; n++; }
    z += l->dz;
    if (z >= ZWIN && Ctot > 0.0) { break; }
  }
  if (Ctot <= 0.0 || n == 0) { return; }
  for (int i = 0; i < n; ++i) {
    const double Qi = Q * Cs[i] / Ctot;
    if (thermal_solver == 1) {
      enthSetT(ls[i], enthLayerH(ls[i]) + Qi);
    } else {
      ls[i]->tem += Qi / Cs[i];
    }
  }
}

void Soil_Env::expelLayerIce(Layer* l, double mass_mm) {
  if (l == NULL || mass_mm <= 0.0) { return; }
  mass_mm = fmin(mass_mm, fmax(l->ice, 0.0));
  if (mass_mm <= 0.0) { return; }
  const double T = l->tem;
  l->ice = fmax(l->ice - mass_mm, 0.0);
  // Ice is leaving THIS layer: always pay Lf here (do not move unpaid ice
  // into the surface puddle — that strips deep ice at constant T and leaves
  // a talik, as in E1s). The mass becomes liquid at 0 C.
  if (thermal_solver == 1) {
    enthSetT(l, enthLayerH(l) - mass_mm * (LHFUS - SHCICE * T));
  } else {
    const double cap = l->getHeatCapacity() * l->dz;
    if (cap > 0.0) { l->tem -= mass_mm * (LHFUS - SHCICE * T) / cap; }
  }
  // keep_expelled_water: everything goes to the expelled pool; keepExpelledWater puts it into the
  // soil first, then the puddle, then qover.
  const double to_p = keep_expelled_active() ? 0.0 : fmin(mass_mm, space_in_puddle_mm());
  if (ed != NULL) { ed->d_soi2l.magic_puddle += to_p; }
  const double remain = mass_mm - to_p;
  if (remain > 0.0) {
    ground->expelled_water_mm += remain;
    ground->expelled_zm_mm += remain * (l->z + 0.5 * l->dz);   // keep_expelled_water only
  }
}

// wetland.keep_expelled_water = 1 (Elchin 2026-11-11), poorly drained wetland cohorts only (cd->is_wetland,
// i.e. wetland.enabled and a wetland CMT, since 2026-11-12; drainage_type 1,
// where Richards lateral drainage is already off). Water expelled by freeze expansion beyond the
// pore space or squeezed out of a shrinking organic layer stays in the cell instead of leaving as
// qdrain. It goes into the soil layers that are not fully frozen (frozen != 1), nearest to the
// mass-weighted source depth first, each up to min(free pore space, maxliq (1 - frozenfrac) - liq);
// what does not fit goes to the puddle (up to its capacity) and then to qover (booked after the
// runoff step of updateDailySM, which resets qover).
// Energy: with thermal_solver 1 every source already left the water as 0 C liquid and paid the
// difference in the source layer (expelLayerIce; Ground organic shrink with
// pay_expelled_enthalpy), so the water enters the enthRemapWater window as an inflow at h = 0 and
// column enthalpy is conserved. Solver 0: the mass is added with no energy, as solver-0
// infiltration.
bool Soil_Env::keep_expelled_active() const {
  // wetland cohorts only (wetland CMT, wetland.enabled), poorly drained (Elchin 2026-11-12)
  return keep_expelled_water == 1 && cd != NULL && cd->is_wetland && cd->drainage_type == 1;
}

void Soil_Env::keepExpelledWater() {
  double M = fmax(ground->expelled_water_mm, 0.0);
  if (M <= 0.0) { return; }
  const double zsrc = ground->expelled_zm_mm / M;
  std::vector<std::pair<double, Layer*> > cand;
  for (Layer* l = ground->fstshlwl; l != NULL && l->isSoil; l = l->nextl) {
    if (l->isRock || l->frozen == 1) { continue; }
    cand.push_back(std::make_pair(fabs(l->z + 0.5 * l->dz - zsrc), l));
  }
  std::stable_sort(cand.begin(), cand.end(),
                   [](const std::pair<double, Layer*>& a, const std::pair<double, Layer*>& b) { return a.first < b.first; });
  for (size_t i = 0; i < cand.size() && M > 0.0; ++i) {
    Layer* l = cand[i].second;
    const double ice = fmax(l->ice, 0.0), liq = fmax(l->liq, 0.0);
    const double pore = fmax(l->poro * DENLIQ * l->dz - liq - ice * DENLIQ / DENICE, 0.0);
    const double cap = fmax(l->maxliq * (1.0 - l->frozenfrac) - liq, 0.0);
    const double add = fmin(M, fmin(pore, cap));
    if (add > 0.0) { l->liq += add; M -= add; kept_soil_mm += add; }
  }
  if (M > 0.0) {
    const double to_p = fmin(M, space_in_puddle_mm());
    ed->d_soi2l.magic_puddle += to_p; kept_puddle_mm += to_p; M -= to_p;
  }
  // the qover part is added to qover in updateDailySM after the runoff step (which resets qover)
  if (M > 0.0) { kept_qover_mm += M; }
}

void Soil_Env::settleExpelledWater() {
  // Kept for the header API; solver 0 uses the legacy qdrain path.
  ed->d_soi2l.qdrain += ground->expelled_water_mm;
  ground->expelled_water_mm = 0.0;
}

/*when soil column is frozen and there is snowmelt, assume that infiltration
 * will saturate first 3 layers (change to all organic layers and first
 * layer mineral
 */
double Soil_Env::getInflFrozen(Layer *fstnoinfil, const double &  rnth,
                               const double & melt) {
  double infilf;
  double totinfl =rnth +melt;
  double tempinfl;
  infilf=0.;
  // determine the last layer
  Layer * currl = fstnoinfil;

  while(currl->indl<=fstnoinfil->indl && totinfl>0) {
    if(currl->isSnow) {
      break;
    }

    if(currl->frozen==0) {
      if(totinfl>(currl->maxice - currl->ice-currl->liq)
         && (currl->maxice - currl->ice-currl->liq)>0 ) {

        tempinfl = (currl->maxice - currl->ice- currl->liq);
        totinfl -=tempinfl;
        infilf +=  tempinfl;
        double leftinfl = updateLayerTemp5Lat(currl, tempinfl);
        currl->ice += (tempinfl - leftinfl) ;
        currl->liq += leftinfl;
        // change temperature by phase change
      } else if((currl->maxice - currl->ice-currl->liq)>0) {
        tempinfl =totinfl;
        totinfl -=tempinfl;
        infilf +=  tempinfl;
        double leftinfl = updateLayerTemp5Lat(currl, tempinfl);
        currl->ice += (tempinfl-leftinfl);
        currl->liq += leftinfl;
      }
    } else if(currl->frozen==1) { // totally frozen
      if(totinfl>(currl->maxice - currl->ice-currl->liq)
         && (currl->maxice - currl->ice-currl->liq)>0) {
        tempinfl = (currl->maxice - currl->ice -currl->liq);
        totinfl -=tempinfl;
        infilf +=  tempinfl;
        double leftinfl =  updateLayerTemp5Lat(currl, tempinfl);
        currl->ice += (tempinfl - leftinfl) ;
        currl->liq += leftinfl;
        // change temperature by phase change
      } else if ((currl->maxice - currl->ice)>0) {
        tempinfl =totinfl;
        totinfl -=tempinfl;
        infilf +=  tempinfl;
        double leftinfl =    updateLayerTemp5Lat(currl, tempinfl);
        currl->ice += (tempinfl-leftinfl);
        currl->liq += leftinfl;
      }
    } else if (currl->frozen ==-1) { //unfrozen
      //fill the layer until saturated
      if(currl->ice>0) {
        currl->liq +=currl->ice;
        currl->ice =0.;
      }

      if(totinfl > currl->maxliq -currl->liq && currl->maxliq -currl->liq>0) {
        tempinfl = (currl->maxliq - currl->liq);
        totinfl -=tempinfl;
        infilf +=  tempinfl;
        currl->liq += tempinfl;
      } else if(currl->maxliq -currl->liq>0) {
        tempinfl =totinfl;
        totinfl -=tempinfl;
        infilf +=  tempinfl;
        currl->liq += tempinfl;
      }
    }

    currl=currl->prevl;

    if(currl==NULL) {
      break;
    }
  }

  return infilf;
};

double  Soil_Env::updateLayerTemp5Lat(Layer* currl, const double & infil) {
  double extraliq =infil;
  int frozen = currl->frozen;

  if(frozen==1 || frozen ==0) { //frozen or partly frozen;
    double tem = currl->tem;
    //SoilLayer* sl = dynamic_cast<SoilLayer*>(currl);
    double vhp = currl->getHeatCapacity();
    double heatprovide = infil * 3.34e5; // provide latent heat
    double heatneed = fabs(tem) * vhp * currl->dz; //needed heat for increasing
                                                   //temperature from minus
                                                   //to zero
    if(heatprovide >=heatneed) {
      currl->tem =0.;
      extraliq = (heatprovide -heatneed)/3.34e5;
    } else {
      if(currl->tem<0) { // a double check
        currl->tem += heatprovide/(vhp *currl->dz);
      }

      extraliq =0.;
    }
  };

  return extraliq;
};




// moss_water_scheme 1 (include/MossDyn.h mossdyn::water_step). Called in updateDailySM before Richards with
// infiltration and soil evaporation in mm/day. Moves only liquid: rain/melt into the moss, moss liquid into
// the soil infiltration, top-soil liquid into the moss (capillary rise to the Chadburn et al. 2015 Eq. 1
// equilibrium), moss liquid to soil evaporation. The enthalpy of every moved kg is booked by the water-window
// remap (enthRemapWater, thermal_solver 1); the enthalpy solver freezes / thaws the moss water.
// Refs: Chadburn et al. 2015, doi:10.5194/gmd-8-1493-2015 (Eq. 1); Beringer et al. 2001, doi:10.1016/S0168-1923(01)00271-0 (moss b, psi_sat, theta_sat).
void Soil_Env::mossWaterStep(Layer* fib, double& infil, double& evap) {
  moss_wd = MossWaterDiag();
  Layer* m = ground->fstmossl;
  if (m == NULL || !m->isMoss || fib == NULL || fib == m || !fib->isSoil) { return; }
  SoilLayer* fs = dynamic_cast<SoilLayer*>(fib);
  const double tsat = (moss_thetasat > 0.0) ? fmin(moss_thetasat, (double)m->poro) : (double)m->poro;
  const bool fib_thawed = (fs != NULL && fib->frozen == -1 && fib->tem > 0.0);
  double theq = tsat;                       // top soil frozen: the moss only holds up to theta_sat
  if (fib_thawed) {
    const double psi_m = fmax(-fs->getMatricPotential() / 1000.0, 0.0);   // mm (negative) -> m suction
    theq = mossdyn::theta_eq(psi_m, tsat, moss_psisat, moss_bsw);
  }
  mossdyn::WaterIn w;
  w.liq = fmax(m->liq, 0.0); w.ice = fmax(m->ice, 0.0); w.dz = m->dz; w.poro = m->poro; w.thetasat = tsat;
  w.theq = theq; w.minliq = fmax(m->minliq, 0.0); w.infil = infil; w.evap = evap;
  w.fib_avail = fib_thawed ? fmax(fib->liq - fib->minliq, 0.0) : 0.0;
  w.active = (m->frozen != 1);
  const double w0 = fmax(m->liq, 0.0) + fmax(m->ice, 0.0) + fib->liq;
  const mossdyn::WaterOut o = mossdyn::water_step(w);
  m->liq = o.liq;
  fib->liq -= o.rise;
  infil += o.drain - o.intercept;
  evap -= o.evap;
  double frzin = 0.0;
  const double qover0 = fmax(ed->d_soi2l.qover, 0.0);
  if (m->frozen == 1 && infil + qover0 > 0.0) {
    // frozen moss: today's surface water (infiltration, then the surface runoff getRunoff split off because the
    // ground is frozen) refreezes in the moss as far as pore space and cold content allow (the enthalpy water
    // remap books the inflow; the next enthalpy step releases its latent heat); the rest ponds / runs off as before
    const double hcap = enthLayerCs(m) + fmax(m->liq, 0.0) * SHCLIQ + fmax(m->ice, 0.0) * SHCICE;
    frzin = mossdyn::refreeze_take(infil + qover0, m->dz, m->poro, m->liq, m->ice, hcap, m->tem, infil_h_spec, LHFUS);
    const double from_infil = fmin(frzin, fmax(infil, 0.0));
    m->ice += frzin; infil -= from_infil; ed->d_soi2l.qover -= frzin - from_infil;
    moss_wd.frz_runoff = frzin - from_infil;
  }
  const double w1 = fmax(m->liq, 0.0) + fmax(m->ice, 0.0) + fib->liq;
  const double resid = (w1 - w0) - (o.intercept + frzin - o.drain - o.evap);
  moss_wd.theq = theq; moss_wd.intercept = o.intercept; moss_wd.drain = o.drain; moss_wd.rise = o.rise;
  moss_wd.evap = o.evap; moss_wd.resid = resid; moss_wd.frzin = frzin;
  moss_resid_max = fmax(moss_resid_max, fabs(resid));
  if (fabs(resid) > 1.0e-9 && moss_resid_warn < 5) {
    moss_resid_warn++;
    std::cerr << "WARNING: moss_water_scheme 1: moss water residual " << resid << " kg/m2" << std::endl;
  }
}
