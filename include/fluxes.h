/*
 * \file
 * defines struct for fluxes between atmosphere, vegetation, land(snow and soil)
 */
#ifndef FLUXES_H_
#define FLUXES_H_

#include <limits>

#include "cohortconst.h"
#include "layerconst.h"
#include "errorcode.h"

// for water
struct lnd2atm_env {
  double eet;
  double pet;
  lnd2atm_env() : eet(UIN_D), pet(UIN_D) {}
};

struct lnd2atm_bgc {
  double nep;
  lnd2atm_bgc() : nep(UIN_D) {}
};

struct atm2lnd_env { //NOTE: land includes both veg and ground
  // water
  double prec;  // mm
  double snfl;  // mm
  double rnfl;  // mm
  // energy
  double nirr;  //  W/m2
  double par;   //  W/m2
  
  atm2lnd_env() : prec(UIN_D), snfl(UIN_D), rnfl(UIN_D), nirr(UIN_D), par(UIN_D)
  {}

};

struct atm2veg_env {
  // water
  double rnfl;
  double snfl;

  double rinter;
  double sinter;

  // radiation
  double swdown; // non-reflected (short-wave) solar radiation: W/m2
  double swinter; // intercepted (short-wave) solar radiation: W/m2
  double pardown; // non-reflected PAR: W/m2
  double parabsorb; // absorbed PAR: W/m2

  atm2veg_env() : rnfl(UIN_D), snfl(UIN_D), rinter(UIN_D), sinter(UIN_D),
                  swdown(UIN_D), swinter(UIN_D),pardown(UIN_D),
                  parabsorb(UIN_D) {}
  
};

struct atm2veg_bgc {
  // carbon
  double ingppall; // gpp not limited by nitrogen availability
  double ingpp[NUM_PFT_PART];

  double gppall;
  double gpp[NUM_PFT_PART];

  double innppall;
  double innpp[NUM_PFT_PART];

  double nppall;
  double npp[NUM_PFT_PART];

  atm2veg_bgc() : ingppall(UIN_D),gppall(UIN_D),innppall(UIN_D),nppall(UIN_D) {
    for (int i = 0; i < NUM_PFT_PART; ++i) {
      ingpp[i] = UIN_D;
      gpp[i]   = UIN_D;
      innpp[i] = UIN_D;
      npp[i]   = UIN_D;
    }
  }
};

struct veg2atm_env {
  //water
  double tran; // mm/day
  double evap; // mm/day
  double tran_pet; // mm/day
  double evap_pet; // mm/day

  double sublim; // mm/day

  // v5l (nv_rain_surface = 1): evaporation of rain held on the moss/lichen
  // surface (non-vascular "interception"), booked apart from canopy 'evap'.
  // Always 0 when the switch is off. mm/day
  double evap_moss;

  //energy
  double swrefl; // W/m2: reflected solar radiation

  veg2atm_env() : tran(UIN_D), evap(UIN_D), tran_pet(UIN_D), evap_pet(std::numeric_limits<double>::signaling_NaN()),
                  sublim(UIN_D), evap_moss(0.0), swrefl(UIN_D) {}
  
};

struct veg2atm_bgc {
  //carbon
  double rmall;// maintainance respiration
  double rm[NUM_PFT_PART];

  double rgall; // growth respiration;
  double rg[NUM_PFT_PART];

  veg2atm_bgc() : rmall(UIN_D), rgall(UIN_D) {
    for (int i = 0; i < NUM_PFT_PART; ++i) {
      rm[i] = UIN_D;
      rg[i] = UIN_D;
    }
  }

};

struct veg2gnd_env {
  // water
  double rthfl; // rain throughfall
  double sthfl; // snow throughfall
  double rdrip; // rain drip
  double sdrip; // snow drip

  // radiation throught fall
  double swthfl;// shortwave W/m2
  
  veg2gnd_env() : rthfl(UIN_D), sthfl(UIN_D), rdrip(UIN_D),
                 sdrip(UIN_D), swthfl(UIN_D) {}

};

struct veg2soi_bgc {
  //
  double rtlfalfrac[MAX_SOI_LAY]; //root mortality vertical distribution

  // carbon
  double d2wdebrisc; // dead standing C to ground debris
  double ltrfalcall; //excluding moss/lichen mortality
  double mossdeathc; // moss/lichen mortality
  double ltrfalc[NUM_PFT_PART];

  // nitrogen
  double d2wdebrisn; // dead standing N to ground debris
  double ltrfalnall; //excluding moss/lichen mortality
  double mossdeathn; // moss/lichen mortality
  double ltrfaln[NUM_PFT_PART];

  veg2soi_bgc() : d2wdebrisc(UIN_D), ltrfalcall(UIN_D), mossdeathc(UIN_D),
                 d2wdebrisn(UIN_D), ltrfalnall(UIN_D), mossdeathn(UIN_D) {
  
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      rtlfalfrac[i] = UIN_D;
    }
    for (int i = 0; i < NUM_PFT_PART; ++i) {
      ltrfalc[i] = UIN_D;
      ltrfaln[i] = UIN_D;
    }
  }

};

struct soi2veg_bgc {
  // nitrogen

  double innuptake;
  double lnuptake;
  double snuptakeall;
  double snuptake[NUM_PFT_PART];

  double nextract[MAX_SOI_LAY]; //all root N extraction from each soil layer
  double norguptake;                 // NORG: organic N uptake (incl. organic debt repayment), g/m2/time
  double nextract_org[MAX_SOI_LAY];  // NORG: organic N extraction from each soil layer (soil ORGN)

  soi2veg_bgc() : innuptake(UIN_D), lnuptake(UIN_D), snuptakeall(UIN_D), norguptake(0.0) {
    for (int i = 0; i < MAX_SOI_LAY; ++i) { nextract_org[i] = 0.0; }
    for (int i = 0; i < NUM_PFT_PART; ++i) {
      snuptake[i] = UIN_D;
    }
    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      nextract[i] = UIN_D;
    }
  }

};

struct veg2veg_bgc {
  //nitrogen
  double nmobilall; //N allocation from labile-N pool to tissue pool when needed
  double nmobil[NUM_PFT_PART];

  double nresorball; //N resorbation into labile-N pool when litter-falling
  double nresorb[NUM_PFT_PART];

  veg2veg_bgc() : nmobilall(UIN_D), nresorball(UIN_D) {
    for (int i = 0 ; i < NUM_PFT_PART; ++i) {
      nmobil[i] = UIN_D;
      nresorb[i] = UIN_D;
    }
  }

};

struct soi2lnd_env {
  double qinfl; // infiltration water
  double qover;
  double qdrain;
  double layer_drain[MAX_SOI_LAY];
  double magic_puddle;//This is an artificial construct to prevent
                      // losing too much water to runoff.
  soi2lnd_env(): qinfl(UIN_D), qover(UIN_D), qdrain(UIN_D),
                 magic_puddle(UIN_D) {
    for(int il=0; il<MAX_SOI_LAY; il++){
      layer_drain[il] = UIN_D;
    }
  }
};

struct soi2lnd_bgc {
  double doclost; //DOC lost

  // nitrogen
  double avlnlost; // N leaching
  double orgnlost; // N loss with DOC

  soi2lnd_bgc(): doclost(UIN_D), avlnlost(UIN_D), orgnlost(UIN_D) {}
};


struct soi2atm_env {
  double evap;
  double evap_pet;
  double swrefl;
  soi2atm_env(): evap(UIN_D), evap_pet(std::numeric_limits<double>::signaling_NaN()), swrefl(UIN_D) {}
};

struct soi2atm_bgc {
  double rhwdeb; //rh from wood debris

  double rhrawc[MAX_SOI_LAY];
  double rhsoma[MAX_SOI_LAY];
  double rhsompr[MAX_SOI_LAY];
  double rhsomcr[MAX_SOI_LAY];

  double rhrawcsum;
  double rhsomasum;
  double rhsomprsum;
  double rhsomcrsum;

  double ch4efflux;
  double ch4efflux_ebul;
  double ch4effdiff; //Efflux from diffusion
  double ch4_oxid[MAX_SOI_LAY];

  double ch4_oxid_sum;

  double ch4_transport[MAX_SOI_LAY][NUM_PFT];

  double rhsom;  //RH for soil organic matter
  
  soi2atm_bgc(): rhwdeb(UIN_D), rhrawcsum(UIN_D),
                 rhsomasum(UIN_D), rhsomprsum(UIN_D), rhsomcrsum(UIN_D),
                 ch4efflux(UIN_D), ch4effdiff(UIN_D), ch4_oxid_sum(UIN_D) {

    for (int i = 0; i < MAX_SOI_LAY; ++i) {
      rhrawc[i] = UIN_D;
      rhsoma[i] = UIN_D;
      rhsompr[i] = UIN_D;
      rhsomcr[i] = UIN_D;
      ch4_oxid[i] = UIN_D;
      for(int ip=0; ip<NUM_PFT; ip++){
        ch4_transport[i][ip] = UIN_D;
      }
    }
  }
  
};

struct snw2atm_env {
  double sublim;
  double swrefl;
  snw2atm_env(): sublim(UIN_D), swrefl(UIN_D){}
};

struct snw2soi_env {
  double melt;
  snw2soi_env(): melt(UIN_D){}
};

struct atm2soi_bgc {
  double orgcinput;
  double orgninput;
  double avlninput;
  double bnf;      // v5q: biological N fixation, total (g/m2/time), 0 when bnf_scheme = 0
  double bnfveg;   // v5q Phase 2: part of bnf delivered to plant labile N (0 unless bnf_to_plant = 1)
  atm2soi_bgc(): orgcinput(UIN_D), orgninput(UIN_D), avlninput(UIN_D), bnf(UIN_D), bnfveg(UIN_D) {}
};

struct soi2soi_bgc {
  double netnminsum;
  double nimmobsum;

  double netnmin[MAX_SOI_LAY];
  double nimmob[MAX_SOI_LAY];

  double ch4_diff[MAX_SOI_LAY];
  double ch4_ebul[MAX_SOI_LAY];

  //ch4 production
  double ch4_rawc[MAX_SOI_LAY];
  double ch4_soma[MAX_SOI_LAY];
  double ch4_sompr[MAX_SOI_LAY];
  double ch4_somcr[MAX_SOI_LAY];

  soi2soi_bgc() : netnminsum(UIN_D), nimmobsum(UIN_D) {
    for (int il = 0; il < MAX_SOI_LAY; ++il) {
      netnmin[il] = UIN_D;
      nimmob[il] = UIN_D;
      ch4_diff[il] = UIN_D;
      ch4_ebul[il] = UIN_D;
      ch4_rawc[il] = UIN_D;
      ch4_soma[il] = UIN_D;
      ch4_sompr[il] = UIN_D;
      ch4_somcr[il] = UIN_D;
    }
  }
  
};

struct atm2soi_fir {
  double orgn;
  atm2soi_fir(): orgn(UIN_D){}
};

struct soi2atm_fir {
  double orgc;
  double orgn;
  soi2atm_fir(): orgc(UIN_D), orgn(UIN_D) {}
};

struct veg2atm_fir {
  double orgc;
  double orgn;
  veg2atm_fir(): orgc(UIN_D), orgn(UIN_D) {}
};

struct veg2soi_fir {
  double abvc;
  double abvn;
  double blwc;
  double blwn;
  veg2soi_fir(): abvc(UIN_D), abvn(UIN_D), blwc(UIN_D), blwn(UIN_D) {}

};

struct veg2dead_fir{
  double vegC;
  double strN;
  veg2dead_fir(): vegC(UIN_D), strN(UIN_D) {}
};

// ---- RTS / thermokarst (port of rts-regrow; used only with model_settings.thermokarst = 1)
struct atm2soi_thermokarst {
  double orgn;
  atm2soi_thermokarst(): orgn(0.0){}
};

struct soi2atm_thermokarst {
  double orgc;
  double orgn;
  soi2atm_thermokarst(): orgc(0.0), orgn(0.0) {}
};

struct veg2atm_thermokarst {
  double orgc;
  double orgn;
  veg2atm_thermokarst(): orgc(0.0), orgn(0.0) {}
};

struct veg2soi_thermokarst {
  double abvc;
  double abvn;
  double blwc;
  double blwn;
  veg2soi_thermokarst() : abvc(0.0), abvn(0.0), blwc(0.0), blwn(0.0) {}
};

struct veg2dead_thermokarst{
  double vegC;
  double strN;
  veg2dead_thermokarst() : vegC(0.0), strN(0.0) {}
};

// RTS/thermokarst lateral export (mudflow) of C and N out of the cell
struct soi2lat_thermokarst {
  double orgc; // soil organic C + woody debris exported laterally (g/m2)
  double orgn;
  double vegc; // removed vegetation C exported laterally (g/m2)
  double vegn;
  soi2lat_thermokarst(): orgc(0.0), orgn(0.0), vegc(0.0), vegn(0.0) {}
};

#endif /*FLUXES_H_*/

