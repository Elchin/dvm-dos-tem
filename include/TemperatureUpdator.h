/*
 * TemperatureUpdator.h
 *
 *  Created on: 2011-8-18
 *      Author: yis
 */

#ifndef TEMPERATUREUPDATOR_H_
#define TEMPERATUREUPDATOR_H_

#include <cmath>

#include "Ground.h"
#include "Layer.h"
#include "SnowLayer.h"
#include "SoilLayer.h"

#include "physicalconst.h"
#include "errorcode.h"
#include "layerconst.h"

#include "EnvData.h"
#include "CrankNicholson.h"

class TemperatureUpdator {
public:
  // front_null_guard (DEFAULT 1 = on; 0 = legacy): see ModelData.h. front_null_events counts fallbacks.
  int front_null_guard = 1;
  long front_null_events = 0;
  TemperatureUpdator();
  ~TemperatureUpdator();

  int itsumall;

  // Energy-closure diagnostic (model_settings.energy_diag, default 0 = off; output only, never
  // feeds back): when edg_on, the accepted solver sub-steps add the heat flux through the
  // virtual TOP boundary node (edg_top, J/m2, + = into the column) and the virtual BOTTOM node
  // (edg_bot, J/m2, + = into the column from below) using the solver's own conductances, time
  // centred (Crank-Nicolson): F*dt = cn_b * 0.5*((Tb - T1_old) + (Tb - T1_new)) * dt.
  // edg_topv / edg_botv: solver index of the virtual top / bottom node of the current solve
  // (-1 when that solve is bounded by a front layer instead).
  int edg_on = 0;
  double edg_top = 0.0, edg_bot = 0.0;
  int edg_topv = -1, edg_botv = -1;

  //update temperatures for valid layers
  void updateTemps(const double & tdrv, Layer *frontl, Layer *backl,
                   Layer *fstsoill, Layer* fstfntl, Layer*lstfntl,
                   const double & timestep, const bool & meltsnow);

  //update temperatures for invalid layers
  void  interpolate4Invalid(Layer* frontl, const double& tdrv);

  //adjust temperatures based on the frozen state of layer
  void adjustTempsWithFrozenState(Layer* frontl);

  void  setGround(Ground* groundp);

private:

  double zerodegc;
  double mindzlay;
  double timestep;

  // for updating temperatures
  double s[MAX_GRN_LAY+2];
  double e[MAX_GRN_LAY+2];
  double cn[MAX_GRN_LAY+2];
  double cap[MAX_GRN_LAY+2];
  double tca[MAX_GRN_LAY+2];
  double hca[MAX_GRN_LAY+2];

  double t[MAX_GRN_LAY+2];
  double dx[MAX_GRN_LAY+2];

  double tld[MAX_GRN_LAY+2];
  double tid[MAX_GRN_LAY+2];
  double tis[MAX_GRN_LAY+2];
  double tii[MAX_GRN_LAY+2];
  double tit[MAX_GRN_LAY+2];
  int type[MAX_GRN_LAY+2];


  double ttole;   /*! tolerance of difference*/

  double tleft;  /*! the amount of time left for update (day)*/
  double tmld;  /*!the last determined time, short for time-last-determined*/
  bool upperTemps5FrontUpdated;/*! whether the time step has been changed for last factional time step */

  int itsum;
  int itsumabv;
  int itsumblw;
  double tstep;

  bool tschanged;

  double TSTEPMAX;
  double TSTEPMIN;
  double TSTEPORG;   /* the original time step*/

  CrankNicholson cns;
  Ground *ground;

  void warn_bad_tld(const int idx);


  void processColumnNofront(Layer* frontl,
                            const double & tdrv, const bool & meltsnow);

  void processAboveFronts(Layer* frontl, Layer*fstfntl, const double & tdrv,
                          const bool & meltsnow);
  void processBelowFronts(Layer*lstfntl,
                          const bool &setfntl);
  void processBetweenFronts(Layer*fstfntl, Layer*lstfntl, int fstfntindex,
                            const bool &setfntl);

  void iterate(const int &startind, const int &endind);
  int updateOneTimeStep(const int &startind, const int & endind);
  int updateOneIteration(const int &startind, const int & endind);


};

#endif /* TEMPERATUREUPDATOR_H_ */
