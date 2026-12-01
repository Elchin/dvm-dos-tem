#ifndef BAGEQ_H_
#define BAGEQ_H_
/* BAGEQ (section 80): default-off, output-only diagnostic (model_settings.bageq_diag 1): per-layer monthly gross N mineralisation from
 * SOM decomposition, microbial N immobilisation, and their net, i.e. the "buried-bag equivalent" net N mineralisation: before plant
 * N uptake (inorganic or NORG), leaching, BNF and litter-fall N input, none of which is part of Soil_Bgc::getNetmin.
 *
 * The model's net mineralisation per layer is  netnmin = (a - b) * rh * s,  a = ORGN/C (pool N:C), b = micbnup * nimmob * decay,
 * rh = decomposed C (thaw-share weighted when thawfrac_decomp 1), s = a*nmincnsoil if (a-b)*rh >= 0 else (C/ORGN)/nmincnsoil
 * (Soil_Bgc::getNetmin). Two splits are recorded, each integrated with the integrator's own RKF45 weights over the accepted steps
 * (same time integral as NETNMIN, so net_post sums to the NETNMIN output):
 *   plain: gross = a*rh (decomposed C x pool N:C), immob = b*rh;
 *   eff  : gross = a*rh*s, immob = b*rh*s (s chosen by the sign of the net, so gross - immob = the model's net exactly).
 * net_raw = netnmin as returned by getNetmin; net_post = the netnmin that is integrated (after the AVLN-budget rescale of deltan()
 * and the zeroing in deltastate()); the difference net_post - net_raw is the interception of mineralisation by the N budget.
 * Nothing here is read by the model: with bageq::on == 0 every hook is a single predicted-false branch.  Refs: Schimel & Bennett 2004,
 * doi:10.1890/03-8002 (gross/net N mineralisation); the "bag-equivalent" split itself: no published source (diagnostic). */
#include "temconst.h"
namespace bageq {
constexpr int NL = MAX_SOI_LAY;
enum Q { GROSS_PLAIN = 0, IMMOB_PLAIN, GROSS_EFF, IMMOB_EFF, NET_RAW, NET_POST, RH_USED, NQ };
inline int on = 0;                       // model_settings.bageq_diag (0 off, 1 on)
inline double cur[NQ][NL];               // instantaneous per-layer values of the last deltan() evaluation (monthly-rate units)
inline double stage[5][NQ][NL];          // per RKF45 stage 1..5 (f11, f2, f3, f4, f5)
inline double acc[NQ][NL];               // this soil month, accepted steps
inline double snap[NQ][NL];              // copy at the first forced step (blackhole roll-back)
inline double last[NQ][NL];              // the finished month (read by Cohort)
inline int last_blackhole = 0;
inline void zero(double a[NQ][NL]) { for (int q = 0; q < NQ; q++) for (int l = 0; l < NL; l++) a[q][l] = 0.0; }
inline void reset() { zero(acc); }
inline void snapshot() { for (int q = 0; q < NQ; q++) for (int l = 0; l < NL; l++) snap[q][l] = acc[q][l]; }
inline void restore() { for (int q = 0; q < NQ; q++) for (int l = 0; l < NL; l++) acc[q][l] = snap[q][l]; }
/* the same decomposition as Soil_Bgc::getNetmin; returns the net (identical expression) */
inline double split(double nimmob, double c, double orgn, double rh, double tcn, double decay, double nup, double ts,
                    double & gp, double & ip, double & ge, double & ie) {
  gp = ip = ge = ie = 0.0;
  if (ts > 0.0 && c > 0.0 && orgn > 0.0) {
    const double a = orgn / c, b = nup * nimmob * decay;
    const double v = (a - b) * rh;
    const double s = (v >= 0.0) ? (a * tcn) : ((c / orgn) / tcn);
    gp = a * rh; ip = b * rh; ge = gp * s; ie = ip * s;
    return v * s;
  }
  return 0.0;
}
/* after delta() of RKF45 stage k (0..4): per-layer netnmin as it enters the integrator */
inline void save_stage(int k, const double * netpost, int nl) {
  for (int l = 0; l < NL; l++) { cur[NET_POST][l] = (l < nl) ? netpost[l] : 0.0; }
  for (int q = 0; q < NQ; q++) for (int l = 0; l < NL; l++) stage[k][q][l] = cur[q][l];
}
/* an accepted RKF45 step of size dt: the 4th-order combination used for yprime (Integrator::rkf45: a1 f11 + a3 f3 + a4 f4 + a5 f5) */
inline void accept(double dt, double w1, double w3, double w4, double w5) {
  for (int q = 0; q < NQ; q++) for (int l = 0; l < NL; l++)
    acc[q][l] += dt * (w1 * stage[0][q][l] + w3 * stage[2][q][l] + w4 * stage[3][q][l] + w5 * stage[4][q][l]);
}
inline void finish(int blackhole) { for (int q = 0; q < NQ; q++) for (int l = 0; l < NL; l++) last[q][l] = acc[q][l]; last_blackhole = blackhole; }
}
#endif
