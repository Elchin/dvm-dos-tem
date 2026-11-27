#ifndef NORGUPTAKE_H_
#define NORGUPTAKE_H_
// NORG (option d, NORG_design.md; WORK_NOTES_hg_t2 §41-§42): model_settings.n_org_uptake (0 = off, default,
// bit-identical). 1 = vascular PFTs also take up N from a labile organic-N pool derived from existing state,
//   LON_l = max(0, ORGN_l) * (RAWC_l + SOMA_l) / (RAWC_l + SOMA_l + SOMPR_l + SOMCR_l),
// with a Michaelis-Menten rate on LON/liq (half-saturation kn_org = kn_mult * knuptake), a soil-temperature Q10
// (frozen layers 0), per-PFT access a_p, and a per-layer bound sum_p <= phi_max * LON_l per month. Only valid with
// n_uptake_shared_cap 3 (NSTARVE); rejected with n_extract_limiter 1. Parameters: per-CMT block in the file
// model_settings.n_org_param_file (kept outside the repo parameters/); a CMT without a block, or with all a_p = 0,
// takes the legacy path (bit-identical to mode 3). The organic flux is explicit (NUPTAKEORG; soil ORGN debit).
// Refs (process): Chapin et al. 1993, Nature 361:150; Kielland 1994, Ecology 75:2373; McKane et al. 2002,
//   Nature 415:68; Hobbie & Hobbie 2006, Ecology 87:816; Schimel & Chapin 1996, Ecology 77:2142;
//   Schimel & Bennett 2004, Ecology 85:591. The derived-pool scheme and parameter values: no published source
//   (design choice, calibration).
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>

namespace norg {

const int NP = 10;      // = NUM_PFT
const int MAXL = 64;

struct Params {
  bool have = false;            // a block for this CMT was found and some a_p > 0
  double a[NP] = {0.0};         // access factor per PFT (0..1)
  double kn_mult = 10.0;        // kn_org = kn_mult * knuptake (PFT)
  double q10 = 2.0;             // Q10 of organic uptake (soil temperature, 10 C reference)
  double phi = 0.10;            // max fraction of LON taken per layer per month (all PFTs)
  int repay = 1;                // organic headroom repays the NSTARVE N debt
};

// LON of one layer (g N/m2); 0 if no organic C or no ORGN.
inline double lonLayer(const double orgn, const double rawc, const double soma, const double sompr, const double somcr) {
  const double f = std::fmax(0.0, rawc) + std::fmax(0.0, soma);
  const double tot = f + std::fmax(0.0, sompr) + std::fmax(0.0, somcr);
  if (!(tot > 0.0) || !(orgn > 0.0)) { return 0.0; }
  double w = f / tot; if (w > 1.0) { w = 1.0; }
  return orgn * w;
}

// soil temperature factor: q10^((ts - 10)/10) for ts > 0, else 0.
inline double tempFactor(const double ts, const double q10) {
  return (ts > 0.0) ? std::pow(q10, (ts - 10.0) / 10.0) : 0.0;
}

// per-layer shares s[p*nl+l] = a_p*froot[p*nl+l] / sum_q a_q*froot[q*nl+l] in thawed layers (ts > 0), else 0.
// act[p] = PFT takes part (vegetated, vascular). Returns the number of layers with a positive denominator.
inline int layerShares(const int np, const int nl, const double a[], const bool act[], const double froot[],
                       const double ts[], double s[]) {
  int n = 0;
  for (int l = 0; l < nl; l++) {
    double den = 0.0;
    for (int p = 0; p < np; p++) {
      s[p * nl + l] = 0.0;
      if (act[p] && a[p] > 0.0 && froot[p * nl + l] > 0.0 && ts[l] > 0.0) { den += a[p] * froot[p * nl + l]; }
    }
    if (!(den > 0.0)) { continue; }
    ++n;
    for (int p = 0; p < np; p++) {
      if (act[p] && a[p] > 0.0 && froot[p * nl + l] > 0.0 && ts[l] > 0.0) { s[p * nl + l] = a[p] * froot[p * nl + l] / den; }
    }
  }
  return n;
}

// PFT p's cap (g N/m2/month) = sum_l b[l]*s[p,l] and its layer split frac[l] (sums to 1 when cap > 0).
inline double pftCap(const int nl, const int p, const double s[], const double b[], double frac[]) {
  double cap = 0.0;
  for (int l = 0; l < nl; l++) { frac[l] = std::fmax(0.0, b[l]) * s[p * nl + l]; cap += frac[l]; }
  for (int l = 0; l < nl; l++) { frac[l] = (cap > 0.0) ? frac[l] / cap : 0.0; }
  return cap;
}

// MM soil factor on the root-zone LON concentration, as Vegetation_Bgc::getNuptake does for AVLN.
inline double mmFactor(const double meanksoil, const double lon, const double liq, const double kn) {
  if (!(liq > 0.0) || !(lon > 0.0) || !(meanksoil > 0.0)) { return 0.0; }
  const double x = meanksoil * (lon / liq);
  return x / (kn + x);
}

// proportional split of the actual uptake U into mineral / organic parts by the potentials.
inline void splitUptake(const double U, const double inmin, const double inorg, double &umin, double &uorg) {
  const double t = std::fmax(0.0, inmin) + std::fmax(0.0, inorg);
  uorg = (t > 0.0 && inorg > 0.0) ? U * (inorg / t) : 0.0;
  umin = U - uorg;
}

// draw up to `want` for PFT p from the remaining layer budget rem[l] (reduced in place) by its shares s[p,l];
// adds the per-layer amounts to ex[l]. Returns the amount drawn (<= want, <= sum_l rem[l]*s[p,l]).
inline double draw(const int nl, const int p, const double s[], double rem[], const double want, double ex[]) {
  if (!(want > 0.0)) { return 0.0; }
  double h = 0.0;
  for (int l = 0; l < nl; l++) { h += std::fmax(0.0, rem[l]) * s[p * nl + l]; }
  if (!(h > 0.0)) { return 0.0; }
  const double take = (want < h) ? want : h;
  const double f = take / h;
  double got = 0.0;
  for (int l = 0; l < nl; l++) {
    const double x = std::fmax(0.0, rem[l]) * s[p * nl + l] * f;
    ex[l] += x; rem[l] -= x; got += x;
  }
  return got;
}

// parse the block for `cmtcode` (e.g. "CMT06") from a CMT-block file:
//   // CMT06 // ...           (block header; first token after "//" is the code)
//   v0 v1 ... v9 // a_p       (10 values)
//   x // kn_mult
//   x // q10_org
//   x // phi_max
//   i // n_org_repay
// Returns 0 = found, 1 = no block for this CMT (inactive), -1 = error (err set).
inline int parseCMT(const std::string &file, const std::string &cmtcode, Params &p, std::string &err) {
  std::ifstream in(file.c_str());
  if (!in) { err = "cannot open " + file; return -1; }
  std::string line; bool inblk = false; int k = 0;
  double v[5] = {0, 0, 0, 0, 0};
  while (std::getline(in, line)) {
    std::string t = line; size_t a = t.find_first_not_of(" \t\r"); if (a == std::string::npos) { continue; }
    t = t.substr(a);
    if (t.compare(0, 2, "//") == 0) {
      std::istringstream h(t.substr(2)); std::string code; h >> code;
      if (inblk && k > 0) { break; }
      if (code.compare(0, 3, "CMT") == 0) { inblk = (code == cmtcode); k = 0; }
      continue;
    }
    if (!inblk) { continue; }
    std::string data = t.substr(0, t.find("//"));
    std::istringstream ds(data);
    if (k == 0) {
      for (int i = 0; i < NP; i++) { if (!(ds >> p.a[i])) { err = "a_p needs 10 values in " + cmtcode; return -1; } }
    } else if (k <= 4) {
      if (!(ds >> v[k])) { err = "bad scalar line in " + cmtcode; return -1; }
    }
    ++k;
    if (k == 5) { break; }
  }
  if (!inblk || k == 0) { return 1; }
  if (k < 5) { err = "incomplete block " + cmtcode; return -1; }
  p.kn_mult = v[1]; p.q10 = v[2]; p.phi = v[3]; p.repay = (int)v[4];
  bool any = false;
  for (int i = 0; i < NP; i++) {
    if (!(p.a[i] >= 0.0 && p.a[i] <= 1.0)) { err = "a_p must be in [0,1]"; return -1; }
    if (p.a[i] > 0.0) { any = true; }
  }
  if (!(p.kn_mult > 0.0) || !(p.q10 > 0.0) || !(p.phi > 0.0 && p.phi <= 0.5) || (p.repay != 0 && p.repay != 1)) {
    err = "need kn_mult > 0, q10 > 0, 0 < phi_max <= 0.5, n_org_repay 0/1"; return -1;
  }
  p.have = any;
  return 0;
}

}  // namespace norg
#endif
