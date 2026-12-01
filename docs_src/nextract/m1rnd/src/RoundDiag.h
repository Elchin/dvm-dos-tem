#ifndef ROUNDDIAG_H_
#define ROUNDDIAG_H_
// M1RND (WORK_NOTES_hg_t2 section 75): default-off diagnostic for the float32 rounding of the soil N pools in
// Integrator::updateMonthlySbgc. Off unless the environment variable TEM_ROUNDDIAG is set (unset, empty or "0" = off);
// "1" writes the summary to stderr at exit, any other value is a file name (opened exclusively: an existing file is
// never overwritten, the summary then goes to stderr). It only READS pool values (no model state is changed), so the
// model output is identical with it on or off.
//
// The soil integrator state y[] is float, the layer pools in the model data (bd->m_sois) are double. Two places lose
// the part of a pool that float cannot hold:
//   START  c2ystate_soi: double pool -> float y at the start of a month (non-zero only if other code changed the
//          double pool since the last float write-back, e.g. litter N added in double);
//   END    after adapt(): with n_safetynet_conserve 2 the integrator keeps the pool in double (ystate_d) and writes
//          (float)ystate_d to y, which y2cstate_soi stores; the difference is dropped.
// err = double - (double)float is exact in double. The sum over all N pools and months is the N that the rounding
// created (err < 0) or destroyed (err > 0): store change (double) = flux + sum(rounded - unrounded) = flux - sum(err).
// Only the END term needs n_safetynet_conserve 2 and a month without a safety-net event; other months are counted as
// skipped (their END term is not recorded).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <string>
#include <sstream>
#include <iomanip>
#include <vector>

namespace rounddiag {

enum Where { START = 0, END = 1 };
enum Cls { ORGN = 0, AVLN = 1, WDEBRISN = 2 };

/** Pure: is the diagnostic switched on by this value of TEM_ROUNDDIAG? */
inline bool enabled_from(const char* v) {
  return v != NULL && v[0] != '\0' && !(v[0] == '0' && v[1] == '\0');
}
/** Environment switch, read once. */
inline bool on() {
  static const bool v = enabled_from(std::getenv("TEM_ROUNDDIAG"));
  return v;
}
/** Exact rounding error of storing double d as float f. */
inline double err(const double d, const float f) { return d - (double)f; }

struct Acc {
  double sum[2][3], asum[2][3], sq[2][3];
  long n[2][3];
  long months, skipped;
  std::vector<double> series;   // every 12th month: cumulative sum[w][c] (6 values: START orgn, avln, wdebrisn, END ...)
  Acc() : months(0), skipped(0) {
    for (int w = 0; w < 2; w++) for (int c = 0; c < 3; c++) { sum[w][c] = asum[w][c] = sq[w][c] = 0.0; n[w][c] = 0; }
  }
  /** Add the rounding error of n pools (double d[i] stored as float f[i]). */
  void add(const int w, const int c, const double* d, const float* f, const int cnt) {
    for (int i = 0; i < cnt; i++) {
      const double e = err(d[i], f[i]);
      sum[w][c] += e; asum[w][c] += std::fabs(e); sq[w][c] += e * e; n[w][c]++;
    }
  }
  /** Close a month (skipped = the END term was not recorded this month). */
  void endMonth(const bool was_skipped) {
    months++; if (was_skipped) { skipped++; }
    if (months % 12 == 0) {
      for (int w = 0; w < 2; w++) for (int c = 0; c < 3; c++) { series.push_back(sum[w][c]); }
    }
  }
  double total() const { double t = 0.0; for (int w = 0; w < 2; w++) for (int c = 0; c < 3; c++) { t += sum[w][c]; } return t; }
  std::string format() const {
    std::ostringstream o; o << std::setprecision(10);
    o << "ROUNDDIAG months " << months << " skipped " << skipped << " total_err " << total() << "\n";
    const char* wn[2] = {"start", "end"}; const char* cn[3] = {"orgn", "avln", "wdebrisn"};
    for (int w = 0; w < 2; w++) for (int c = 0; c < 3; c++) {
      o << "ROUNDDIAG " << wn[w] << " " << cn[c] << " n " << n[w][c] << " sum " << sum[w][c] << " abs " << asum[w][c]
        << " rms " << (n[w][c] > 0 ? std::sqrt(sq[w][c] / n[w][c]) : 0.0) << "\n";
    }
    o << "ROUNDDIAG yearly cumulative: year, start_orgn, start_avln, start_wdebrisn, end_orgn, end_avln, end_wdebrisn\n";
    for (size_t k = 0; k + 5 < series.size(); k += 6) {
      o << "ROUNDDIAG Y " << (k / 6 + 1);
      for (int j = 0; j < 6; j++) { o << " " << series[k + j]; }
      o << "\n";
    }
    return o.str();
  }
};

/** Write the summary: to the file named by TEM_ROUNDDIAG (exclusive create), else to stderr. */
inline void flush(const Acc& a) {
  const char* v = std::getenv("TEM_ROUNDDIAG");
  const std::string s = a.format();
  FILE* f = NULL;
  if (v != NULL && !(v[0] == '1' && v[1] == '\0')) { f = std::fopen(v, "wx"); }
  if (f == NULL) { std::fputs(s.c_str(), stderr); return; }
  std::fputs(s.c_str(), f); std::fclose(f);
}

}  // namespace rounddiag
#endif
