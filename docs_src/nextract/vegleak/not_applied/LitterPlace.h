#ifndef LITTERPLACE_H_
#define LITTERPLACE_H_
// VEGLEAK (WORK_NOTES_hg_t2 section 43): litter-fall placement closure, switch-on path only
// (Soil_Bgc::litter_fix = NORG active for this cohort: n_org_uptake 1 + CMT block + nfeed).
// Legacy Soil_Bgc::prepareIntegration() puts the above-ground + moss-death litter into the first shallow
// (type 1) layer and root litter into non-moss layers by rtlfalfrac. When the column has no qualifying
// type-1 layer, or root litter falls in moss layers, that litter C/N is put in no layer and leaves the
// ecosystem unaccounted (K3P2 year 197 October: 0.0817 g N/m2). placeMissing() puts the unplaced part
// into the first non-moss layer; entries of moss layers (never used as litter input) are set to 0.
namespace lplace {
// nsl layers; type[i] > 0 non-moss; c[], n[] per-layer litter (in/out); totc, totn = litter that left the
// vegetation this month (ltrfalcall + mossdeathc, ltrfalnall + mossdeathn). mc, mn = amounts added (>= 0).
// Returns the receiving layer, or -1 if the column has no non-moss layer (then nothing is changed).
inline int placeMissing(const int nsl, const int type[], double c[], double n[], const double totc,
                        const double totn, double & mc, double & mn) {
  mc = 0.0; mn = 0.0;
  int j = -1; double pc = 0.0, pn = 0.0;
  for (int i = 0; i < nsl; i++) {
    if (type[i] > 0) { if (j < 0) { j = i; } pc += c[i]; pn += n[i]; }
  }
  if (j < 0) { return -1; }
  for (int i = 0; i < nsl; i++) { if (!(type[i] > 0)) { c[i] = 0.0; n[i] = 0.0; } }
  const double dc = totc - pc, dn = totn - pn;
  if (dc > 0.0) { c[j] += dc; mc = dc; }   // only ever adds what is missing; never removes
  if (dn > 0.0) { n[j] += dn; mn = dn; }
  return j;
}
}  // namespace lplace
#endif
