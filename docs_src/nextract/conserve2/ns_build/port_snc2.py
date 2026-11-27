#!/usr/bin/env python3
"""CONSERVE2 (section 45): port wt n_safetynet_conserve level 2 (d9336b3b; double-precision soil state in adapt(),
Integrator::acceptStep) into the private production copy prod_wt. Default 0; levels 0/1 bit-identical.
Not ported (no thermokarst in prod_wt): tk_set_month_flags max(global,2), RTS NBAL_DIAG CB line, RTS python tests.
Difference from wt: acceptStep is declared public (static helper) so the unit test needs no '#define private public'.
usage: port_snc2.py PROD_WT"""
import sys
from pathlib import Path
R = Path(sys.argv[1])
def sub(rel, old, new, count=1):
    p = R / rel; t = p.read_text(); n = t.count(old)
    assert n == count, (rel, old[:60], n); p.write_text(t.replace(old, new))
H = "include/Integrator.h"
sub(H, """  // Carbon: no leak (the veg does not remove soil C; all litter C delivered).
  static int nsb_diag;""", """  // Carbon: no leak (the veg does not remove soil C; all litter C delivered).
  // 2 = L1 plus exact accumulation in the soil adapt(): the state y[] is float,
  // so an accepted step adds dt*f to each pool in float. A large pool (SOMCR
  // ~1e3 g/m2, float spacing ~1e-4) loses every increment below half its
  // spacing, while the small RH / N-flux accumulators keep it; once the step
  // size collapses that is a systematic C and N error (K3P2 yr 197 Oct:
  // -0.0817 g N of litter N absorbed by layer ORGN, WORK_NOTES_hg_t2 sec. 44).
  // With 2 the soil adapt() keeps the state in double (ystate_d), adds the
  // float increments dt*yprime there and copies it to y[] after every
  // accepted step: pools and flux accumulators get the same increments, so
  // C and N are conserved to double round-off (plus one float rounding per
  // pool at the end of the month). Vegetation integration unchanged.
  // Port of wt d9336b3b (sec. 45); levels 0 and 1 are bit-identical.
  static int nsb_diag;""")
sub(H, "  // Refs (L1): no published source for the fix (code: Integrator::applySoilSafetyNet, be8a62fa); principle restored:",
       "  // Refs (L1): no published source for the fix (code: Integrator::applySoilSafetyNet, be8a62fa); level 2: compensated / higher-precision accumulation of small increments into large sums (Higham 2002, Accuracy and Stability of Numerical Algorithms, 2nd ed., ch. 4, doi:10.1137/1.9780898718027; Kahan 1965, doi:10.1145/363707.363723); principle restored:")
sub(H, "  static int n_safetynet_conserve;\n", """  static int n_safetynet_conserve;
  // one accepted adapt() step (legacy float copy, or n_safetynet_conserve 2 double sum); public static for unit tests
  static void acceptStep(float pstate[], const float pdum4[], double pyd[], const float pyprime[],
                         const float pdt, const bool pstepok, const bool pdacc, const int numeq);
""")
sub(H, "  float ydum[NUMEQ];\n  float yprime[NUMEQ];\n",
       "  float ydum[NUMEQ];\n  double ystate_d[NUMEQ];   // n_safetynet_conserve 2: double-precision soil state in adapt()\n  float yprime[NUMEQ];\n")
C = "src/Integrator.cpp"
sub(C, "if ((n_safetynet_conserve == 1 || soil_negpool_fix == 1) && n_debt > 0.0) {",
       "if ((n_safetynet_conserve >= 1 || soil_negpool_fix == 1) && n_debt > 0.0) {")
sub(C, "(n_safetynet_conserve == 1 && ssl->n_rootless_fix == 2) ||", "(n_safetynet_conserve >= 1 && ssl->n_rootless_fix == 2) ||")
sub(C, "if (nf && n_safetynet_conserve == 1) {", "if (nf && n_safetynet_conserve >= 1) {")
sub(C, "/** Fix L1 (v5m), only called with n_safetynet_conserve == 1 and nfeed.", "/** Fix L1 (v5m), only called with n_safetynet_conserve >= 1 and nfeed.")
sub(C, "/** Has some mechanism to check error and change step-size accordingly */", """/** One accepted adapt() step. Legacy (pdacc false): the state becomes the float
*   RKF result pdum4 = pstate + dt*yprime. n_safetynet_conserve 2 (pdacc true,
*   soil only): the same float increment dt*yprime is added to the double state
*   pyd, which is copied to pstate; a step forced after a negative pool
*   (pstepok false, pdum4 == pstate) adds nothing. See Integrator.h. */
void Integrator::acceptStep(float pstate[], const float pdum4[], double pyd[],
                            const float pyprime[], const float pdt, const bool pstepok,
                            const bool pdacc, const int numeq) {
  if (pdacc) {
    for (int i = 0; i < numeq; i++) {
      if (pstepok) { pyd[i] += (double)(pdt * pyprime[i]); }
      pstate[i] = (float)pyd[i];
    }
  } else {
    for (int i = 0; i < numeq; i++) {
      pstate[i] = pdum4[i];
    }
  }
}

/** Has some mechanism to check error and change step-size accordingly */""")
sub(C, """  float  ptol = 0.01;
  blackhol = 0;

  while ( time != 1.0 ) {""", """  float  ptol = 0.01;
  blackhol = 0;
  // n_safetynet_conserve 2 (soil only): state kept in double, see Integrator.h
  const bool dacc = (soibgc && n_safetynet_conserve == 2);
  bool stepok = false;
  double oldstate_d[NUMEQ];
  if (dacc) { for (i = 0; i < numeq; i++) { ystate_d[i] = pstate[i]; } }

  while ( time != 1.0 ) {""")
sub(C, """        bool testavln = rkf45(numeq, pstate, dt);
""", """        bool testavln = rkf45(numeq, pstate, dt);
        stepok = testavln;
""")
sub(C, """              oldstate[i] = pstate[i];
            }
            bh_t0 = time;""", """              oldstate[i] = pstate[i];
            }
            if (dacc) { for (i = 0; i < numeq; i++) { oldstate_d[i] = ystate_d[i]; } }
            bh_t0 = time;""")
sub(C, """        if ( test == ACCEPT ) {
          for( i = 0; i < numeq; i++ ) {
            pstate[i] = dum4[i];
          }
""", """        if ( test == ACCEPT ) {
          acceptStep(pstate, dum4, ystate_d, yprime, dt, stepok, dacc, numeq);
""")
sub(C, """            pstate[i] = oldstate[i];
          }
        }
      } // end while test != accept""", """            pstate[i] = oldstate[i];
          }
          if (dacc) { for (i = 0; i < numeq; i++) { ystate_d[i] = oldstate_d[i]; } }
        }
      } // end while test != accept""")
sub("src/ModelData.cpp", """  if (n_safetynet_conserve < 0 || n_safetynet_conserve > 1) {
    std::cerr << "FATAL: model_settings n_safetynet_conserve must be 0 or 1" << std::endl;""",
    """  if (n_safetynet_conserve < 0 || n_safetynet_conserve > 2) {
    std::cerr << "FATAL: model_settings n_safetynet_conserve must be 0, 1 or 2" << std::endl;""")
sub("src/Runner.cpp", "if (Integrator::n_safetynet_conserve == 1) {  // Fix L1", "if (Integrator::n_safetynet_conserve >= 1) {  // Fix L1")
sub("tests/unit/test_fixes_v5m.cpp", """  CHECK(ut::exit_status_of([] { ModelData m(ms("n_safetynet_conserve", 2)); }) == EXIT_FAILURE);""",
    """  ModelData m2(ms("n_safetynet_conserve", 2)); CHECK(m2.n_safetynet_conserve == 2);   // level 2 (test_snc2.cpp)
  CHECK(ut::exit_status_of([] { ModelData m(ms("n_safetynet_conserve", 3)); }) == EXIT_FAILURE);""")
print("patched", R)
