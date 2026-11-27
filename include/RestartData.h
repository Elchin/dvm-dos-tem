#ifndef RESTARTDATA_H_
#define RESTARTDATA_H_

#include <string>

#ifdef WITHMPI
#include <mpi.h> // for "exporting" an MPI derived type...
#endif

#include "errorcode.h"
#include "cohortconst.h"
#include "layerconst.h"
#include "HgTracer.h"

class RestartData {
public :
  RestartData();
  ~RestartData();

  #ifdef WITHMPI
  MPI_Datatype register_mpi_datatype();
  #endif

  void reinitValue();
  void write_pixel_to_ncfile(const std::string& fname, const int rowidx, const int colidx);
  void update_from_ncfile(const std::string& fname, const int rowidx, const int colidx);
  //The following two functions should probably be replaced with
  //something that does not require manually adding new members.
  void verify_logical_values();
  void restartdata_to_log();

  void read_px_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_pft_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_pftpart_pft_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_snow_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_root_pft_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_soil_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_rock_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_front_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_prev_pft_vars(const std::string& fname, const int rowidx, const int colidx);

  void write_px_vars(const std::string& fname, const int rowidx, const int colidx);
  void read_px_d2m_vars(const std::string& fname, const int rowidx, const int colidx);   // v5q-d2m-gate
  void write_px_d2m_vars(const std::string& fname, const int rowidx, const int colidx);  // v5q-d2m-gate
  void write_px_pft_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_pftpart_pft_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_snow_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_root_pft_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_soil_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_rock_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_front_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_prev_pft_vars(const std::string& fname, const int rowidx, const int colidx);

  static void create_empty_file(const std::string& fname, const int ysize, const int xsize,
                                const int thermal_solver = 0);
  // Stage C2: global attribute 'thermal_solver' is written only when 1 (files of legacy runs are
  // unchanged); a file without it is a legacy restart (0). On read, a mismatch with the running
  // mode is a WARNING only (switch-on projection / legacy front rebuild handle both directions).
  static int thermal_solver_expected;
  // wetland (phase 3): the per-layer 'ch4' variable is defined/written only when the wetland
  // bundle with CH4 is enabled (set in TEM.cpp); on read it is optional (missing => layers keep
  // their initial CH4 concentration), so pre-merge restart files load unchanged.
  static bool write_ch4;
  // Phase 3 v2: optional puddle ice / liquid scalars, written only when
  // runon_energy_mode==1. Absent in old restarts => MISSING_D on read.
  void read_px_puddle_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_puddle_vars(const std::string& fname, const int rowidx, const int colidx);
  // restart-state-carry: BNF previous-year memory (optional NetCDF vars; absent in old restarts)
  void read_px_bnf_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_bnf_vars(const std::string& fname, const int rowidx, const int colidx);
  static int read_thermal_solver_attr(const std::string& fname);
  // fire-balance fixes: optional fire state, written only when fire_c_bookkeep_fix or
  // fire_n_redep_fix is 1 (write_fire_state, set by Cohort), so restart files of runs with both
  // switches 0 are unchanged. NetCDF: fire_mthsdist (Y,X) int, fire_deadc0 / fire_deadn0
  // (Y,X,pft) double. On read has_fire_state is true only if all three exist (old restarts: false).
  // Serial builds only (not in the MPI datatype, like d2m_ald_prevyr).
  bool write_fire_state = false;
  bool has_fire_state = false;
  int mthsdist;
  double deadc0[NUM_PFT];
  double deadn0[NUM_PFT];
  void read_px_fire_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_fire_vars(const std::string& fname, const int rowidx, const int colidx);
  // RTS (model_settings.thermokarst): optional RTS state, written only when thermokarst = 1
  // (write_tk_state, set by Cohort); read only when thermokarst = 1. NetCDF: tk_drainage_type,
  // tk_init (0 = no RTS yet, else months since initiation + 1), tk_exinit (Y,X) int,
  // tk_subsidence (Y,X) double, tk_exice (Y,X,soillayer) double. has_tk_state is true only if
  // all five exist (old restarts: false). Serial builds only (not in the MPI datatype).
  // Not saved (known limitation, as on rts-regrow): RTS regrow state and the floor RH history.
  bool read_tk_state = false;   // set by Cohort when thermokarst = 1 (not reset by reinitValue)
  bool write_tk_state = false;
  bool has_tk_state = false;
  int tk_drainage_type;
  int tk_init;
  int tk_exinit;
  double tk_subsidence;
  double tk_exice[MAX_SOI_LAY];
  // RTS regrowth / floor-RH state (Cohort tk_rg_*, tk_gpp_*, tk_rh_*), flat, layout version 1
  // (Cohort::tk_rg_pack). NetCDF: tk_regrow_state (Y,X,tkrgstate) double; optional, read only
  // when thermokarst = 1; has_tk_rg_state is true only if present with the expected length.
  static const int TK_RG_NSTATE = 2 * NUM_PFT * 3 + NUM_PFT + 6 + 1 + 12 + 2 + 1 + 12 + 1
                                  + 60 + 60 + 2 + 10 * 12 + 12 + 12;
  bool has_tk_rg_state = false;
  double tk_rg_state[TK_RG_NSTATE];
  // Hg tracer (model_settings.hg_tracer = 1 only): hg_state (Y,X,hgstate) double, layout hgtr::pack
  // (version 1). Optional: absent -> the tracer is initialized from C x RHgC.
  static const int HG_NSTATE = hgtr::NSTATE;
  bool read_hg_state = false;   // set by Cohort when hg_tracer = 1 (not reset by reinitValue)
  bool write_hg_state = false;
  bool has_hg_state = false;
  double hg_state[HG_NSTATE];
  // T2 phase 6b: hg_thaw (Y,X,hgthaw = 2) double: max thaw depth, permafrost reference depth (m); written only with
  // hg_t2_deepspread or hg_t2_thawrel = 1, read when present (with hg_state)
  bool write_hg_thaw = false, has_hg_thaw = false;
  double hg_thaw[2] = {-1.0, -1.0};
  // DOC step 1: hg_doc (Y,X,hgdoc = hgtr::DOC_NSTATE) double, layout hgtr::doc_pack; written only with hg_t2_doc = 1, read
  // when present (with hg_state)
  static const int HG_DOCN = hgtr::DOC_NSTATE;
  bool write_hg_doc = false, has_hg_doc = false;
  double hg_doc[HG_DOCN] = {};
  void read_px_hg_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_hg_vars(const std::string& fname, const int rowidx, const int colidx);
  // RTS CH4 scheme (b) pool (thermokarst_ch4 with thermokarst_ch4_scheme = 2 only; write_tk_ch4pool
  // set by Cohort). NetCDF: tk_ch4pool (Y,X,soillayer) double; optional on read (missing => 0).
  bool write_tk_ch4pool = false;
  bool has_tk_ch4pool = false;
  double tk_ch4pool[MAX_SOI_LAY];
  void read_px_tk_vars(const std::string& fname, const int rowidx, const int colidx);
  void write_px_tk_vars(const std::string& fname, const int rowidx, const int colidx);

  int chtid;

  // atm
  int dsr;
  double firea2sorgn;

  // vegetation
  int yrsdist;

  int ifwoody[NUM_PFT]; // - 'veg_dim'
  int ifdeciwoody[NUM_PFT];
  int ifperenial[NUM_PFT];
  int nonvascular[NUM_PFT];
  int vegage[NUM_PFT];
  double vegcov[NUM_PFT];
  double lai[NUM_PFT];
  double rootfrac[MAX_ROT_LAY][NUM_PFT];

  double vegwater[NUM_PFT]; // canopy water - 'vegs_env'
  double vegsnow[NUM_PFT];  // canopy snow  - 'vegs_env'

  double vegc[NUM_PFT_PART][NUM_PFT]; // - 'vegs_bgc'
  double labn[NUM_PFT];
  // NSTARVE (n_uptake_shared_cap 3 only): per-PFT N debt state, kept in a text sidecar next to the restart file
  // (<restart>.nstarve_y<row>_x<col>.txt) so the NetCDF restart format is unchanged; absent sidecar -> zero debt.
  static int nstarve_sidecar;
  double ns_debt[NUM_PFT] = {0.0}, ns_lastdebt[NUM_PFT] = {0.0};
  int ns_grow[NUM_PFT] = {0}, ns_flag[NUM_PFT] = {0};
  double strn[NUM_PFT_PART][NUM_PFT];
  double vegC2N[NUM_PFT_PART][NUM_PFT];
  double deadc[NUM_PFT];
  double deadn[NUM_PFT];

  double topt[NUM_PFT]; // yearly-evolved 'topt'
  double eetmx[NUM_PFT]; // yearly max. month 'eet'
  double unnormleaf[NUM_PFT];
  double unnormleafmx[NUM_PFT]; // yearly max. unnormalized 'fleaf'
  double growingttime[NUM_PFT]; // yearly growthing t-time

  // This is for f(foliage) in GPP to be sure f(foliage) not going down
  double foliagemx[NUM_PFT];

  // This is for f(temp) in GPP to calculate the mean of the 10 previous values
  double toptA[10][NUM_PFT];

  // This is for f(phenology) in GPP to calculate the mean of the 10
  // previous values
  double eetmxA[10][NUM_PFT];
  double unnormleafmxA[10][NUM_PFT];
  double growingttimeA[10][NUM_PFT];

  // snow
  int numsnwl;
  double snwextramass;
  double TSsnow[MAX_SNW_LAY];
  double DZsnow[MAX_SNW_LAY];
  double LIQsnow[MAX_SNW_LAY];
  double RHOsnow[MAX_SNW_LAY];
  double ICEsnow[MAX_SNW_LAY];
  double AGEsnow[MAX_SNW_LAY];

  // ground-soil
  int numsl;
  double monthsfrozen;
  int rtfrozendays;
  int rtunfrozendays;
  double watertab;
  double puddle_ice_mm;  // Phase 3 v2: frozen ponding (mm); optional NC var
  double magic_puddle;   // Phase 3 v2: liquid ponding (mm); optional NC var (with ice)
  // v5q-d2m-gate: previous-year ALD (m); optional NetCDF scalar per pixel, written only if >= 0
  // (d2m_transfer_gate != 0), read as MISSING_D when absent (old restarts).
  double d2m_ald_prevyr;
  // restart-state-carry: bnf::YearMemory (Soil_Bgc::bnfmem) previous-year values, so that the first
  // year after a restart gets the same BNF as a chained run. has_bnf_state = all four vars present.
  double bnf_prev_npp[12];
  double bnf_prev_et[12];
  double bnf_prev_pft_npp[NUM_PFT];
  int bnf_have_prev;     // 0/1; MISSING_I = not known (pixel never written)
  bool has_bnf_state;

  double DZsoil[MAX_SOI_LAY];
  int TYPEsoil[MAX_SOI_LAY];
  int AGEsoil[MAX_SOI_LAY];
  double TSsoil[MAX_SOI_LAY];
  double LIQsoil[MAX_SOI_LAY];
  double ICEsoil[MAX_SOI_LAY];
  int FROZENsoil[MAX_SOI_LAY];
  double FROZENFRACsoil[MAX_SOI_LAY];
  int TEXTUREsoil[MAX_SOI_LAY];

  double TSrock[MAX_ROC_LAY];
  double DZrock[MAX_ROC_LAY];

  double frontZ[MAX_NUM_FNT];
  int frontFT[MAX_NUM_FNT];

  double wdebrisc;
  double rawc[MAX_SOI_LAY];
  double soma[MAX_SOI_LAY];
  double sompr[MAX_SOI_LAY];
  double somcr[MAX_SOI_LAY];

  double ch4[MAX_SOI_LAY];

  double wdebrisn;
  double orgn[MAX_SOI_LAY];
  double avln[MAX_SOI_LAY];

  // previous 12-month litterfall (root death) input C/N ratios in each
  // soil layer for adjusting 'kd'
  double prvltrfcnA[12][MAX_SOI_LAY];


};

#endif /*RESTARTDATA_H_*/
