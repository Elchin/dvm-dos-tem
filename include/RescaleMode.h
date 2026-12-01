#ifndef RESCALEMODE_H_
#define RESCALEMODE_H_
/* RESC (section 85): default-off model_settings.n_rescale_mode (Soil_Bgc::deltan, Soil_Bgc::limitImmobilisation).
 *
 * Problem (sec84.md): the legacy AVLN-budget check of deltan, "avlnlost > totdzavln - totnextract + totnetnmin + avlninput", uses only the AVLN of the
 * drainage zone as its yardstick while the extraction draws from every rooted layer, and when it fails (supply < 0) one column-wide factor
 * nscale = nminadj / totnetnmin multiplies the net mineralisation of EVERY layer: net-immobilising columns are zeroed when the drainage zone is empty
 * (freeze-up, nminadj = 0), scaled down in July, flipped in sign when nscale < 0, and net-positive columns are scaled UP to feed uptake.
 *   0 = legacy (default, key absent: bit-identical, one predicted-false branch); the G3 guard n_netnmin_rescale_guard still applies.
 *   1 = no column-wide rescale. Each immobilising layer (net < 0) is limited by its OWN AVLN with the G1 helper limitedExtraction (n_extract_tau),
 *       layers with net >= 0 are never scaled, and the leaching cap (avlnlost <= max(0, supply), supply from the limited total) is kept.
 *       Per layer a pure ORGN <-> AVLN transfer, so layer N is conserved. The uptake shortfall is left to the extraction rules (G1/NEXTRACT/NORG).
 * The switch is a process-wide inline variable (as winn::mode, bageq::on) set from ModelData(Json) only (key absent resets it to 0).
 * Refs: no published source for the fix (code: TEM / DOS-TEM N-budget rescale); immobilisation limited by the mineral N available to the microbes in
 * CLM-CN (Thornton et al. 2007, doi:10.1029/2006GB002868; Schimel & Bennett 2004, doi:10.1890/03-8002). */
#include <string>
#include <json/json.h>
namespace resc {
inline int mode = 0;   // model_settings.n_rescale_mode: 0 legacy column rescale, 1 per-layer own-AVLN immobilisation limit

// Pure parse: absent = 0; must be an integer 0 or 1. Returns "" or the FATAL message (mode is set to 0 on error).
inline std::string parse(const Json::Value & model_settings, int & m) {
  const Json::Value v = model_settings.get("n_rescale_mode", 0);
  if (!v.isInt() || v.asInt() < 0 || v.asInt() > 1) {
    m = 0;
    return "FATAL: model_settings n_rescale_mode must be the integer 0 (legacy column-wide rescale) or 1 (per-layer own-AVLN immobilisation limit)";
  }
  m = v.asInt();
  return "";
}
}
#endif
