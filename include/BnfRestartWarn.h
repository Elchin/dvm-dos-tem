// §87 item 2 (default-on, log only, no behaviour change): a restart file that lacks the BNF previous-year memory variables
// (bnf_prev_npp, bnf_prev_et, bnf_prev_pft_npp, bnf_have_prev; restart-state-carry) is read as before (has_bnf_state false, the
// in-memory BNF memory stays), but RestartData::read_px_bnf_vars now logs one warning per file. Why it matters (WORK_NOTES section 86
// item 1): with bnf_scheme > 0 the first year after such a restart starts with an empty BNF memory; the August N step then differs from
// a chained run and the difference reaches LAI, fpcsum and snow radiation (first differing state: sp day 243). Irrelevant when bnf_scheme is 0.
// The message text is built here (header only) so a unit test can check it without a logger.
#ifndef BNFRESTARTWARN_H_
#define BNFRESTARTWARN_H_
#include <set>
#include <string>
namespace bnfwarn {
// present[k] for k = 0..3 in the order bnf_prev_npp, bnf_prev_et, bnf_prev_pft_npp, bnf_have_prev. Empty string when all are present.
inline std::string restart_message(const std::string& fname, const bool present[4]) {
  static const char* names[4] = {"bnf_prev_npp", "bnf_prev_et", "bnf_prev_pft_npp", "bnf_have_prev"};
  std::string miss;
  for (int k = 0; k < 4; k++) { if (!present[k]) { if (!miss.empty()) { miss += ", "; } miss += names[k]; } }
  if (miss.empty()) { return std::string(); }
  return "restart " + fname + " lacks the BNF previous-year memory variable(s): " + miss +
         ". It is read as before (BNF memory not restored). With bnf_scheme > 0 the first year after this restart starts with an empty BNF memory, "
         "so the run is NOT identical to a chained run (WORK_NOTES section 86 item 1: the memory reaches LAI, fpcsum and snow radiation). "
         "Irrelevant when bnf_scheme is 0. Log only, no behaviour change.";
}
// true the first time a file name is seen (one warning per file, not per pixel)
inline bool first_time(const std::string& fname) {
  static std::set<std::string> seen;
  return seen.insert(fname).second;
}
}
#endif
