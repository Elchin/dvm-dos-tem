// SINKBUD2 (section 97): unit tests for include/SinkBudget2.h (sink_budget_tau, n_sink_budget 2 helpers).
#include "doctest.h"
#include "../../include/SinkBudget2.h"
#include "../../include/SinkBudget.h"
#include <json/json.h>
TEST_SUITE("sinkbud2_s97") {
TEST_CASE("parseMode: 0/1 as section 94; 2 needs T1 or T2 and n_uptake_shared_cap >= 2; bad values FATAL") {
  int m = 7; Json::Value ms(Json::objectValue);
  CHECK(sinkbud2::parseMode(ms, 0, 0, 3, m).empty()); CHECK(m == 0);
  ms["n_sink_budget"] = 2; m = 7; CHECK(sinkbud2::parseMode(ms, 1, 1, 3, m).empty()); CHECK(m == 2);
  m = 7; CHECK(sinkbud2::parseMode(ms, 0, 0, 3, m).find("FATAL") == 0); CHECK(m == 0);
  m = 7; CHECK(sinkbud2::parseMode(ms, 1, 0, 1, m).find("FATAL") == 0); CHECK(m == 0);
  ms["n_sink_budget"] = 1; m = 7; CHECK(sinkbud2::parseMode(ms, 0, 1, 0, m).empty()); CHECK(m == 1);
  for (Json::Value bad : {Json::Value(3), Json::Value(-1), Json::Value(1.5), Json::Value(true), Json::Value("2")}) { ms["n_sink_budget"] = bad; m = 7; CHECK(sinkbud2::parseMode(ms, 1, 1, 3, m).find("FATAL") == 0); CHECK(m == 0); }
  // the unchanged section-94 parser still rejects 2 (ModelData routes 2 to parseMode)
  ms["n_sink_budget"] = 2; m = 7; CHECK(sinkbud::parse(ms, 1, 1, m).find("FATAL") == 0);
}
TEST_CASE("parseTau: absent = -1 (use n_extract_tau, bit-identical); (0,1] with budget on; else FATAL") {
  double t = 5; Json::Value ms(Json::objectValue);
  CHECK(sinkbud2::parseTau(ms, 0, t).empty()); CHECK(t == -1.0); CHECK(sinkbud2::tau == -1.0); CHECK(sinkbud2::tauFor(0.2) == 0.2);
  ms["sink_budget_tau"] = 0.5; CHECK(sinkbud2::parseTau(ms, 1, t).empty()); CHECK(t == 0.5);
  CHECK(sinkbud2::parseTau(ms, 2, t).empty()); CHECK(t == 0.5);
  t = 5; CHECK(sinkbud2::parseTau(ms, 0, t).find("FATAL") == 0); CHECK(t == -1.0);
  for (Json::Value bad : {Json::Value(0.0), Json::Value(-0.1), Json::Value(1.5), Json::Value(true), Json::Value("0.5")}) { ms["sink_budget_tau"] = bad; t = 5; CHECK(sinkbud2::parseTau(ms, 1, t).find("FATAL") == 0); CHECK(t == -1.0); }
}
TEST_CASE("mode-2 refunds: rx part (1-phi) rx; T2 part capped at the layer immobilisation; none when phi = 1") {
  CHECK(sinkbud2::backRx(1.0, 0.7) == 0.0); CHECK(sinkbud2::backRx(0.25, 0.8) == doctest::Approx(0.6));
  CHECK(sinkbud2::backD2(1.0, 0.5, -0.3) == 0.0);
  CHECK(sinkbud2::backD2(0.5, 0.4, -0.3) == doctest::Approx(0.2));   // below the cap
  CHECK(sinkbud2::backD2(0.0, 0.4, -0.3) == doctest::Approx(0.3));   // capped at immobilisation 0.3
  CHECK(sinkbud2::backD2(0.0, 0.4, 0.1) == 0.0);                     // net mineralisation: nothing to reduce
  // mode 2 never debits ORGN for the rx part; mode-1 payback = rx part + uncapped T2 part
  CHECK(sinkbud::payback(0.5, 0.8, 0.4) == doctest::Approx(sinkbud2::backRx(0.5, 0.8) + 0.5 * 0.4));
}
}
