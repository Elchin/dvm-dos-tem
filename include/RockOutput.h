#ifndef ROCKOUTPUT_H_
#define ROCKOUTPUT_H_
// tipmip: rock (bedrock) layer outputs TROCK, ROCKDEPTH, ROCKDZ (output only).
// The 5 rock layers (layerconst.h MAX_ROC_LAY, ROCKTHICK = 2, 4, 8, 16, 20 m) sit
// below the MAX_SOI_LAY soil layers. TLAYER/LAYERDEPTH/LAYERDZ cover soil layers only,
// so these variables use their own NetCDF dimension "rocklayer" (size MAX_ROC_LAY).
// Requesting none of them leaves the model and all other outputs unchanged.
// See docs/tipmip_rock_temperature_output.md.
#include <string>
#include "layerconst.h"
#include "Layer.h"

namespace rockout {

// Output variables that use the "rocklayer" dimension instead of "layer".
inline bool is_rock_var(const std::string& name) {
  return name == "TROCK" || name == "ROCKDEPTH" || name == "ROCKDZ";
}

// Fill top depth (m, from the soil surface) and thickness (m) of the rock layers,
// top to bottom, from the ground layer list. Slots without a rock layer keep fill.
inline int rock_geometry(const Layer* toplayer, double* z, double* dz, double fill) {
  for (int i = 0; i < MAX_ROC_LAY; ++i) { z[i] = fill; dz[i] = fill; }
  int n = 0;
  for (const Layer* l = toplayer; l != nullptr; l = l->nextl) {
    if (l->isRock && n < MAX_ROC_LAY) { z[n] = l->z; dz[n] = l->dz; ++n; }
  }
  return n;
}

// Running mean of a per-day (or per-month) rock temperature into its monthly
// (yearly) average: acc += v/n. A missing input makes the average missing.
inline void accumulate_mean(double& acc, const double v, const double n, const double missing) {
  if (acc == missing) { return; }
  if (v == missing) { acc = missing; return; }
  acc += v / n;
}

} // namespace rockout
#endif /* ROCKOUTPUT_H_ */
