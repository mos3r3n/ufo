/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ufo/filters/obsfunctions/HeightFromPressure.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <set>
#include <string>
#include <vector>

#include "eckit/exception/Exceptions.h"
#include "ioda/ObsDataVector.h"
#include "oops/util/IntSetParser.h"
#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"
#include "ufo/filters/ObsFilterData.h"
#include "ufo/filters/Variable.h"

namespace ufo {

static ObsFunctionMaker<HeightFromPressure> makerHeightFromPressure_("HeightFromPressure");

// -----------------------------------------------------------------------------

HeightFromPressure::HeightFromPressure(const eckit::LocalConfiguration & conf) {
  options_.validateAndDeserialize(conf);
  const std::set<int> chset = oops::parseIntSet(options_.channelList.value());
  std::copy(chset.begin(), chset.end(), std::back_inserter(channels_));
  invars_ += Variable(options_.pressure.value(), channels_);
  invars_ += Variable("GeoVaLs/" + options_.geovalsPressure.value());
  invars_ += Variable("GeoVaLs/" + options_.geovalsHeight.value());
}

// -----------------------------------------------------------------------------

void HeightFromPressure::compute(const ObsFilterData & in,
                                 ioda::ObsDataVector<float> & out) const {
  oops::Log::trace() << "HeightFromPressure compute start" << std::endl;
  const float missing = util::missingValue<float>();
  const size_t nlocs = in.nlocs();
  const size_t nvars = out.nvars();
  if (!(channels_.empty() && nvars == 1) && nvars != channels_.size()) {
    throw eckit::BadValue("HeightFromPressure: " + std::to_string(nvars) + " output variables "
                          "but " + std::to_string(channels_.size()) + " channels", Here());
  }

  // background profiles at the observation locations
  const Variable gvp("GeoVaLs/" + options_.geovalsPressure.value());
  const Variable gvz("GeoVaLs/" + options_.geovalsHeight.value());
  const size_t nlev = in.nlevs(gvp);
  if (in.nlevs(gvz) != nlev) {
    throw eckit::BadValue("HeightFromPressure: GeoVaLs " + options_.geovalsPressure.value() +
                          " and " + options_.geovalsHeight.value() +
                          " must have the same number of levels", Here());
  }
  std::vector<std::vector<float>> lnp(nlev), zz(nlev);
  for (size_t k = 0; k < nlev; ++k) {
    in.get(gvp, static_cast<int>(k), lnp[k]);
    in.get(gvz, static_cast<int>(k), zz[k]);
    for (float & p : lnp[k]) p = (p != missing && p > 0.0f) ? std::log(p) : missing;
  }

  for (size_t jv = 0; jv < nvars; ++jv) {
    std::vector<float> pobs;
    if (channels_.empty()) {
      in.get(Variable(options_.pressure.value()), pobs);
    } else {
      in.get(Variable(options_.pressure.value(), channels_)[jv], pobs);
    }
    for (size_t jl = 0; jl < nlocs; ++jl) {
      out[jv][jl] = missing;
      if (pobs[jl] == missing || !(pobs[jl] > 0.0f)) continue;
      const double x = std::log(static_cast<double>(pobs[jl]));
      // bracketing levels in log(p) (either level ordering); else the nearest end
      double best = -1.0, zbest = missing;
      bool found = false;
      for (size_t k = 0; k + 1 < nlev && !found; ++k) {
        const float p0 = lnp[k][jl], p1 = lnp[k + 1][jl];
        const float z0 = zz[k][jl], z1 = zz[k + 1][jl];
        if (p0 == missing || p1 == missing || z0 == missing || z1 == missing) continue;
        if ((x - p0) * (x - p1) <= 0.0 && p0 != p1) {
          out[jv][jl] = static_cast<float>(z0 + (x - p0) / (p1 - p0) * (z1 - z0));
          found = true;
        }
      }
      if (found) continue;
      for (size_t k = 0; k < nlev; ++k) {
        if (lnp[k][jl] == missing || zz[k][jl] == missing) continue;
        const double d = std::abs(x - lnp[k][jl]);
        if (best < 0.0 || d < best) {
          best = d;
          zbest = zz[k][jl];
        }
      }
      out[jv][jl] = static_cast<float>(zbest);
    }
  }
  oops::Log::trace() << "HeightFromPressure compute complete" << std::endl;
}

// -----------------------------------------------------------------------------

const ufo::Variables & HeightFromPressure::requiredVariables() const {
  return invars_;
}

// -----------------------------------------------------------------------------

}  // namespace ufo
