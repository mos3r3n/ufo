/*
 * (C) Copyright 2017-2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_OPERATORS_RTTOV_CPP_V14_RTTOVCPP_INTERFACE_H_
#define UFO_OPERATORS_RTTOV_CPP_V14_RTTOVCPP_INTERFACE_H_

#include <string>
#include <vector>

#include "ioda/ObsSpace.h"
#include "ioda/ObsVector.h"

#include "oops/base/Variables.h"
#include "oops/util/IntSetParser.h"
#include "oops/util/Logger.h"
#include "oops/util/missingValues.h"

#include "ufo/GeoVaLs.h"
#include "ufo/ObsBias.h"
#include "ufo/ObsDiagnostics.h"
#include "ufo/operators/rttov/CPP/ObsRadianceRTTOVCPPHydro.h"
#include "ufo/operators/rttov/CPP/ObsRadianceRTTOVCPPParameters.h"

#include "rttov/wrapper/RttovProfile.h"
#include "rttov/wrapper/RttovSafe.h"

namespace eckit { class Configuration; }

namespace ioda {
  class ObsSpace;
  class ObsVector;
}

namespace ufo {
  class GeoVaLs;
  class ObsDiagnostics;
}

namespace ufo {

/// Hydrometeor variable that has an RTTOV Jacobian, paired with its RTTOV item id.
struct RttovHydrometeor {
  std::string varName;
  rttov::itemIdType itemId;
};

/// Reads and validates the all-sky YAML options. Warns about, and drops, hydrometeor
/// names that RTTOV cannot use in the chosen spectral region, and warns when cloud
/// fraction is not listed (RTTOV's hydro_frac would then be zero).
RttovHydroConfig rttovcpp_hydroConfig(const ObsRadianceRTTOVCPPParameters & parameters);

/// Returns the hydrometeors in \p hydro.vars that have RTTOV Jacobians in the chosen
/// spectral region (cloud fraction is skipped). Empty if all-sky is off.
std::vector<RttovHydrometeor> rttovcpp_activeHydrometeors(const RttovHydroConfig & hydro);

void rttovcpp_interface(const GeoVaLs &, const ioda::ObsSpace & odb_,
                        rttov::RttovSafe & aRttov_,
                        const RttovHydroConfig & hydro,
                        const std::string CoefFileName,
                        const std::string HydrotableName,
                        const std::vector<int> channels_, std::size_t & nlevels,
                        std::vector<bool> & skip_profile);

void rttovcpp_setYdiag(const GeoVaLs &, rttov::RttovSafe & aRttov_,
                      ObsDiagnostics & d,
                      const std::vector<int> channels_, std::size_t & nlevels,
                      const RttovHydroConfig & hydro);

// -----------------------------------------------------------------------------

}  // namespace ufo
#endif  // UFO_OPERATORS_RTTOV_CPP_V14_RTTOVCPP_INTERFACE_H_
