/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_OPERATORS_RTTOV_CPP_OBSRADIANCERTTOVCPPHYDRO_H_
#define UFO_OPERATORS_RTTOV_CPP_OBSRADIANCERTTOVCPPHYDRO_H_

#include <string>
#include <vector>

namespace ufo {

/// Which set of RTTOV hydrometeor optical properties (hydrotable) is used.
enum class RttovHydroRegion {
  MW,  ///< MW hydrotable: rain, snow, graupel, cloud liquid water, cloud ice
  IR   ///< UV/VIS/IR hydrotable: cloud liquid (Deff-parameterised) and Baran ice
};

/// All-sky (hydrometeor) settings of the RTTOVCPP operator, validated from YAML.
struct RttovHydroConfig {
  bool use = false;                                ///< "use hydrometeors"
  RttovHydroRegion region = RttovHydroRegion::MW;  ///< "hydrometeor spectral region"
  /// Model fields to request: recognised hydrometeors for \c region, plus cloud fraction
  /// if listed. Names that RTTOV cannot use for \c region are removed (with a warning).
  std::vector<std::string> vars;
  bool zeroTLAD = false;                           ///< "zero hydrometeor tlad"
};

/// GeoVaL name of the cloud fraction passed to RTTOV as hydro_frac.
inline const std::string & rttovCloudFractionName() {
  static const std::string name = "cloud_area_fraction_in_atmosphere_layer";
  return name;
}

}  // namespace ufo

#endif  // UFO_OPERATORS_RTTOV_CPP_OBSRADIANCERTTOVCPPHYDRO_H_
