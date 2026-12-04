/*
 * (C) Copyright 2021 UK Met Office
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 */

#ifndef UFO_OPERATORS_RTTOV_CPP_OBSRADIANCERTTOVCPPPARAMETERS_H_
#define UFO_OPERATORS_RTTOV_CPP_OBSRADIANCERTTOVCPPPARAMETERS_H_

#include <string>
#include <vector>

#include "oops/util/parameters/RequiredParameter.h"
#include "ufo/ObsOperatorParametersBase.h"

namespace ufo {

/// Configuration options recognized by the ObsRadianceRTTOVCPP operator.
class ObsRadianceRTTOVCPPParameters : public ObsOperatorParametersBase {
  OOPS_CONCRETE_PARAMETERS(ObsRadianceRTTOVCPPParameters, ObsOperatorParametersBase)

 public:
  oops::RequiredParameter<std::string> CoefPath
    {"CoefPath",
     "Path to optical depth coefficients file",
     this};

  oops::RequiredParameter<std::string> SensorID
    {"SensorID",
     "Name of optical depth coefficients file",
     this};

  oops::Parameter<bool> useHydrometeors{"use hydrometeors", false, this};
  oops::Parameter<std::vector<std::string>> hydrometeors{"hydrometeor variables", {}, this};
  oops::Parameter<std::string> hydroRegion
    {"hydrometeor spectral region",
     "Hydrometeor optical properties to use: 'mw' (rain, snow, graupel, cloud liquid water "
     "and cloud ice) or 'ir' (cloud liquid water with parameterised Deff and Baran cloud ice). "
     "The hydrotable file rttov_hydrotable_<SensorID>.dat in CoefPath must match.",
     "mw",
     this};
  oops::Parameter<bool> zeroHydroTLAD
    {"zero hydrometeor tlad",
     "Give non-zero hydrometeor TL/AD sensitivity in layers where the background has no "
     "hydrometeor (RTTOV opts%scatt%zero_hydro_tlad). MW only.",
     false,
     this};
};

}  // namespace ufo
#endif  // UFO_OPERATORS_RTTOV_CPP_OBSRADIANCERTTOVCPPPARAMETERS_H_
