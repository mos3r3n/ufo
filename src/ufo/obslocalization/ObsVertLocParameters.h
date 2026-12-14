/*
 * (C) Copyright 2020-2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_OBSLOCALIZATION_OBSVERTLOCPARAMETERS_H_
#define UFO_OBSLOCALIZATION_OBSVERTLOCPARAMETERS_H_

#include <cmath>
#include <string>
#include <utility>

#include "oops/util/missingValues.h"
#include "oops/util/parameters/OptionalParameter.h"
#include "oops/util/parameters/Parameter.h"
#include "ufo/obslocalization/ObsLocalizationParametersBase.h"

namespace ufo {

/// \brief Options controlling vertical localization
class ObsVertLocParameters : public ObsLocalizationParametersBase {
  OOPS_CONCRETE_PARAMETERS(ObsVertLocParameters, ObsLocalizationParametersBase)

 public:
  /// Localization lengthscale (find all obs within the distance from reference point)
  oops::Parameter<double> lengthscale{"vertical lengthscale",
                        "lengthscale for localization beyond which localization is set to zero",
                        0.0, this};

  oops::Parameter<bool> logTransform{"apply log transformation",
                        "apply localization function to the logarithm of the distance",
                        false, this};

  oops::Parameter<std::string> iodaVerticalCoordinateGroup{"ioda vertical coordinate group",
                       "group in the ioda file that stores vertical coordinate (default MetaData)",
                       "MetaData", this};

  oops::Parameter<std::string> iodaVerticalCoordinate{"ioda vertical coordinate",
                       "field in the ioda file that stores vertical coordinate", this};

  oops::Parameter<std::string> localizationFunction{"localization function",
                       "localization function (e.g. Box Car, Gaspari Cohn, SOAR", this};

  oops::OptionalParameter<int> maxnobs{"max nobs",
                       "maximum number of obs to include in localization", this};

  oops::Parameter<double> SOARexpDecayH{"soar decay",
                       "soar decay",
                       util::missingValue<double>(), this};

  oops::Parameter<bool> assignConstantVcoordToObs{"assign constant vertical coordinate to obs",
                        "assign constant vertical coordinate to obs (e.g. for surface obs)",
                        false, this};

  oops::Parameter<float> constantVcoordValue{"constant vertical coordinate value",
                       "value of the constant vertical coordinate",
                       util::missingValue<float>(), this};

  /// Vertical coordinate per channel: read "ioda vertical coordinate" from
  /// "ioda vertical coordinate group" for each channel of the assimilated variables (e.g.
  /// DerivedMetaData/pressureAtPeakOfWeightingFunction filled from the CRTM ObsDiagnostic
  /// pressure_at_peak_of_weightingfunction), so that each channel is localized at its own
  /// height. Observations with a missing coordinate get no weight. "max nobs" is not used.
  oops::Parameter<bool> channelDependentVcoord{"channel dependent vertical coordinate",
                        "vertical coordinate given per channel", false, this};

  /// Convert an observation vertical coordinate given as pressure [Pa] to height [m],
  /// z = H ln(101325 / p) with this scale height H [m], e.g. when the model's 3D iterator
  /// gives height (MPAS-JEDI) but the coordinate is a pressure (peak of the weighting
  /// function). Applied before "apply log transformation".
  oops::OptionalParameter<double> pressureToHeightScaleHeight{
                        "convert pressure to height with scale height",
                        "scale height [m] to convert a pressure coordinate to height", this};

  /// returns distance between points \p p1 and \p p2
  double distance(const double & vCoord1, const double & vCoord2) const {
      return std::abs(vCoord1 - vCoord2);
    }
};

}  // namespace ufo

#endif  // UFO_OBSLOCALIZATION_OBSVERTLOCPARAMETERS_H_
