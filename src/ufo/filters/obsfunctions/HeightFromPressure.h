/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_FILTERS_OBSFUNCTIONS_HEIGHTFROMPRESSURE_H_
#define UFO_FILTERS_OBSFUNCTIONS_HEIGHTFROMPRESSURE_H_

#include <string>
#include <vector>

#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/Parameters.h"
#include "oops/util/parameters/RequiredParameter.h"
#include "ufo/filters/obsfunctions/ObsFunctionBase.h"
#include "ufo/filters/Variables.h"

namespace ufo {

/// \brief Options of HeightFromPressure
class HeightFromPressureParameters : public oops::Parameters {
  OOPS_CONCRETE_PARAMETERS(HeightFromPressureParameters, Parameters)

 public:
  /// Pressure [Pa] to convert, e.g. MetaData/pressure or
  /// ObsDiag/pressure_at_peak_of_weightingfunction (with channels)
  oops::RequiredParameter<std::string> pressure{"pressure", this};
  /// Channels of the pressure variable (empty: no channels)
  oops::Parameter<std::string> channelList{"channels", "", this};
  /// GeoVaLs pressure profile [Pa]
  oops::Parameter<std::string> geovalsPressure{"geovals pressure", "air_pressure", this};
  /// GeoVaLs height profile [m] on the same levels as the pressure profile. The default is the
  /// geometric height above mean sea level, the vertical coordinate of MPAS-JEDI's 3D geometry
  /// iterator.
  oops::Parameter<std::string> geovalsHeight{"geovals height", "height_above_mean_sea_level",
                                             this};
};

/// \brief Height [m] at a given pressure from the background profile at the observation location
///
/// Interpolates the GeoVaLs height profile linearly in log(pressure). Pressures outside the
/// profile take the height of the nearest end of the profile; missing pressures give missing
/// heights. Used to give pressure-located observations (satellite winds, aircraft, radiance
/// channels at the peak of their weighting function) a height for vertical localization with a
/// height-based model iterator, e.g.
///
///     - filter: Variable Assignment
///       assignments:
///       - name: DerivedMetaData/heightAtPeakOfWeightingFunction
///         channels: &ch 1-15
///         type: float
///         function:
///           name: ObsFunction/HeightFromPressure
///           channels: *ch
///           options:
///             pressure: ObsDiag/pressure_at_peak_of_weightingfunction
///             channels: *ch
class HeightFromPressure : public ObsFunctionBase<float> {
 public:
  explicit HeightFromPressure(const eckit::LocalConfiguration &);

  void compute(const ObsFilterData &, ioda::ObsDataVector<float> &) const;
  const ufo::Variables & requiredVariables() const;

 private:
  HeightFromPressureParameters options_;
  ufo::Variables invars_;
  std::vector<int> channels_;
};

}  // namespace ufo

#endif  // UFO_FILTERS_OBSFUNCTIONS_HEIGHTFROMPRESSURE_H_
