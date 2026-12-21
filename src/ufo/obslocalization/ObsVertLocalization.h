/*
 * (C) Copyright 2020-2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_OBSLOCALIZATION_OBSVERTLOCALIZATION_H_
#define UFO_OBSLOCALIZATION_OBSVERTLOCALIZATION_H_

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <memory>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"
#include "eckit/geometry/Point3.h"

#include "ioda/ObsSpace.h"
#include "ioda/ObsVector.h"

#include "oops/base/ObsVariables.h"
#include "oops/generic/gc99.h"
#include "oops/generic/soar.h"
#include "oops/util/missingValues.h"

#include "ufo/obslocalization/ObsLocalizationBase.h"
#include "ufo/obslocalization/ObsVertLocParameters.h"

namespace ufo {

/// Vertical observation space localization
template<class ITERATOR>
class ObsVertLocalization: public ObsLocalizationBase<ITERATOR> {
 public:
  ObsVertLocalization(const eckit::Configuration &, const ioda::ObsSpace &);

  /// Compute localization and save localization values in \p locvector.
  /// Missing values indicate that observation is outside of localization.
  /// The lengthscale from ObsVertLocParameters is used.
  void computeLocalization(const ITERATOR &,
                           ioda::ObsVector & locvector) const override;

  /// Sparse form: filters the local observations of the previous localizations and multiplies
  /// their factors, as the dense form does. Not available as the first localization of an obs
  /// space (it would select among all observations) or with "max nobs" (a selection over all
  /// observations): returns false, and the dense form is used.
  bool computeLocalizationSparse(const ITERATOR &, std::vector<size_t> & index,
                                 std::vector<double> & value, bool select,
                                 size_t & size) const override;
  /// Sparse form at any location (only its vertical coordinate, the third, is used)
  bool computeLocalizationSparseAt(const eckit::geometry::Point3 &, std::vector<size_t> & index,
                                   std::vector<double> & value, bool select,
                                   size_t & size) const override;

  /// Localization between two points from their third coordinates (vertical coordinates in
  /// the raw units: the log transformation, if any, is applied here), for the sequential
  /// solvers. A NaN coordinate (no vertical coordinate: an observation of an obs space without
  /// vertical localization) gives 1; a missing one gives 0.
  double computeLocalization(const eckit::geometry::Point3 &,
                             const eckit::geometry::Point3 &) const override;

  /// Raw vertical coordinate of ObsVector element \p jelement (per channel if "channel
  /// dependent vertical coordinate"); missing value where it is missing.
  bool verticalCoordinate(const size_t jelement, double & vcoord) const override;

 protected:
  struct LocalObs {
    /// The list of indexes for ObsVector pointing to the valid local obs.
    std::vector<int> index;

    /// The vertical distance of each local ob from the search point.
    std::vector<double> distance;

    /// The maximum search distance that was used for this local obs search.
    double lengthscale;
  };

  /// For a given distance, returns the local observations and their distances.
  /// Intended to be called by \c computeLocalization() .
  const LocalObs getLocalObs(const ITERATOR &, double lengthscale) const;

  /// Compute localization using the set of \p localobs and save
  /// localization values in \p locvector. Missing values are set for obs
  /// outside of localization.
  /// Intended to be called by \c computeLocalization() .
  void localizeLocalObs(const ITERATOR &,
                                ioda::ObsVector & locvector,
                                const LocalObs & localobs) const;

  /// Localization with a vertical coordinate per channel ("channel dependent vertical
  /// coordinate"): multiplies \p locvector entry by entry.
  void localizePerChannel(const ITERATOR &, ioda::ObsVector & locvector) const;

  /// Localization factor for a vertical distance (0 outside the lengthscale).
  double localizationFactor(double distance) const;

  /// Get the lengthscale specified in the parameters.
  double lengthscale() const {return options_.lengthscale;}

 private:
  ObsVertLocParameters options_;
  std::vector<float> vCoord_;
  std::vector<std::vector<double>> vCoordCh_;   ///< [channel][location], per-channel coordinate
  std::vector<double> vCoordRaw_;               ///< vCoord_ before the log transformation
  std::vector<std::vector<double>> vCoordChRaw_;   ///< vCoordCh_ before the log transformation
  size_t nvars_ = 0;   ///< variables per location in the ObsVector (assimilated variables)

  void print(std::ostream &) const override;

  /// TODO(travis) distribution name is needed for temporary fix, should be removed eventually
  std::string distName_;
};

// -----------------------------------------------------------------------------

template<typename ITERATOR>
ObsVertLocalization<ITERATOR>::ObsVertLocalization(const eckit::Configuration & config,
                                                const ioda::ObsSpace & obsspace)
  : options_()
{
  options_.validateAndDeserialize(config);
  nvars_ = obsspace.assimvariables().size();
  // check that this distribution supports local obs space
  // TODO(travis) this has been moved to computeLocalization as a quick fix for a bug.
  distName_ = obsspace.distribution()->name();

  // Get vertical coordinate of all observations.
  if (options_.channelDependentVcoord.value()) {
    const oops::ObsVariables & vars = obsspace.assimvariables();
    const std::vector<int> & channels = vars.channels();
    if (channels.empty() || channels.size() != vars.size()) {
      throw eckit::BadParameter("ObsVertLocalization: channel dependent vertical coordinate "
                                "needs channel variables (e.g. brightnessTemperature)", Here());
    }
    const double missing = util::missingValue<double>();
    vCoordCh_.resize(channels.size());
    for (size_t jch = 0; jch < channels.size(); ++jch) {
      obsspace.get_db(options_.iodaVerticalCoordinateGroup, options_.iodaVerticalCoordinate,
                      vCoordCh_[jch], {channels[jch]});
      vCoordChRaw_.push_back(vCoordCh_[jch]);
      if (options_.logTransform.value()) {
        for (double & v : vCoordCh_[jch]) {
          if (v == missing || !std::isfinite(v) || v < 0.0) {
            v = missing;
          } else {
            v = std::log(v == 0.0 ? FLT_EPSILON : v);
          }
        }
      }
    }
  } else if (options_.assignConstantVcoordToObs.value()) {
    vCoord_.resize(obsspace.nlocs(), options_.constantVcoordValue.value() );
  } else {
    obsspace.get_db(options_.iodaVerticalCoordinateGroup, options_.iodaVerticalCoordinate, vCoord_);
  }
  vCoordRaw_.assign(vCoord_.begin(), vCoord_.end());
  if (options_.logTransform.value()) {
    for (unsigned int jj = 0; jj < vCoord_.size(); ++jj) {
      if (vCoord_[jj] == 0) { vCoord_[jj] = FLT_EPSILON; }
      vCoord_[jj] = log(vCoord_[jj]);
    }
  }
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
void ObsVertLocalization<ITERATOR>::computeLocalization(const ITERATOR & i,
                                                 ioda::ObsVector & locvector) const {
  oops::Log::trace() << "ObsVertLocalization::computeLocalization" << std::endl;

  if (options_.channelDependentVcoord.value()) {
    localizePerChannel(i, locvector);
    return;
  }

  // get the set of local observations using the lengthscale given in the
  // config file options.
  const LocalObs & localobs = getLocalObs(i, options_.lengthscale);

  // compute localization of those local obs. Note that since this is
  // a virtual method, it could be overriden by dervied classes
  localizeLocalObs(i, locvector, localobs);
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
void ObsVertLocalization<ITERATOR>::localizeLocalObs(const ITERATOR & i,
                                              ioda::ObsVector & locvector,
                                              const LocalObs & localobs) const {
  oops::Log::trace() << "ObsVertLocalization::computeLocalization(lengthscale)" << std::endl;

  const double missing = util::missingValue<double>();
  const size_t nvars = locvector.nvars();
  const size_t nlocal = localobs.index.size();

  ioda::ObsVector locvectorTmp(locvector);
  for (size_t jj = 0; jj < locvector.size(); ++jj) {
    locvector[jj] = missing;
  }

  if (options_.localizationFunction.value().compare("Box Car") == 0) {
      for (size_t jlocal = 0; jlocal < nlocal; ++jlocal) {
        for (size_t jvar = 0; jvar < nvars; ++jvar) {
          locvector[jvar + localobs.index[jlocal] * nvars] =
            locvectorTmp[jvar + localobs.index[jlocal] * nvars];
        }
      }
  } else if (options_.localizationFunction.value().compare("Gaspari Cohn") == 0) {
      for (size_t jlocal = 0; jlocal < nlocal; ++jlocal) {
        double locFactor = oops::gc99(localobs.distance[jlocal] / localobs.lengthscale);
        for (size_t jvar = 0; jvar < nvars; ++jvar) {
          locvector[jvar + localobs.index[jlocal] * nvars] = locFactor*
            locvectorTmp[jvar + localobs.index[jlocal] * nvars];
        }
      }
  } else if (options_.localizationFunction.value().compare("SOAR") == 0) {
      const double SOARexpDecayH = options_.SOARexpDecayH;
      if (SOARexpDecayH == util::missingValue<double>()) {
        std::string message = "soar horizontal decay parameter is not specified";
        throw eckit::BadParameter(message);
      }
      for (size_t jlocal = 0; jlocal < nlocal; ++jlocal) {
        double locFactor = oops::soar(localobs.distance[jlocal]*SOARexpDecayH);
        for (size_t jvar = 0; jvar < nvars; ++jvar) {
          locvector[jvar + localobs.index[jlocal] * nvars] = locFactor*
            locvectorTmp[jvar + localobs.index[jlocal] * nvars];
        }
      }
  } else {
      std::string message = "Vertical correlation function not recognized "
                            +options_.localizationFunction.value();
      throw eckit::BadParameter(message);
  }

  // make sure that locvector has the same missing value as on input
  for (size_t jj = 0; jj < locvector.size(); ++jj) {
    if (locvectorTmp[jj] == missing) {locvector[jj] = missing;}
  }
}

template<typename ITERATOR>
const typename ObsVertLocalization<ITERATOR>::LocalObs
ObsVertLocalization<ITERATOR>::getLocalObs(const ITERATOR & i,
                                    double lengthscale) const {
  oops::Log::trace() << "ObsVertLocalization::getLocalObs" << std::endl;

  if ( lengthscale <= 0.0 ) {
    throw eckit::BadParameter("lengthscale parameter should be >= 0.0");
  }

  // check that this distribution supports local obs space
  // TODO(travis) this should be in the constructor, but currently
  //  breaks LETKF when using a split observer/solver
  if ( distName_ != "Halo" && distName_ != "InefficientDistribution" ) {
    std::string message = "Can not use ObsVertLocalization with distribution=" + distName_;
    throw eckit::BadParameter(message);
  }

  LocalObs localobs;
  localobs.lengthscale = lengthscale;

  eckit::geometry::Point3 refPoint = *i;
  double vCoordAtIterator = refPoint[2];
  if (options_.logTransform.value()) {
    if (vCoordAtIterator == 0) { vCoordAtIterator = FLT_EPSILON; }
    vCoordAtIterator = log(vCoordAtIterator);
  }
  size_t nlocs = vCoord_.size();
  for (unsigned int jj = 0; jj < nlocs; ++jj) {
    double localDist = options_.distance(vCoordAtIterator, vCoord_[jj]);
    if ( localDist < lengthscale ) {
      localobs.index.push_back(jj);
      localobs.distance.push_back(localDist);
    }
  }
  // truncate to maxnobs if needed
  const boost::optional<int> & maxnobs = options_.maxnobs;
  if ( (maxnobs != boost::none) && (static_cast<int>(localobs.index.size()) > *maxnobs ) ) {
    for (unsigned int jj = 0; jj < localobs.index.size(); ++jj) {
        oops::Log::debug() << "Before sort [i, d]: " << localobs.index[jj]
            << " , " << localobs.distance[jj] << std::endl;
    }
    // Construct a temporary paired vector to do the sorting
    std::vector<std::pair<std::size_t, double>> localObsIndDistPair;
    for (unsigned int jj = 0; jj < localobs.distance.size(); ++jj) {
      localObsIndDistPair.push_back(std::make_pair(localobs.index[jj], localobs.distance[jj]));
    }

    // Use a lambda function to implement an ascending sort.
    sort(localObsIndDistPair.begin(), localObsIndDistPair.end(),
         [](const std::pair<std::size_t, double> & p1,
            const std::pair<std::size_t, double> & p2){
              return(p1.second < p2.second);
            });

    // Unpair the sorted pair vector
    for (unsigned int jj = 0; jj < localobs.distance.size(); ++jj) {
      localobs.index[jj] = localObsIndDistPair[jj].first;
      localobs.distance[jj] = localObsIndDistPair[jj].second;
    }

    // Truncate to maxNobs length
    localobs.index.resize(*maxnobs);
    localobs.distance.resize(*maxnobs);
  }

  return localobs;
}


// -----------------------------------------------------------------------------

template<typename ITERATOR>
bool ObsVertLocalization<ITERATOR>::computeLocalizationSparse(const ITERATOR & i,
                                                          std::vector<size_t> & index,
                                                          std::vector<double> & value,
                                                          bool select, size_t & size) const {
  return computeLocalizationSparseAt(*i, index, value, select, size);
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
bool ObsVertLocalization<ITERATOR>::computeLocalizationSparseAt(
    const eckit::geometry::Point3 & refPoint, std::vector<size_t> & index,
    std::vector<double> & value, bool select, size_t & size) const {
  oops::Log::trace() << "ObsVertLocalization::computeLocalizationSparse" << std::endl;
  if (select || options_.maxnobs.value() != boost::none) return false;
  if (options_.lengthscale <= 0.0) {
    throw eckit::BadParameter("vertical lengthscale parameter should be > 0.0");
  }
  if (distName_ != "Halo" && distName_ != "InefficientDistribution") {
    throw eckit::BadParameter("Can not use ObsVertLocalization with distribution=" + distName_);
  }
  const double missing = util::missingValue<double>();
  const bool perChannel = options_.channelDependentVcoord.value();
  const size_t nvars = perChannel ? vCoordCh_.size() : nvars_;
  const size_t nlocs = perChannel ? (vCoordCh_.empty() ? 0 : vCoordCh_[0].size())
                                  : vCoord_.size();
  size = nlocs * nvars;

  double vAt = refPoint[2];
  if (options_.logTransform.value()) {
    if (vAt == 0) { vAt = FLT_EPSILON; }
    vAt = std::log(vAt);
  }
  size_t kept = 0;
  for (size_t jj = 0; jj < index.size(); ++jj) {
    const size_t jloc = index[jj] / nvars;
    const size_t jvar = index[jj] % nvars;
    const double vc = perChannel ? vCoordCh_[jvar][jloc] : static_cast<double>(vCoord_[jloc]);
    if (perChannel && vc == missing) continue;
    const double dist = options_.distance(vAt, vc);
    if (!(dist < options_.lengthscale)) continue;   // outside the localization
    const double fac = localizationFactor(dist);
    if (!(fac > 0.0) || !(value[jj] * fac > 0.0)) continue;
    index[kept] = index[jj];
    value[kept] = value[jj] * fac;
    ++kept;
  }
  index.resize(kept);
  value.resize(kept);
  return true;
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
double ObsVertLocalization<ITERATOR>::localizationFactor(double distance) const {
  const double ls = options_.lengthscale;
  if (distance >= ls) return 0.0;
  const std::string & fn = options_.localizationFunction.value();
  if (fn == "Box Car") return 1.0;
  if (fn == "Gaspari Cohn") return oops::gc99(distance / ls);
  if (fn == "SOAR") {
    if (options_.SOARexpDecayH == util::missingValue<double>()) {
      throw eckit::BadParameter("soar decay parameter is not specified");
    }
    return oops::soar(distance * options_.SOARexpDecayH);
  }
  throw eckit::BadParameter("Vertical correlation function not recognized " + fn);
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
void ObsVertLocalization<ITERATOR>::localizePerChannel(const ITERATOR & i,
                                                       ioda::ObsVector & locvector) const {
  oops::Log::trace() << "ObsVertLocalization::localizePerChannel" << std::endl;
  if (options_.lengthscale <= 0.0) {
    throw eckit::BadParameter("vertical lengthscale parameter should be > 0.0");
  }
  if (distName_ != "Halo" && distName_ != "InefficientDistribution") {
    throw eckit::BadParameter("Can not use ObsVertLocalization with distribution=" + distName_);
  }
  const double missing = util::missingValue<double>();
  const size_t nvars = locvector.nvars();
  ASSERT(nvars == vCoordCh_.size());
  const size_t nlocs = nvars > 0 ? locvector.size() / nvars : 0;

  eckit::geometry::Point3 refPoint = *i;
  double vAt = refPoint[2];
  if (options_.logTransform.value()) {
    if (vAt == 0) { vAt = FLT_EPSILON; }
    vAt = std::log(vAt);
  }
  for (size_t jloc = 0; jloc < nlocs; ++jloc) {
    for (size_t jvar = 0; jvar < nvars; ++jvar) {
      const size_t idx = jvar + jloc * nvars;
      if (locvector[idx] == missing) continue;
      const double vc = vCoordCh_[jvar][jloc];
      const double fac = (vc == missing) ? 0.0 :
                         localizationFactor(options_.distance(vAt, vc));
      if (fac > 0.0) {
        locvector[idx] *= fac;
      } else {
        locvector[idx] = missing;   // outside the localization: no weight
      }
    }
  }
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
double ObsVertLocalization<ITERATOR>::computeLocalization(
      const eckit::geometry::Point3 & p1, const eckit::geometry::Point3 & p2) const {
  double v1 = p1[2], v2 = p2[2];
  if (std::isnan(v1) || std::isnan(v2)) return 1.0;
  const double missing = util::missingValue<double>();
  if (v1 == missing || v2 == missing) return 0.0;
  if (options_.logTransform.value()) {
    if (v1 <= 0.0 || v2 <= 0.0) {
      if (v1 < 0.0 || v2 < 0.0) return 0.0;
      if (v1 == 0.0) v1 = FLT_EPSILON;
      if (v2 == 0.0) v2 = FLT_EPSILON;
    }
    v1 = std::log(v1);
    v2 = std::log(v2);
  }
  return localizationFactor(options_.distance(v1, v2));
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
bool ObsVertLocalization<ITERATOR>::verticalCoordinate(const size_t jelement,
                                                       double & vcoord) const {
  const double missing = util::missingValue<double>();
  if (options_.channelDependentVcoord.value()) {
    const size_t nch = vCoordChRaw_.size();
    if (nch == 0) return false;
    const size_t jch = jelement % nch, jloc = jelement / nch;
    vcoord = jloc < vCoordChRaw_[jch].size() ? vCoordChRaw_[jch][jloc] : missing;
  } else {
    const size_t nv = std::max<size_t>(nvars_, 1);
    const size_t jloc = jelement / nv;
    vcoord = jloc < vCoordRaw_.size() ? vCoordRaw_[jloc] : missing;
    if (vcoord == util::missingValue<float>()) vcoord = missing;
  }
  return true;
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
void ObsVertLocalization<ITERATOR>::print(std::ostream & os) const {
  os << "ObsVertLocalization with " << options_.lengthscale
     << " lengthscale and " << options_.localizationFunction.value()
     << " localization function"<< std::endl;
}

}  // namespace ufo

#endif  // UFO_OBSLOCALIZATION_OBSVERTLOCALIZATION_H_
