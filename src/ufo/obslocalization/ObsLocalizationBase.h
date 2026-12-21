/*
 * (C) Copyright 2020-2021 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>
#include <boost/noncopyable.hpp>

#include "eckit/config/Configuration.h"
#include "eckit/geometry/Point3.h"
#include "ioda/ObsSpace.h"
#include "ioda/ObsVector.h"
#include "oops/util/Logger.h"
#include "oops/util/Printable.h"

namespace ufo {

/// Base class for observation-space localization.
template<typename ITERATOR>
class ObsLocalizationBase : public util::Printable,
                            private boost::noncopyable {
 public:
  ObsLocalizationBase() = default;
  virtual ~ObsLocalizationBase() = default;

  /// compute obs-space localization: update \p locfactor with observation-space
  /// localization values between observations and \p point in model-space.
  /// Set \p locfactor to missing value for observations that are not local.
  virtual void computeLocalization(const ITERATOR & point, ioda::ObsVector & locfactor) const = 0;

  /// compute localization between an observation and a point in model-space, or
  /// between two observations. Return values should be between 0.0 and 1.0, inclusive,
  /// with 0 indicating that the points are outside of localization.
  virtual double computeLocalization(const eckit::geometry::Point3 &,
                                     const eckit::geometry::Point3 &) const {
    // NOTE, this really should be a pure virtual method, but since not all
    // ObsLocalizationBase derived classes will be implementing this method yet,
    // we are providing a default implementation.
    ABORT("computeLocalization(Point3,Point3) not implemented for this ObsLocalization class");
    return 0.0;}

  /// Sparse form of computeLocalization for the local ensemble solvers: the local observations
  /// of \p point as ObsVector element indices (increasing, jvar + jloc * nvars) and their
  /// factors in \p value, without touching the other observations. \p select: true for the
  /// first localization of an obs space (the list is filled from scratch), false for the next
  /// ones (the list from the previous ones is filtered and its factors multiplied, as in the
  /// dense form). \p size: the length of the dense ObsVector (for a consistency check).
  /// Returns false if not available (e.g. a localization that needs all observations); the
  /// caller then uses the dense form for that obs space.
  virtual bool computeLocalizationSparse(const ITERATOR & point, std::vector<size_t> & index,
                                         std::vector<double> & value, bool select,
                                         size_t & size) const {
    return false;
  }

  /// Sparse form at a given model-space location \p point (longitude, latitude and vertical
  /// coordinate, as a GeometryIterator gives them) instead of a grid point: e.g. the upstream
  /// point of EFSO's moving localization. Same conventions as computeLocalizationSparse.
  virtual bool computeLocalizationSparseAt(const eckit::geometry::Point3 & point,
                                           std::vector<size_t> & index,
                                           std::vector<double> & value, bool select,
                                           size_t & size) const {
    return false;
  }

  /// Vertical coordinate of ObsVector element \p jelement (location * nvars + variable), in
  /// the units of the model's 3D geometry iterator, for the sequential solvers: they pass it as
  /// the third coordinate of the observation's Point3 to computeLocalization(Point3, Point3).
  /// Returns false if this localization has no vertical coordinate.
  virtual bool verticalCoordinate(const size_t jelement, double & vcoord) const {
    return false;
  }
};

// =============================================================================

/// ObsLocalization Factory
template <typename ITERATOR>
class ObsLocalizationFactory {
 public:
  static std::unique_ptr<ObsLocalizationBase<ITERATOR>> create(const eckit::Configuration &,
                                                               ioda::ObsSpace &);
 protected:
  explicit ObsLocalizationFactory(const std::string &);
  virtual ~ObsLocalizationFactory() = default;
 private:
  virtual ObsLocalizationBase<ITERATOR> * make(const eckit::Configuration &,
                                               ioda::ObsSpace &) = 0;
  static std::map < std::string, ObsLocalizationFactory<ITERATOR> * > & getMakers() {
    static std::map < std::string, ObsLocalizationFactory<ITERATOR> * > makers_;
    return makers_;
  }
};

// -----------------------------------------------------------------------------

template<class ITERATOR, class T>
class ObsLocalizationMaker : public ObsLocalizationFactory<ITERATOR> {
  virtual ObsLocalizationBase<ITERATOR> * make(const eckit::Configuration & conf,
                                               ioda::ObsSpace & obspace)
    { return new T(conf, obspace); }
 public:
  explicit ObsLocalizationMaker(const std::string & name) :
    ObsLocalizationFactory<ITERATOR>(name) {}
};

// -----------------------------------------------------------------------------

template <typename ITERATOR>
ObsLocalizationFactory<ITERATOR>::ObsLocalizationFactory(const std::string & name) {
  if (getMakers().find(name) != getMakers().end()) {
    throw std::runtime_error(name + " already registered in obs localization factory.");
  }
  getMakers()[name] = this;
}

// -----------------------------------------------------------------------------

template <typename ITERATOR>
std::unique_ptr<ObsLocalizationBase<ITERATOR>> ObsLocalizationFactory<ITERATOR>::create(
                              const eckit::Configuration & conf, ioda::ObsSpace & obspace) {
  oops::Log::trace() << "ObsLocalizationBase<ITERATOR>::create starting" << std::endl;
  const std::string id = conf.getString("localization method");
  typename std::map<std::string, ObsLocalizationFactory<ITERATOR>*>::iterator
    jloc = getMakers().find(id);
  if (jloc == getMakers().end()) {
    throw std::runtime_error(id + " does not exist in obs localization factory.");
  }
  std::unique_ptr<ObsLocalizationBase<ITERATOR>> ptr(jloc->second->make(conf, obspace));
  oops::Log::trace() << "ObsLocalizationBase<ITERATOR>::create done" << std::endl;
  return ptr;
}

// -----------------------------------------------------------------------------

}  // namespace ufo
