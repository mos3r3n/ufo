/*
 * (C) Copyright 2025 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "eckit/config/Configuration.h"

#include "ioda/ObsSpace.h"
#include "ioda/ObsVector.h"
#include "ufo/obslocalization/ObsLocalizationBase.h"

#include "oops/util/Printable.h"

namespace ufo {

// -----------------------------------------------------------------------------
/// Observation space localization
template<typename ITERATOR>
class ObsLocalization : public util::Printable {
 public:
  ObsLocalization(const eckit::Configuration &, ioda::ObsSpace &);
  ~ObsLocalization();

  void computeLocalization(const ITERATOR &, ioda::ObsVector &) const;
  double computeLocalization(const eckit::geometry::Point3 &,
                             const eckit::geometry::Point3 &) const;
  /// Sparse form (see ObsLocalizationBase::computeLocalizationSparse)
  bool computeLocalizationSparse(const ITERATOR & iter, std::vector<size_t> & index,
                                 std::vector<double> & value, bool select, size_t & size) const {
    return obsloc_->computeLocalizationSparse(iter, index, value, select, size);
  }
  /// Sparse form at a model-space location (see ObsLocalizationBase::computeLocalizationSparseAt)
  bool computeLocalizationSparseAt(const eckit::geometry::Point3 & point,
                                   std::vector<size_t> & index, std::vector<double> & value,
                                   bool select, size_t & size) const {
    return obsloc_->computeLocalizationSparseAt(point, index, value, select, size);
  }
  /// Vertical coordinate of an ObsVector element (see ObsLocalizationBase::verticalCoordinate)
  bool verticalCoordinate(const size_t jelement, double & vcoord) const {
    return obsloc_->verticalCoordinate(jelement, vcoord);
  }

 private:
  void print(std::ostream &) const override;

  std::unique_ptr<ObsLocalizationBase<ITERATOR>> obsloc_;
};
// -----------------------------------------------------------------------------

template<typename ITERATOR>
ObsLocalization<ITERATOR>::ObsLocalization(const eckit::Configuration & config,
                                           ioda::ObsSpace & os)
  : obsloc_(ObsLocalizationFactory<ITERATOR>::create(config, os))
{}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
ObsLocalization<ITERATOR>::~ObsLocalization() {
  obsloc_.reset();
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
void ObsLocalization<ITERATOR>::computeLocalization(const ITERATOR & iter,
                                                    ioda::ObsVector & loc) const {
  obsloc_->computeLocalization(iter, loc);
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
double ObsLocalization<ITERATOR>::computeLocalization(const eckit::geometry::Point3 & p1,
                                                      const eckit::geometry::Point3 & p2) const {
  return obsloc_->computeLocalization(p1, p2);
}

// -----------------------------------------------------------------------------

template<typename ITERATOR>
void ObsLocalization<ITERATOR>::print(std::ostream & os) const {
  os << *obsloc_;
}

// -----------------------------------------------------------------------------

}  // namespace ufo
