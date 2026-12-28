#pragma once

#include "obdeect/ray_tracing/model.hpp"

#include <algorithm>
#include <cstddef>
#include <optional>
#include <vector>

namespace obdeect::ray_tracing {

namespace detail {

// Upper bound of Response::at(wavelength, any angle): the angle interpolation
// is a convex combination of node values, so the largest node of the two
// interpolated wavelength rows bounds it. Same wavelength arithmetic as
// Response::at.
inline double response_bound(const Response &r, double wavelength_nm) {
  const double position = std::clamp((wavelength_nm - r.wavelength_min_nm) / r.wavelength_step_nm,
                                     0.0, static_cast<double>(r.wavelength_count - 1));
  const auto w = std::min(static_cast<std::size_t>(position), r.wavelength_count - 1);
  const double fw = position - static_cast<double>(w);
  const std::size_t w1 = std::min(w + 1, r.wavelength_count - 1);
  const std::size_t na = r.incidence_deg.size();
  double bound = r.values[w * na] * (1 - fw) + r.values[w1 * na] * fw;
  for (std::size_t j = 1; j < na; ++j)
    bound = std::max(bound, r.values[w * na + j] * (1 - fw) + r.values[w1 * na + j] * fw);
  return bound;
}

// Largest node of a degradation map (the factor of its bound); 1 without a map.
inline double degradation_maximum(const Mirror &mirror) {
  return mirror.degradation ? *std::max_element(mirror.degradation->values.begin(),
                                                mirror.degradation->values.end())
                            : 1.0;
}

// Bound of the mirror's response at a wavelength, given degradation_maximum(mirror).
// Bilinear interpolation never exceeds the largest node; outside the map the value is
// either the edge value or 0.
inline double response_bound(const Mirror &mirror, double wavelength_nm, double degradation_max) {
  double bound = 1.0;
  if (mirror.reflectivity)
    bound *= response_bound(*mirror.reflectivity, wavelength_nm);
  double element_bound = 0.0;
  const auto include = [&](const ElementOptics &optics) {
    element_bound = std::max(
        element_bound, optics.reflectivity ? response_bound(*optics.reflectivity, wavelength_nm)
                                           : (mirror.reflectivity ? 0.0 : 1.0));
  };
  for (const auto &facet : mirror.facets)
    include(facet.optics);
  for (const auto &segment : mirror.segments)
    include(segment.optics);
  if (element_bound > 0.0) {
    if (mirror.reflectivity)
      bound = std::max(bound, element_bound);
    else
      bound = element_bound;
  }
  if (mirror.degradation)
    bound *= degradation_max;
  return bound;
}

// The bound of one mirror, prepared once: the facets and segments of a real mirror nearly all
// carry the same reflectivity, so the distinct ones are collected (max over them equals the max
// over all elements, bit for bit) and a wavelength costs one lookup per distinct response.
// A default-constructed one holds no mirror and must not be evaluated (ResponseBound tracks that).
class MirrorBound {
public:
  MirrorBound() = default;
  explicit MirrorBound(const Mirror &mirror)
      : mirror_(&mirror), degradation_max_(degradation_maximum(mirror)) {
    const auto include = [&](const ElementOptics &optics) {
      if (!optics.reflectivity) {
        has_plain_ = true;
        return;
      }
      const Response &r = *optics.reflectivity;
      for (const Response *known : distinct_)
        if (same(*known, r))
          return;
      distinct_.push_back(&r);
    };
    for (const auto &facet : mirror.facets)
      include(facet.optics);
    for (const auto &segment : mirror.segments)
      include(segment.optics);
  }

  // Same value as response_bound(mirror, wavelength_nm, degradation_maximum(mirror)).
  [[nodiscard]] double at(double wavelength_nm) const {
    double bound = 1.0;
    if (mirror_->reflectivity)
      bound *= response_bound(*mirror_->reflectivity, wavelength_nm);
    double element_bound = 0.0;
    if (has_plain_)
      element_bound = std::max(element_bound, mirror_->reflectivity ? 0.0 : 1.0);
    for (const Response *r : distinct_)
      element_bound = std::max(element_bound, response_bound(*r, wavelength_nm));
    if (element_bound > 0.0) {
      if (mirror_->reflectivity)
        bound = std::max(bound, element_bound);
      else
        bound = element_bound;
    }
    if (mirror_->degradation)
      bound *= degradation_max_;
    return bound;
  }

private:
  static bool same(const Response &a, const Response &b) {
    return a.wavelength_min_nm == b.wavelength_min_nm &&
           a.wavelength_step_nm == b.wavelength_step_nm &&
           a.wavelength_count == b.wavelength_count && a.incidence_deg == b.incidence_deg &&
           a.values == b.values;
  }

  const Mirror *mirror_{nullptr};
  double degradation_max_{1.0};
  bool has_plain_ = false;
  std::vector<const Response *> distinct_;
};

} // namespace detail

// Throws ModelError for a telescope transmission whose maximum is not known.
inline void validate_bound_support(const OpticalModel &model) {
  if (const auto &t = model.telescope_transmission)
    if (!(t->amplitude >= 0.0 && t->power > 0.0 && t->angular_scale_rad > 0.0 &&
          t->outer_power >= 0.0))
      throw ModelError("response_bound: unsupported telescope transmission");
}

// An upper bound of the weight factor that trace_photon with apply_responses
// can apply to a photon of this wavelength: reflectivities, degradation maps
// and the telescope transmission. Throws ModelError for a transmission whose
// maximum is not known.
//
// The bound is the scale of the bunch unweighting: a photon is kept with probability
// weight / bound (at most one). A photon whose weight exceeds the bound (a direct
// detection without reflection, or a detection that reflects on fewer mirrors than
// the sequence) is kept with probability one and carries the excess in its weight,
// so the estimator stays unbiased (trace_bunches). The bound is tight for the
// sequential photons, which therefore keep their output.
// The same bound for many wavelengths of one model: the degradation maxima are computed once.
// The model must outlive the object. With `direct` (trace_photon's direct path: no mirror and
// no telescope transmission act) the bound is that of the camera window and the camera
// transmission only.
class ResponseBound {
public:
  explicit ResponseBound(const OpticalModel &model, bool direct = false)
      : model_(model), primary_(model.primary), direct_(direct) {
    if (model.secondary) {
      secondary_ = detail::MirrorBound(*model.secondary);
      has_secondary_ = true;
    }
    validate_bound_support(model);
  }

  [[nodiscard]] double at(double wavelength_nm) const {
    double bound = 1.0;
    if (!direct_) {
      bound = primary_.at(wavelength_nm);
      if (has_secondary_)
        bound *= secondary_.at(wavelength_nm);
      if (const auto &t = model_.telescope_transmission)
        bound *= t->on_axis;
    }
    if (model_.camera_window)
      bound *= detail::response_bound(model_.camera_window->internal_transmittance, wavelength_nm);
    if (model_.camera_transmission)
      bound *= *model_.camera_transmission;
    return bound * (1.0 + 1e-12);
  }

private:
  const OpticalModel &model_;
  detail::MirrorBound primary_;
  detail::MirrorBound secondary_; // used only if has_secondary_
  bool has_secondary_{false};
  bool direct_{false};
};

[[nodiscard]] inline double response_bound(const OpticalModel &model, double wavelength_nm) {
  return ResponseBound(model).at(wavelength_nm);
}

} // namespace obdeect::ray_tracing
