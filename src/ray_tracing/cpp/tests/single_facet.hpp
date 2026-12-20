#pragma once

#include "obdeect/ray_tracing/model.hpp"

namespace ray_tracing_fixtures {
using namespace obdeect::ray_tracing;

// One large spherical facet of focal length f; focal plane at z = f, facet vertex at the origin.
inline OpticalModel single_facet(double f, double half_width) {
  OpticalModel m;
  m.primary.facets.push_back({1,
                              {0, 0, 0},
                              {0, 0, 1},
                              {1, 0, 0},
                              {0, 1, 0},
                              {1, 0, 0},
                              {0, 1, 0},
                              half_width,
                              2 * f,
                              Aperture::circle});
  m.primary.grid = FacetGrid(m.primary.facets);
  m.focal_surface = {2, f, std::nullopt};
  return m;
}

} // namespace ray_tracing_fixtures
