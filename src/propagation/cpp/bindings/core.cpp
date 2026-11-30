// Python.h must precede all standard headers (it sets feature-test macros such as
// _POSIX_C_SOURCE), so the nanobind headers come first.
#include <nanobind/nanobind.h>
#include <nanobind/stl/tuple.h>

#include "extinction_bindings.hpp"
#include "obdeect/propagation/version.hpp"
#include "profile_bindings.hpp"
#include "propagator_bindings.hpp"
#include "satellite_bindings.hpp"
#include "scattering_bindings.hpp"
#include "to_sky_bindings.hpp"

#include <tuple>

namespace nb = nanobind;

NB_MODULE(_core, module) {
  module.doc() = "obdeect propagation native core";
  module.def("core_version", [] {
    return std::make_tuple(obdeect::propagation::version_major, obdeect::propagation::version_minor,
                           obdeect::propagation::version_patch);
  });
  bind_extinction(module);
  bind_profile(module);
  bind_propagator(module);
  bind_scattering(module);
  bind_satellite_scattering(module);
  bind_to_sky(module);
}
