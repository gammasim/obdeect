#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace obdeect::stream {

// Philox stage ids (DrawKey::stage): one per module, so draws of different modules never
// coincide. The values are part of the results: never change a value in use. A new module
// takes the next free value and is added to stage_ids below.
// Each id names the module that draws with it:
inline constexpr std::uint32_t stage_sources =
    0x444C0001U; // obdeect sources: photons of light sources
inline constexpr std::uint32_t stage_programs =
    0x444C0002U; // obdeect sources: random choice of a preset (not photons)
inline constexpr std::uint32_t stage_ray_tracing =
    0x444C0003U; // obdeect ray tracing: reserved, no draws yet (see docs)
inline constexpr std::uint32_t stage_camera =
    0x444C0004U; // obdeect camera: photoelectrons, electronics and noise
inline constexpr std::uint32_t stage_shower =
    0x444C0005U; // obdeect shower: draws of the Cherenkov emission sampling
inline constexpr std::uint32_t stage_atmosphere =
    0x444C5546U; // obdeect propagation: atmospheric effects ("DLUF")
inline constexpr std::uint32_t stage_unit_photons =
    0x444C0006U; // obdeect stream to-photons: photon counts from weights

namespace detail {

// True when no two entries are equal.
template <std::size_t N> constexpr bool all_distinct(const std::array<std::uint32_t, N> &ids) {
  for (std::size_t i = 0; i < N; ++i) {
    for (std::size_t j = i + 1; j < N; ++j) {
      if (ids[i] == ids[j]) {
        return false;
      }
    }
  }
  return true;
}

} // namespace detail

inline constexpr std::array stage_ids{stage_sources,     stage_programs, stage_ray_tracing,
                                      stage_camera,      stage_shower,   stage_atmosphere,
                                      stage_unit_photons};
static_assert(detail::all_distinct(stage_ids), "obdeect stream: stage ids must be distinct");

} // namespace obdeect::stream
