#pragma once

// Random-number keys of the camera (docs/camera/random-numbers.md). Every draw uses the Philox
// generator of obdeect stream with stage `stage_camera`, keyed on
// (seed, event, telescope, reuse, stream, identity). The identity is the photon index for
// detection draws and (pixel, draw) for per-pixel draws, so results do not depend on worker
// count, task order or photon chunking.

#include "obdeect/stream/random.hpp"
#include "obdeect/stream/stages.hpp"

#include <array>
#include <cstdint>
#include <stdexcept>

namespace obdeect::camera {

enum class Stream : std::uint32_t {
  detection = 1,
  spe_amplitude = 2,
  nsb = 3,
  jitter = 4,
  noise = 5,
  // Run-level channel variations (realize_run): event = run, identity = (pixel << 8) | index.
  run_variation = 6,
  // Event-level channel variations: pedestal offset per gain (pixel 0, draw = gain) and
  // transit-time jitter per pixel (pixel, draw 0). See docs/camera/random-numbers.md.
  pedestal_event = 7,
  transit_random = 8,
  // Per-event sub-sample phase of the FADC clock (one draw per telescope event, identity 0).
  fadc_phase = 9,
};

// Reuses (array reuse of a shower) occupy bits 4-15 of the Philox stream field.
inline constexpr std::uint32_t max_reuse = (1U << 12) - 1;
// Per-pixel identity: pixel << 24 | draw; draws per (pixel, stream) are limited to 2^24 blocks
// of four deviates each (the Philox block field adds another 2^24).
inline constexpr std::uint32_t max_pixel = (1U << 16) - 1;
inline constexpr std::uint64_t max_pixel_draw = (std::uint64_t{1} << 24) - 1;

struct EventKey {
  std::uint64_t seed{};
  std::uint32_t event{};
  std::uint32_t telescope{};
  std::uint32_t reuse{};
};

[[nodiscard]] inline obdeect::stream::DrawKey draw_key(const EventKey &e, Stream s,
                                                       std::uint64_t identity) {
  if (e.reuse > max_reuse) {
    throw std::out_of_range("obdeect::camera: reuse index out of range");
  }
  return {e.seed,   obdeect::stream::stage_camera,
          e.event,  e.telescope,
          identity, static_cast<std::uint32_t>(s) | (e.reuse << 4)};
}

// Four uniform deviates in (0, 1) for photon `photon` of the event.
[[nodiscard]] inline std::array<double, 4>
photon_uniforms(const EventKey &e, Stream s, std::uint64_t photon, std::uint32_t block = 0) {
  return obdeect::stream::uniform4(draw_key(e, s, photon), block);
}

// Four uniform deviates in (0, 1) for draw `draw` of pixel `pixel`. The draw index selects
// (identity bits 0-23, Philox block) = (draw mod 2^24, draw / 2^24).
[[nodiscard]] inline std::array<double, 4> pixel_uniforms(const EventKey &e, Stream s,
                                                          std::uint32_t pixel, std::uint64_t draw) {
  if (pixel > max_pixel) {
    throw std::out_of_range("obdeect::camera: pixel index out of range");
  }
  const std::uint64_t low = draw & max_pixel_draw;
  const std::uint64_t high = draw >> 24;
  if (high > obdeect::stream::max_block) {
    throw std::out_of_range("obdeect::camera: pixel draw index out of range");
  }
  return obdeect::stream::uniform4(draw_key(e, s, (std::uint64_t{pixel} << 24) | low),
                                   static_cast<std::uint32_t>(high));
}

} // namespace obdeect::camera
