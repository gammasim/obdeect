#pragma once

// Synthetic camera models for the native tests. They are labelled test fixtures with round
// numbers, not models of any real camera.

#include "obdeect/camera/model.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>
#include <vector>

namespace camera_fixtures {

using namespace obdeect::camera;

inline void add_pixel(CameraModel &m, double x, double y, double z = 0.0, double nx = 0.0,
                      double ny = 0.0, double nz = 1.0) {
  Pixels &p = m.pixels;
  p.id.push_back(static_cast<std::uint32_t>(p.x.size()));
  p.x.push_back(x);
  p.y.push_back(y);
  p.z.push_back(z);
  p.nx.push_back(nx);
  p.ny.push_back(ny);
  p.nz.push_back(nz);
  p.module.push_back(0);
  p.enabled.push_back(1);
  p.qe_scale.push_back(1.0);
  p.gain_scale.push_back(1.0);
  p.nsb_rate.push_back(0.0);
  p.time_offset.push_back(0.0);
}

// Gaussian-like pulse (peak 1 at t = 2 ns, sampled every 0.5 ns over 0..8 ns).
inline Curve test_pulse() {
  Curve c;
  for (int i = 0; i <= 16; ++i) {
    const double t = 0.5 * i;
    c.x.push_back(t);
    c.y.push_back(std::exp(-0.5 * (t - 2.0) * (t - 2.0)));
  }
  return c;
}

// Electronics, detection and trigger settings shared by the fixtures.
inline void set_common(CameraModel &m) {
  m.detection.quantum_efficiency = Curve{.x = {300.0, 400.0, 600.0}, .y = {0.2, 0.3, 0.1}};
  m.detection.collection_efficiency = 1.0;
  m.spe.amplitude_pdf = Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}}; // triangle, mean 1
  m.spe.time_jitter = 0.0;
  Electronics &e = m.electronics;
  e.sampling_rate = 1.0;
  e.n_samples = 40;
  e.readout_offset = -10.0;
  e.analog_step = 0.25;
  e.trace_start = -20.0;
  e.trace_length = 120.0;
  e.gains = {GainChannel{.pulse_shape = test_pulse(),
                         .amplitude = 10.0,
                         .pedestal = 400.0,
                         .noise = 0.0,
                         .max_signal = 4095.0},
             GainChannel{.pulse_shape = test_pulse(),
                         .amplitude = 0.5,
                         .pedestal = 400.0,
                         .noise = 0.0,
                         .max_signal = 4095.0}};
  Trigger &t = m.trigger;
  t.kind = TriggerKind::analog_sum;
  t.pulse_shape = test_pulse();
  t.amplitude = 2.0; // mV per photoelectron
  t.threshold = 20.0;
  t.clipping = 0.0;
  t.gate_length = 4.0;
  t.hysteresis = 0.0;
  t.time_step = 0.25;
  t.delay = 0.0;
  TriggerGroup all;
  for (std::uint32_t i = 0; i < m.pixels.size(); ++i) {
    all.pixels.push_back(i);
    all.required.push_back(0);
  }
  all.multiplicity = 2;
  t.groups = {all};
}

// Seven flat hexagonal pixels (flat-to-flat 0.05 m): one at the origin and its six neighbours.
// With vertices on the x axis, neighbours lie at 30 + 60 k degrees, 0.05 m from the centre.
inline CameraModel hex7() {
  CameraModel m;
  m.name = "test-hex7";
  m.pixel_shape = PixelShape::hexagon;
  m.pixel_size = 0.05;
  m.pixel_rotation = 0.0;
  add_pixel(m, 0.0, 0.0);
  for (int k = 0; k < 6; ++k) {
    const double a = (30.0 + 60.0 * k) * std::numbers::pi / 180.0;
    add_pixel(m, 0.05 * std::cos(a), 0.05 * std::sin(a));
  }
  set_common(m);
  return m;
}

// Four square pixels (side 0.006 m, pitch 0.0064 m) on a sphere of radius 1 m around
// (0, 0, 1): normals point to the centre of curvature.
inline CameraModel square4_curved() {
  CameraModel m;
  m.name = "test-square4-curved";
  m.pixel_shape = PixelShape::square;
  m.pixel_size = 0.006;
  m.pixel_rotation = 0.0;
  const double h = 0.0032;
  for (const double x : {-h, h}) {
    for (const double y : {-h, h}) {
      const double z = 1.0 - std::sqrt(1.0 - x * x - y * y);
      const double nx = -x;
      const double ny = -y;
      const double nz = 1.0 - z;
      const double r = std::sqrt(nx * nx + ny * ny + nz * nz);
      add_pixel(m, x, y, z, nx / r, ny / r, nz / r);
    }
  }
  set_common(m);
  return m;
}

} // namespace camera_fixtures
