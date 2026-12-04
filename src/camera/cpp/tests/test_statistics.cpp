// Photoelectron statistics of weighted photon rows against an unthinned control.
//
// The same light is delivered to one pixel at normal incidence in three ways:
//   unit:    N rows of weight 1 (unthinned control; each row is one Bernoulli(p) trial),
//   bunch:   integer rows of weight 2..20 summing to N (Binomial(w, p) per row),
//   thinned: each unit photon survives with probability f (Philox draw) and the survivors carry
//            weight 1/f (fractional, so Poisson(w p) per row).
// Mean, variance and the upper tail of the per-event photoelectron count are compared. The
// binomial expectation for the control and bunch cases is N p (1 - p). The inflation term
// N p^2 (1 - f) / f comes from the thinning upstream (the variance of the survivor count K, with
// Var(K) = N f (1 - f)), not from the per-row Poisson draw: the per-row draw only changes the
// per-survivor variance from binomial to Poisson, i.e. N p (1 - p) to N p. For the thinned case the
// total count has, with K ~ Binomial(N, f) survivors and Poisson(p/f) per survivor,
//   Var = N p + N p^2 (1 - f) / f,
// i.e. an inflation over the control of (1 - p + p/f) / (1 - p) for the Poisson path. The
// thinned variants are asserted against this expression; their deviation from the control is
// printed as the measured inflation factor.
//
// Random-number streams: detection draws (keyed on photon index) use the same keys as the
// detector; the thinning draws use a separate stream id. Each variant has its own seed, so the
// samples of different variants are independent and the standard-error comparisons are valid.

#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/detection.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"
#include "obdeect/stream/format.hpp"
#include "obdeect/stream/photons.hpp"
#include "obdeect/stream/random.hpp"
#include "obdeect/stream/stages.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

using namespace obdeect::camera;
using obdeect::stream::Column;
using obdeect::stream::Frame;
using obdeect::stream::PhotonChunk;

namespace {

enum class Mode { unit, bunch, thinned };

struct Variant {
  const char *name;
  Mode mode;
  double f; // survival probability of the thinned variant
  std::uint64_t seed;
};

struct Case {
  const char *name;
  double p;         // detection probability (flat QE)
  std::uint32_t n;  // unit photons per event
  int events;       // events simulated
  double tail_k;    // threshold for P(n >= k); 0 = not evaluated
  bool assert_tail; // whether the tail is asserted (else printed only)
};

struct Summary {
  double mean{};
  double var{}; // unbiased sample variance
  double se_mean{};
  double se_var{}; // standard error of the variance (sample fourth moment)
  double tail{};   // P(n >= k)
  double se_tail{};
};

// One pixel at normal incidence (flat QE, no filter, no light guide, unit collection).
CameraModel make_model(double p) {
  CameraModel m;
  m.name = "test-statistics";
  m.pixel_shape = PixelShape::square;
  m.pixel_size = 0.006;
  m.pixel_rotation = 0.0;
  camera_fixtures::add_pixel(m, 0.0, 0.0);
  camera_fixtures::set_common(m);
  m.detection.quantum_efficiency = Curve{.x = {300.0, 600.0}, .y = {p, p}};
  m.detection.collection_efficiency = 1.0;
  return m;
}

PhotonChunk make_chunk(const std::vector<float> &weights) {
  PhotonChunk chunk;
  chunk.frame = Frame::camera;
  chunk.first_index = 0;
  const std::uint32_t mask = obdeect::stream::required_columns |
                             obdeect::stream::column_bit(Column::wavelength) |
                             obdeect::stream::column_bit(Column::cz);
  chunk.resize(weights.size(), mask);
  for (std::size_t i = 0; i < weights.size(); ++i) {
    chunk[Column::x][i] = 0.0f;
    chunk[Column::y][i] = 0.0f;
    chunk[Column::cx][i] = 0.0f;
    chunk[Column::cy][i] = 0.0f;
    chunk[Column::cz][i] = 1.0f;
    chunk[Column::t][i] = 0.0f;
    chunk[Column::wavelength][i] = 450.0f;
    chunk[Column::w][i] = weights[i];
  }
  return chunk;
}

// Integer bunch weights 2..20 (cycling) summing to n.
std::vector<float> bunch_weights(std::uint32_t n) {
  std::vector<float> w;
  std::uint32_t total = 0;
  for (std::uint32_t k = 0; total < n; ++k) {
    const std::uint32_t wk = std::min<std::uint32_t>(2 + k % 19, n - total);
    w.push_back(static_cast<float>(wk));
    total += wk;
  }
  return w;
}

// Per-event photoelectron counts of one variant.
std::vector<double> simulate(const CameraModel &m, const Case &c, const Variant &v) {
  std::vector<double> counts;
  counts.reserve(static_cast<std::size_t>(c.events));
  const auto lookup = [](double, double, double, double, double, double) {
    return PixelLanding{.pixel = 0, .path = 0.0};
  };
  const std::vector<float> bunches = bunch_weights(c.n);
  const std::vector<float> unit(c.n, 1.0f);
  constexpr std::uint32_t thinning_stream = 0x8000U; // distinct from the detection streams
  PhotoElectrons out;
  for (int e = 0; e < c.events; ++e) {
    std::vector<float> w;
    if (v.mode == Mode::unit) {
      w = unit;
    } else if (v.mode == Mode::bunch) {
      w = bunches;
    } else {
      for (std::uint32_t i = 0; i < c.n; ++i) {
        const obdeect::stream::DrawKey key{
            v.seed,         obdeect::stream::stage_camera, static_cast<std::uint32_t>(e), 0, i,
            thinning_stream};
        if (obdeect::stream::uniform4(key)[0] < v.f) {
          w.push_back(static_cast<float>(1.0 / v.f));
        }
      }
    }
    const PhotonChunk chunk = make_chunk(w);
    const EventKey key{
        .seed = v.seed, .event = static_cast<std::uint32_t>(e), .telescope = 0, .reuse = 0};
    out.clear();
    DetectionCounts dc;
    detect(m, lookup, chunk, key, out, dc);
    counts.push_back(static_cast<double>(out.size()));
  }
  return counts;
}

Summary summarize(const std::vector<double> &x, double tail_k) {
  const auto m = static_cast<double>(x.size());
  Summary s;
  double sum = 0.0;
  std::size_t above = 0;
  for (const double v : x) {
    sum += v;
    if (v >= tail_k) {
      ++above;
    }
  }
  s.mean = sum / m;
  double m2 = 0.0;
  double m4 = 0.0;
  for (const double v : x) {
    const double d = v - s.mean;
    m2 += d * d;
    m4 += d * d * d * d;
  }
  m2 /= m;
  m4 /= m;
  s.var = m2 * m / (m - 1.0);
  s.se_mean = std::sqrt(s.var / m);
  s.se_var = std::sqrt(std::max(0.0, m4 - m2 * m2) / m);
  s.tail = static_cast<double>(above) / m;
  s.se_tail = std::sqrt(std::max(s.tail * (1.0 - s.tail), 1e-300) / m);
  return s;
}

// Analytic variance of the count per event for a variant.
double expected_var(const Case &c, const Variant &v) {
  const double n = c.n;
  const double p = c.p;
  if (v.mode == Mode::thinned) {
    return n * p + n * p * p * (1.0 - v.f) / v.f;
  }
  return n * p * (1.0 - p);
}

bool within(double diff, double tol) { return std::abs(diff) <= tol; }

} // namespace

int main() {
  return run_checks([] {
    // Bright (mean > 100) and faint (mean ~1) pixels, normal (p = 0.3) and low QE (p = 0.02).
    const std::vector<Case> cases = {
        {"bright p=0.30", 0.30, 1000, 6000, 0.0, false},
        {"bright p=0.02", 0.02, 6000, 6000, 142.0, true},
        {"faint  p=0.30", 0.30, 3, 30000, 0.0, false},
        {"faint  p=0.02", 0.02, 50, 30000, 0.0, false},
    };
    const std::vector<Variant> variants = {
        {"unit (control)", Mode::unit, 1.0, 0x5EED0001ULL},
        {"bunch w=2..20", Mode::bunch, 1.0, 0x5EED0002ULL},
        {"thinned f=0.3", Mode::thinned, 0.3, 0x5EED0003ULL},
        {"thinned f=0.7", Mode::thinned, 0.7, 0x5EED0004ULL},
    };

    std::printf("\nPhotoelectron statistics per event (one pixel, normal incidence)\n");
    std::printf("%-15s %-16s %8s %8s %9s %9s %8s %10s %10s\n", "case", "variant", "mean", "se",
                "var", "var_exp", "var/ctrl", "P(n>=k)", "se");
    for (const Case &c : cases) {
      const CameraModel m = make_model(c.p);
      const double np = c.n * c.p;
      Summary control{};
      for (std::size_t vi = 0; vi < variants.size(); ++vi) {
        const Variant &v = variants[vi];
        const std::vector<double> counts = simulate(m, c, v);
        const Summary s = summarize(counts, c.tail_k);
        if (vi == 0) {
          control = s;
          CHECK(within(control.mean - np, 5.0 * control.se_mean));
          CHECK(within(control.var - c.n * c.p * (1.0 - c.p), 5.0 * control.se_var));
        }
        const double var_exp = expected_var(c, v);
        std::printf("%-15s %-16s %8.4f %8.4f %9.4f %9.4f %8.3f %10.5f %10.5f\n", c.name, v.name,
                    s.mean, s.se_mean, s.var, var_exp, s.var / control.var,
                    c.tail_k > 0.0 ? s.tail : 0.0, c.tail_k > 0.0 ? s.se_tail : 0.0);
        // Mean against the control (and against N p for the control itself, above).
        CHECK(within(s.mean - control.mean,
                     5.0 * std::sqrt(s.se_mean * s.se_mean + control.se_mean * control.se_mean)));
        // Variance against the analytic expectation.
        CHECK(within(s.var - var_exp, 5.0 * s.se_var));
        if (c.tail_k > 0.0 && c.assert_tail && vi > 0) {
          CHECK(within(s.tail - control.tail,
                       5.0 * std::sqrt(s.se_tail * s.se_tail + control.se_tail * control.se_tail)));
        }
      }
      std::printf("\n");
    }
  });
}
