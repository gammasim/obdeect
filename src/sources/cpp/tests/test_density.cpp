#include "check.hpp"

#include "obdeect/sources/density.hpp"
#include "obdeect/sources/streams.hpp"

#include "obdeect/stream/random.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace obdeect::sources;

namespace {

constexpr std::size_t n = 200000;

// Uniform deviates of photon i for a test stream (keys as in obdeect/sources/source.hpp).
Uniforms draw(std::uint64_t i, Stream stream = Stream::pulse) {
  return obdeect::stream::uniform4(
      {12345, stage_sources, 0, 0, i, static_cast<std::uint32_t>(stream)});
}

// Sample mean and variance (unbiased) of f over n draws.
template <class F> std::pair<double, double> moments(F f) {
  double s1 = 0.0, s2 = 0.0;
  for (std::uint64_t i = 0; i < n; ++i) {
    const double x = f(i);
    s1 += x;
    s2 += x * x;
  }
  const double mean = s1 / n;
  return {mean, (s2 - n * mean * mean) / (n - 1)};
}

// Four-sigma checks of the sample mean and variance against analytic values. The
// variance of a sample variance is (kurtosis - 1) variance^2 / n; the kurtosis of the
// shapes tested here is below 10, which bounds the sigma of the check. The shape itself is
// checked by check_cdf (the moments alone do not test it).
template <class F> void check_moments(const char *name, double mean, double variance, F f) {
  const auto [m, v] = moments(f);
  const double mean_sigma = std::sqrt(variance / n);
  const double variance_sigma = variance * std::sqrt(10.0 / n);
  std::fprintf(stderr, "%-22s mean %.6g (expected %.6g), variance %.6g (expected %.6g)\n", name, m,
               mean, v, variance);
  CHECK(std::abs(m - mean) <= 4.0 * mean_sigma + 1e-12);
  CHECK(std::abs(v - variance) <= 4.0 * variance_sigma + 1e-12);
}

// Kolmogorov-Smirnov test of n draws against an analytic cdf: sqrt(n) D_n < 2.0 (p about 7e-4 for
// a correct sampler). The draws are deterministic, so the check is a fixed test of the shape.
template <class Sample, class Cdf> void check_cdf(const char *name, Sample sample, Cdf cdf) {
  std::vector<double> x;
  x.reserve(n);
  for (std::uint64_t i = 0; i < n; ++i)
    x.push_back(sample(i));
  std::sort(x.begin(), x.end());
  double d = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    const double f = cdf(x[k]);
    d = std::max(d,
                 std::max((static_cast<double>(k) + 1.0) / n - f, f - static_cast<double>(k) / n));
  }
  const double statistic = std::sqrt(static_cast<double>(n)) * d;
  std::fprintf(stderr, "%-22s KS sqrt(n) D %.4f\n", name, statistic);
  CHECK(statistic < 2.0);
}

// Mean and variance of a density over u by midpoint integration (for tables).
std::pair<double, double> numeric_moments_u(const Angular &a) {
  const double total = integral(a);
  double m1 = 0.0, m2 = 0.0;
  const int steps = 400000;
  for (int k = 0; k < steps; ++k) {
    const double u = (k + 0.5) * 2.0 / steps;
    const double w = std::visit([u](const auto &x) { return x.intensity(u); }, a) * (2.0 / steps);
    m1 += u * w;
    m2 += u * u * w;
  }
  m1 /= total;
  m2 /= total;
  return {m1, m2 - m1 * m1};
}

// Integral of f over [0, b] by Simpson's rule with 2e5 panels (reference quadrature).
template <class F> double simpson(F f, double b) {
  const int panels = 200000;
  const double h = b / panels;
  double sum = f(0.0) + f(b);
  for (int k = 1; k < panels; ++k)
    sum += (k % 2 == 1 ? 4.0 : 2.0) * f(k * h);
  return sum * h / 3.0;
}

void quantile_reference() {
  CHECK_NEAR(normal_quantile(0.5), 0.0, 1e-15);
  CHECK_NEAR(normal_quantile(0.975), 1.959963984540054, 1e-12);
  CHECK_NEAR(normal_quantile(1e-6), -4.753424308822899, 1e-10);
  CHECK_NEAR(normal_quantile(1.0 - 1e-6), 4.753424308822899, 1e-10);
}

// Reference values of the standard normal quantile from an independent implementation
// (Python statistics.NormalDist.inv_cdf), in all three regions of the approximation (lower tail
// p < 0.02425, centre, upper tail), plus the symmetry and the limits p = 0 and p = 1.
void quantile_regions_and_limits() {
  struct Reference {
    double p, x;
  };
  const Reference references[] = {
      {1e-100, -21.273453560965322}, {1e-10, -6.3613409024040566}, {0.001, -3.0902323061678132},
      {0.02, -2.0537489106318225},   {0.03, -1.8807936081512509},  {0.1, -1.2815515655446004},
      {0.3, -0.52440051270804078},   {0.7, 0.52440051270804067},   {0.9, 1.2815515655446004},
      {0.97576, 1.9731366119445435}, {0.98, 2.0537489106318225},   {0.999, 3.0902323061678132}};
  for (const auto &r : references)
    CHECK_NEAR(normal_quantile(r.p) / r.x, 1.0, 1e-13);
  // The two tails are mirror images (the same lower-tail formula, mirrored).
  for (const double p : {1e-3, 0.01, 0.02, 0.1, 0.3, 0.45})
    CHECK_NEAR(normal_quantile(p), -normal_quantile(1.0 - p), 1e-12);
  CHECK_NEAR(normal_quantile(1e-6), -normal_quantile(1.0 - 1e-6), 1e-10); // 1 - p loses digits
  // Continuity across the region boundaries p = 0.02425 and 1 - 0.02425.
  for (const double edge : {0.02425, 1.0 - 0.02425}) {
    const double below = normal_quantile(std::nextafter(edge, 0.0));
    const double above = normal_quantile(std::nextafter(edge, 1.0));
    CHECK(below < above);
    CHECK_NEAR(above - below, 0.0, 1e-12);
  }
  // Limits: the quantile of 0 and 1 is -inf and +inf; outside [0, 1] and NaN it is NaN.
  CHECK(normal_quantile(0.0) == -std::numeric_limits<double>::infinity());
  CHECK(normal_quantile(1.0) == std::numeric_limits<double>::infinity());
  CHECK(std::isnan(normal_quantile(-1e-300)));
  CHECK(std::isnan(normal_quantile(std::nextafter(1.0, 2.0))));
  CHECK(std::isnan(normal_quantile(std::numeric_limits<double>::quiet_NaN())));
  CHECK(std::isfinite(normal_quantile(1e-300)));
  CHECK(std::isfinite(normal_quantile(std::nextafter(1.0, 0.0))));
}

// Intensity and distribution function of the angular profiles at and just beyond the edges of
// their support, and at interior points with a known value.
void angular_profile_edges() {
  const double inf = std::numeric_limits<double>::infinity();
  const auto up = [&](double x) { return std::nextafter(x, inf); };
  const auto down = [&](double x) { return std::nextafter(x, -inf); };

  const Isotropic iso;
  CHECK(iso.intensity(0.0) == 1.0 && iso.intensity(2.0) == 1.0);
  CHECK(iso.intensity(down(0.0)) == 0.0 && iso.intensity(up(2.0)) == 0.0);
  CHECK(iso.cdf(-1.0) == 0.0 && iso.cdf(3.0) == 1.0);
  CHECK_NEAR(iso.cdf(0.5), 0.25, 1e-15);
  CHECK_NEAR(iso.cdf(1.0), 0.5, 1e-15);
  CHECK_NEAR(iso.cdf(2.0), 1.0, 1e-15);

  const FixedAngle fixed{.u0 = 0.3};
  CHECK(fixed.cdf(0.3) == 1.0); // all photons are at u0 itself
  CHECK(fixed.cdf(down(0.3)) == 0.0);
  CHECK(fixed.cdf(0.9) == 1.0);

  const FilledCone cone{.u0 = 0.4};
  CHECK(cone.intensity(0.0) == 1.0 && cone.intensity(0.4) == 1.0);
  CHECK(cone.intensity(down(0.0)) == 0.0 && cone.intensity(up(0.4)) == 0.0);
  CHECK_NEAR(cone.cdf(0.1), 0.25, 1e-15);
  CHECK_NEAR(cone.cdf(0.2), 0.5, 1e-15);
  CHECK(cone.cdf(-1.0) == 0.0 && cone.cdf(0.4) == 1.0 && cone.cdf(5.0) == 1.0);
  CHECK_NEAR(cone.integral(), 0.4, 0.0);

  const Lambertian lambert;
  CHECK(lambert.intensity(0.0) == 1.0);
  CHECK_NEAR(lambert.intensity(0.25), 0.75, 1e-15);
  CHECK(lambert.intensity(1.0) == 0.0); // cos(theta) = 0 at u = 1
  CHECK(lambert.intensity(down(0.0)) == 0.0 && lambert.intensity(up(1.0)) == 0.0);
  CHECK(lambert.cdf(-1.0) == 0.0 && lambert.cdf(1.0) == 1.0 && lambert.cdf(2.0) == 1.0);
  CHECK_NEAR(lambert.cdf(0.5), 0.75, 1e-15);
  CHECK_NEAR(lambert.quantile(0.75), 0.5, 1e-15);

  // A tabulated profile: normalised cdf, and the quantile is its inverse.
  const TabulatedAngular tab{.density = LinearDensity({0.0, 1.0, 2.0}, {1.0, 1.0, 3.0})};
  CHECK_NEAR(tab.integral(), 3.0, 1e-15);
  CHECK_NEAR(tab.cdf(1.0), 1.0 / 3.0, 1e-15);
  CHECK_NEAR(tab.cdf(2.0), 1.0, 1e-15);
  CHECK_NEAR(tab.support(), 2.0, 0.0);
  for (const double p : {0.1, 0.5, 0.9})
    CHECK_NEAR(tab.cdf(tab.quantile(p)), p, 1e-12);

  // The tabulated Rayleigh profile: 0.5 (1 + cos^2 theta) every degree, u = 1 - cos(theta).
  const LinearDensity rayleigh = rayleigh_angular_table();
  CHECK(rayleigh.nodes_x().size() == 181);
  CHECK(rayleigh.lower() == 0.0 && rayleigh.upper() == 2.0);
  CHECK_NEAR(rayleigh.nodes_y().front(), 1.0, 1e-15);
  CHECK_NEAR(rayleigh.nodes_y().back(), 1.0, 1e-15);
  for (const int degrees : {1, 45, 90, 135, 179}) {
    const double theta = degrees * 3.14159265358979323846 / 180.0;
    const auto k = static_cast<std::size_t>(degrees);
    CHECK_NEAR(rayleigh.nodes_x()[k], 1.0 - std::cos(theta), 1e-15);
    CHECK_NEAR(rayleigh.nodes_y()[k], 0.5 * (1.0 + std::cos(theta) * std::cos(theta)), 1e-15);
  }
  CHECK_NEAR(rayleigh.nodes_y()[90], 0.5, 1e-15);
}

// The piecewise-linear density at the nodes and outside its support, and its distribution
// function and quantile on an asymmetric table with a known integral.
void tabulated_density_edges() {
  const LinearDensity d({1.0, 2.0, 4.0}, {2.0, 0.0, 3.0});
  CHECK(d.at(1.0) == 2.0 && d.at(2.0) == 0.0 && d.at(4.0) == 3.0);
  CHECK(d.at(std::nextafter(1.0, 0.0)) == 0.0 && d.at(std::nextafter(4.0, 5.0)) == 0.0);
  CHECK_NEAR(d.at(1.5), 1.0, 1e-15);
  CHECK_NEAR(d.at(3.0), 1.5, 1e-15); // slope 1.5 on the second segment (steeper than the first)
  CHECK_NEAR(d.integral(), 1.0 + 3.0, 1e-15); // trapezoids: 1 on [1, 2], 3 on [2, 4]
  CHECK(d.cdf(1.0) == 0.0 && d.cdf(0.0) == 0.0);
  CHECK_NEAR(d.cdf(2.0), 1.0, 1e-15);
  CHECK_NEAR(d.cdf(3.0), 1.0 + 0.5 * 1.5 * 1.0, 1e-15);
  CHECK_NEAR(d.cdf(4.0), 4.0, 1e-15);
  CHECK_NEAR(d.cdf(9.0), 4.0, 0.0);
  // The quantile inverts the cdf on every segment, and p = 0 and 1 give the ends of the support.
  CHECK_NEAR(d.sample(0.0), 1.0, 1e-15);
  CHECK_NEAR(d.sample(1.0), 4.0, 1e-15);
  for (const double p : {0.001, 0.2, 0.4, 0.41, 0.6, 0.99})
    CHECK_NEAR(d.cdf(d.sample(p)) / d.integral(), p, 1e-12);
  // Nodes: a table with one node, mismatched lengths, a negative value, or a zero integral is
  // rejected; a table that is zero at its first node and rises is accepted.
  using Nodes = std::vector<double>;
  CHECK(throws_with([] { LinearDensity(Nodes{1.0}, Nodes{1.0}); }, "at least two nodes"));
  CHECK(throws_with([] { LinearDensity(Nodes{1.0, 2.0}, Nodes{1.0}); }, "equal count"));
  CHECK(throws_with([] { LinearDensity(Nodes{1.0, 2.0}, Nodes{1.0, -1e-300}); }, "non-negative"));
  CHECK(throws_with([] { LinearDensity(Nodes{1.0, 1.0}, Nodes{1.0, 1.0}); }, "must increase"));
  CHECK(throws_with([] { LinearDensity(Nodes{1.0, 2.0}, Nodes{0.0, 0.0}); }, "positive, finite"));
  CHECK(throws_with(
      [] { LinearDensity(Nodes{1.0, 2.0}, Nodes{1.0, std::numeric_limits<double>::infinity()}); },
      "finite"));
  CHECK(throws_with(
      [] { LinearDensity(Nodes{1.0, std::numeric_limits<double>::quiet_NaN()}, Nodes{1.0, 1.0}); },
      "finite"));
  CHECK(LinearDensity(Nodes{0.0, 1.0}, Nodes{0.0, 1e-300}).integral() > 0.0);
}

void tabulated_density() {
  // The same density as obdeect test_kernels.cpp (densities): 2x on [0, 1], 2 on [1, 3].
  const LinearDensity d({0.0, 1.0, 3.0}, {0.0, 2.0, 2.0});
  CHECK_NEAR(d.integral(), 5.0, 1e-15);
  CHECK_NEAR(d.maximum(), 2.0, 0.0);
  CHECK_NEAR(d.at(0.5), 1.0, 1e-15);
  CHECK_NEAR(d.at(3.5), 0.0, 0.0);
  CHECK_NEAR(d.sample(0.1), std::sqrt(0.5), 1e-15);
  CHECK_NEAR(d.sample(0.6), 2.0, 1e-15);
  CHECK_NEAR(d.sample(1.0), 3.0, 1e-15);
  CHECK_NEAR(d.cdf(1.0), 1.0, 1e-15);
  CHECK_NEAR(d.cdf(2.0), 3.0, 1e-15);
  for (double u : {0.05, 0.3, 0.77, 0.999})
    CHECK_NEAR(d.cdf(d.sample(u)) / d.integral(), u, 1e-12);
  CHECK_NEAR(LinearDensity().sample(0.3), 0.0, 0.0); // Empty: point mass at zero.
  bool rejected = false;
  try {
    const LinearDensity bad({1.0, 0.0}, {1.0, 1.0});
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  CHECK(rejected);
  // Tabulated density sampling reproduces its own mean: triangle on [0, 2] peaking at 1.
  const LinearDensity triangle({0.0, 1.0, 2.0}, {0.0, 1.0, 0.0});
  check_moments("triangle (table)", 1.0, 1.0 / 6.0,
                [&](std::uint64_t i) { return Tabulated{.density = triangle}.sample(draw(i)); });
  // Triangle cdf: x^2 / 2 on [0, 1], 1 - (2 - x)^2 / 2 on [1, 2].
  check_cdf(
      "triangle (table) cdf",
      [&](std::uint64_t i) { return Tabulated{.density = triangle}.sample(draw(i)); },
      [](double x) { return x <= 1.0 ? 0.5 * x * x : 1.0 - 0.5 * (2.0 - x) * (2.0 - x); });
}

void one_dimensional_shapes() {
  check_moments("fixed", 2.5, 0.0,
                [](std::uint64_t i) { return Fixed{.value = 2.5}.sample(draw(i)); });
  const UniformRange flat{.low = -1.25, .high = 1.25};
  check_moments("uniform", 0.0, 2.5 * 2.5 / 12.0,
                [&](std::uint64_t i) { return flat.sample(draw(i)); });
  check_cdf(
      "uniform cdf", [&](std::uint64_t i) { return flat.sample(draw(i)); },
      [&](double x) { return std::clamp((x - flat.low) / (flat.high - flat.low), 0.0, 1.0); });
  const GaussianShape gauss{.mean_value = 3.0, .sigma = 0.7};
  check_moments("gaussian", 3.0, 0.49, [&](std::uint64_t i) { return gauss.sample(draw(i)); });
  check_cdf(
      "gaussian cdf", [&](std::uint64_t i) { return gauss.sample(draw(i)); },
      [&](double x) { return 0.5 * std::erfc(-(x - 3.0) / (0.7 * std::sqrt(2.0))); });
  const Exponential exp_shape{.mean_value = 1.5, .tau = 2.0};
  check_moments("exponential", 1.5, 4.0,
                [&](std::uint64_t i) { return exp_shape.sample(draw(i)); });
  // Leading edge at mean - tau: x - mean = tau (E - 1) with E exponential of unit mean.
  check_cdf(
      "exponential cdf", [&](std::uint64_t i) { return exp_shape.sample(draw(i)); },
      [&](double x) {
        const double e = (x - exp_shape.mean_value) / exp_shape.tau + 1.0;
        return e <= 0.0 ? 0.0 : 1.0 - std::exp(-e);
      });
  const ComplexPulse complex{.flat_width = 2.0, .gauss_rms = 1.0, .decay = 1.0, .delay = 0.5};
  check_moments("complex pulse", 0.5, complex.variance(),
                [&](std::uint64_t i) { return complex.sample(draw(i)); });
  // Cherenkov spectrum: density 1/lambda^2 on [300, 600] nm (option "Cherenkov:").
  const InverseSquare cherenkov{.low = 300.0, .high = 600.0};
  const double mean = std::log(2.0) / (1.0 / 300.0 - 1.0 / 600.0);
  CHECK_NEAR(cherenkov.mean(), mean, 1e-9);
  check_moments("inverse square", mean, cherenkov.variance(),
                [&](std::uint64_t i) { return cherenkov.sample(draw(i, Stream::wavelength)); });
  // cdf of the density 1/lambda^2: (1/low - 1/lambda) / (1/low - 1/high).
  check_cdf(
      "inverse square cdf",
      [&](std::uint64_t i) { return cherenkov.sample(draw(i, Stream::wavelength)); },
      [](double x) {
        return std::clamp((1.0 / 300.0 - 1.0 / x) / (1.0 / 300.0 - 1.0 / 600.0), 0.0, 1.0);
      });
  // Every draw lies inside the range.
  for (std::uint64_t i = 0; i < 20000; ++i) {
    const double wl = cherenkov.sample(draw(i, Stream::wavelength));
    CHECK(wl >= 300.0 && wl <= 600.0);
  }
}

void angular_profiles() {
  // Isotropic: uniform in u on [0, 2]; mean u = 1.
  const Angular iso = Isotropic{};
  check_moments("isotropic u", 1.0, 1.0 / 3.0,
                [&](std::uint64_t i) { return angle_quantile(iso, draw(i)[0]); });
  check_cdf(
      "isotropic u cdf", [&](std::uint64_t i) { return angle_quantile(iso, draw(i)[0]); },
      [](double u) { return std::clamp(u / 2.0, 0.0, 1.0); });
  // Lambertian (intensity cos theta): u has density 1 - u on [0, 1]; mean 1/3.
  const Angular lambert = Lambertian{};
  check_moments("lambertian u", 1.0 / 3.0, 1.0 / 18.0,
                [&](std::uint64_t i) { return angle_quantile(lambert, draw(i)[0]); });
  check_cdf(
      "lambertian u cdf", [&](std::uint64_t i) { return angle_quantile(lambert, draw(i)[0]); },
      [](double u) {
        const double v = std::clamp(u, 0.0, 1.0);
        return 2.0 * v - v * v;
      });
  for (double p : {0.1, 0.5, 0.9})
    CHECK_NEAR(std::visit([p](const auto &a) { return a.cdf(a.quantile(p)); }, lambert), p, 1e-12);
  // Filled cone of half angle 10 deg: uniform on [0, u0].
  const double u0 = 1.0 - std::cos(10.0 * pi / 180.0);
  const Angular cone = FilledCone{.u0 = u0};
  check_moments("filled cone u", 0.5 * u0, u0 * u0 / 12.0,
                [&](std::uint64_t i) { return angle_quantile(cone, draw(i)[0]); });
  check_cdf(
      "filled cone u cdf", [&](std::uint64_t i) { return angle_quantile(cone, draw(i)[0]); },
      [u0](double u) { return std::clamp(u / u0, 0.0, 1.0); });
  // Gaussian (table) and Rayleigh (table): moments against midpoint integration of the table.
  for (const auto &table : {gaussian_angular_table(10.0 * pi / 180.0), rayleigh_angular_table()}) {
    const Angular a = TabulatedAngular{.density = table};
    const auto [mean_u, var_u] = numeric_moments_u(a);
    check_moments("tabulated u", mean_u, var_u,
                  [&](std::uint64_t i) { return angle_quantile(a, draw(i)[0]); });
  }
  // Gaussian table against its analytic cdf: the light of exp(-theta^2 / 2 sigma^2) inside the
  // cone of angle theta, weighted by the solid angle sin(theta) (truncated at 5 sigma, as the
  // table).
  const double sigma = 10.0 * pi / 180.0;
  const double theta_max = std::min(5.0 * sigma, pi);
  const auto light = [sigma](double theta) {
    return std::exp(-theta * theta / (2.0 * sigma * sigma)) * std::sin(theta);
  };
  // Cumulative trapezoid of the light on 200000 panels (error ~1e-10), interpolated in theta.
  const int panels = 200000;
  const double step = theta_max / panels;
  std::vector<double> cumulative(panels + 1, 0.0);
  for (int k = 0; k < panels; ++k)
    cumulative[k + 1] = cumulative[k] + 0.5 * (light(k * step) + light((k + 1) * step)) * step;
  const double total = cumulative.back();
  const auto analytic_cdf = [&](double theta) {
    const double t = std::min(theta, theta_max) / step;
    const auto k = std::min(static_cast<int>(t), panels - 1);
    const double frac = t - k;
    return (cumulative[k] + frac * (cumulative[k + 1] - cumulative[k])) / total;
  };
  const Angular gauss_table = TabulatedAngular{.density = gaussian_angular_table(sigma)};
  check_cdf(
      "gaussian table cdf",
      [&](std::uint64_t i) { return angle_quantile(gauss_table, draw(i)[0]); },
      [&](double u) { return analytic_cdf(std::acos(std::clamp(1.0 - u, -1.0, 1.0))); });
  // Table values: the density at the table's own u equals exp(-theta^2 / 2 sigma^2).
  const auto g = gaussian_angular_table(sigma);
  for (double theta_deg : {2.0, 5.0, 10.0, 20.0}) {
    const double theta = theta_deg * pi / 180.0;
    CHECK_NEAR(g.at(1.0 - std::cos(theta)), std::exp(-theta * theta / (2.0 * sigma * sigma)), 1e-3);
  }
  CHECK_NEAR(g.at(0.0), 1.0, 1e-15);
  // Widths whose square underflows (or are not finite) are rejected, not tabulated as NaN.
  for (double bad_sigma : {1e-200, 0.0, -1.0, std::numeric_limits<double>::infinity()}) {
    bool rejected_width = false;
    try {
      (void)gaussian_angular_table(bad_sigma);
    } catch (const std::invalid_argument &) {
      rejected_width = true;
    }
    CHECK(rejected_width);
  }
}

} // namespace

// Two-dimensional table: validation, bilinear intensity, the solid-angle factor and the envelope.
void angular_table_2d() {
  const std::vector<double> x{-0.1, 0.0, 0.2}, y{-0.2, 0.1};
  const std::vector<double> values{1.0, 2.0, 3.0, 4.0, 5.0, 6.0}; // values[j * 3 + i]
  const AngularTable2D t(x, y, values);
  CHECK(!t.empty());
  // The table is relative: normalised to a peak of one.
  CHECK_NEAR(t.intensity(-0.1, -0.2), 1.0 / 6.0, 1e-15);
  CHECK_NEAR(t.intensity(0.0, -0.2), 2.0 / 6.0, 1e-15);
  CHECK_NEAR(t.intensity(0.2, 0.1), 1.0, 1e-15);
  CHECK_NEAR(t.intensity(0.1, -0.2), 2.5 / 6.0, 1e-15);  // linear along x
  CHECK_NEAR(t.intensity(0.1, -0.05), 4.0 / 6.0, 1e-15); // bilinear at the cell centre
  CHECK_NEAR(t.intensity(0.3, 0.0), 0.0, 1e-15);         // outside the grid
  CHECK_NEAR(t.intensity(0.0, 0.2), 0.0, 1e-15);

  // Solid-angle factor: 1 at the axis; (1 + tan^2 a)(1 + tan^2 b) / (1 + tan^2 a + tan^2 b)^1.5.
  CHECK_NEAR(AngularTable2D::solid_angle_factor(0.0, 0.0), 1.0, 1e-15);
  CHECK_NEAR(AngularTable2D::solid_angle_factor(pi / 3.0, 0.0), 0.5, 1e-12);
  CHECK_NEAR(AngularTable2D::solid_angle_factor(0.01, -0.02), 1.0, 1e-3);

  // The Jacobian against the closed form of the solid angle of the square |X|, |Y| <= T in the
  // tangent plane (X = tan theta_x): 4 atan(T^2 / sqrt(1 + 2 T^2)).
  const double half = pi / 3.0; // T = tan(60 deg) = sqrt(3)
  const int steps = 800;
  double omega = 0.0;
  for (int i = 0; i < steps; ++i)
    for (int j = 0; j < steps; ++j) {
      const double tx = -half + 2.0 * half * (i + 0.5) / steps;
      const double ty = -half + 2.0 * half * (j + 0.5) / steps;
      omega += AngularTable2D::solid_angle_factor(tx, ty);
    }
  omega *= (2.0 * half / steps) * (2.0 * half / steps);
  const double T2 = 3.0;
  CHECK_NEAR(omega, 4.0 * std::atan(T2 / std::sqrt(1.0 + 2.0 * T2)), 1e-5);

  // The envelope bounds the density in every cell (checked on a sub-grid of each cell).
  const std::vector<double> xr{-1.0, -0.3, 0.2, 0.9, 1.3}, yr{-0.5, 0.1, 0.6, 1.0};
  std::vector<double> vr;
  for (std::size_t k = 0; k < xr.size() * yr.size(); ++k)
    vr.push_back(0.1 + std::fmod(0.37 * static_cast<double>(k) * static_cast<double>(k), 1.0));
  const AngularTable2D r(xr, yr, vr);
  for (std::size_t c = 0; c < r.cells_x() * (yr.size() - 1); ++c) {
    const std::size_t i = c % r.cells_x(), j = c / r.cells_x();
    for (int a = 0; a <= 16; ++a)
      for (int b = 0; b <= 16; ++b) {
        const double tx = xr[i] + (xr[i + 1] - xr[i]) * a / 16.0;
        const double ty = yr[j] + (yr[j + 1] - yr[j]) * b / 16.0;
        CHECK(r.density(tx, ty) <= r.cell_maximum(c) * (1.0 + 1e-12));
      }
  }
  CHECK(r.cell_for(0.0) < r.cells_x() * (yr.size() - 1));
  CHECK(r.cell_for(0.999999) < r.cells_x() * (yr.size() - 1));

  // Validation (std::invalid_argument with the key name in the message).
  CHECK(throws_with([] { AngularTable2D({0.0}, {0.0, 0.1}, {1.0, 1.0}); }, "at least two"));
  CHECK(throws_with([&] { AngularTable2D({0.2, 0.1}, y, values); }, "strictly increasing"));
  CHECK(throws_with([&] { AngularTable2D({0.1, 0.1}, y, values); }, "strictly increasing"));
  CHECK(throws_with([&] { AngularTable2D(x, {-0.2, 0.1}, {1.0, 2.0}); }, "one row per theta_y"));
  CHECK(throws_with([&] { AngularTable2D(x, y, {1.0, 2.0, 3.0, 4.0, 5.0}); }, "one row per"));
  CHECK(
      throws_with([&] { AngularTable2D(x, y, {1.0, 2.0, -3.0, 4.0, 5.0, 6.0}); }, "non-negative"));
  CHECK(throws_with([&] { AngularTable2D(x, y, {1.0, 2.0, 3.0, 4.0, 5.0, std::nan("")}); },
                    "finite"));
  CHECK(throws_with([&] { AngularTable2D(x, y, std::vector<double>(6, 0.0)); }, "all-zero"));
  // The scale of the table does not matter: huge and tiny positive values give the same table,
  // also on a wide grid where the envelope factor is largest and on tiny cells.
  const std::vector<double> wide{-1.37, 1.37};
  for (const double scale : {1e308, 1e-300}) {
    const AngularTable2D scaled(wide, wide, {scale, 0.5 * scale, 0.25 * scale, scale});
    const AngularTable2D unit(wide, wide, {1.0, 0.5, 0.25, 1.0});
    CHECK_NEAR(scaled.envelope_total(), unit.envelope_total(), 1e-12 * unit.envelope_total());
    CHECK_NEAR(scaled.intensity(0.3, -0.2), unit.intensity(0.3, -0.2), 1e-12);
    for (std::size_t c = 0; c < 1; ++c)
      CHECK_NEAR(scaled.cell_maximum(c), unit.cell_maximum(c), 1e-12 * unit.cell_maximum(c));
  }
  const AngularTable2D tiny_cells({0.0, 1e-15}, {0.0, 1e-15}, std::vector<double>(4, 1e-300));
  CHECK(tiny_cells.envelope_total() > 0.0);
  CHECK(throws_with([] { AngularTable2D({-1.5, 0.0}, {0.0, 0.1}, {1.0, 1.0, 1.0, 1.0}); },
                    "within (-80, 80) deg"));
  CHECK(throws_with([] { AngularTable2D({0.0, 0.1}, {0.0, 1.5}, {1.0, 1.0, 1.0, 1.0}); },
                    "within (-80, 80) deg"));
  CHECK(throws_with([] { AngularTable2D({0.0, std::nan("")}, {0.0, 0.1}, {1.0, 1.0, 1.0, 1.0}); },
                    "finite"));
  CHECK(AngularTable2D{}.empty());
}

// The resolved kernels give exactly the values of the variants they come from.
void kernels_match_variants() {
  const std::vector<Angular> angulars{Isotropic{}, FixedAngle{.u0 = 0.2}, FilledCone{.u0 = 0.3},
                                      Lambertian{},
                                      TabulatedAngular{.density = rayleigh_angular_table()}};
  for (const auto &angular : angulars) {
    const AngularKernel kernel(angular);
    for (const double u : {0.0, 0.1, 0.25, 0.7, 1.0, 1.9})
      CHECK_NEAR(kernel.intensity(u), angle_intensity(angular, u), 0.0);
    for (const double p : {0.0, 0.1, 0.5, 0.9, 1.0})
      CHECK_NEAR(kernel.quantile(p), angle_quantile(angular, p), 0.0);
  }
  const LinearDensity table({300.0, 400.0, 500.0}, {1.0, 3.0, 1.0});
  const std::vector<Spectrum> spectra{Fixed{450.0}, UniformRange{.low = 300.0, .high = 600.0},
                                      InverseSquare{.low = 300.0, .high = 600.0},
                                      Tabulated{.density = table}};
  const std::vector<Pulse> pulses{Fixed{1.0},
                                  UniformRange{.low = -1.0, .high = 2.0},
                                  GaussianShape{.mean_value = 1.0, .sigma = 0.5},
                                  GaussianShape{.mean_value = 1.0, .sigma = 0.0},
                                  Exponential{.mean_value = 0.0, .tau = 2.0},
                                  ComplexPulse{.flat_width = 1.0, .gauss_rms = 0.3, .decay = 0.5},
                                  Tabulated{.density = table}};
  const Uniforms u{0.13, 0.52, 0.77, 0.31};
  for (const auto &spectrum : spectra) {
    const ShapeKernel kernel(spectrum);
    CHECK_NEAR(kernel.sample(u), sample(spectrum, u), 0.0);
    CHECK(kernel.ignores_draw() == ignores_draw(spectrum));
  }
  for (const auto &pulse : pulses) {
    const ShapeKernel kernel(pulse);
    CHECK_NEAR(kernel.sample(u), sample(pulse, u), 0.0);
    CHECK(kernel.ignores_draw() == ignores_draw(pulse));
  }
  // A default kernel is isotropic and fixed at zero.
  CHECK_NEAR(AngularKernel{}.quantile(0.25), 0.5, 0.0);
  CHECK_NEAR(ShapeKernel{}.sample(u), 0.0, 0.0);
}

int main() {
  return run_checks([] {
    quantile_reference();
    quantile_regions_and_limits();
    angular_profile_edges();
    tabulated_density_edges();
    tabulated_density();
    one_dimensional_shapes();
    angular_profiles();
    angular_table_2d();
    kernels_match_variants();
  });
}
