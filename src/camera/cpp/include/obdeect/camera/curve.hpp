#pragma once

// Tabulated response curves of a camera model: piecewise-linear in one variable (Curve), a clamped
// cubic spline through the same nodes (SplineCurve) or bilinear in two (Table2D). Values outside
// the tabulated range are zero: a response is never extrapolated. The tables are immutable after
// validate().

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace obdeect::camera {

// y(x) on strictly increasing x, linear between nodes, zero outside [x.front(), x.back()].
struct Curve {
  std::vector<double> x;
  std::vector<double> y;

  // Throws std::invalid_argument (with `name` in the message) unless x and y have the same
  // length >= 1, all values are finite and x is strictly increasing.
  void validate(const std::string &name) const {
    if (x.empty() || x.size() != y.size()) {
      throw std::invalid_argument(name + ": curve needs equal, non-zero numbers of x and y values");
    }
    for (std::size_t i = 0; i < x.size(); ++i) {
      if (!std::isfinite(x[i]) || !std::isfinite(y[i])) {
        throw std::invalid_argument(name + ": curve values must be finite");
      }
      if (i > 0 && !(x[i] > x[i - 1])) {
        throw std::invalid_argument(name + ": curve x must be strictly increasing");
      }
    }
  }

  [[nodiscard]] double at(double v) const {
    if (x.empty() || !(v >= x.front()) || !(v <= x.back())) {
      return 0.0;
    }
    if (x.size() == 1) {
      return y.front();
    }
    std::size_t lo = 0;
    std::size_t hi = x.size() - 1;
    while (hi - lo > 1) {
      const std::size_t mid = lo + (hi - lo) / 2;
      if (x[mid] <= v) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    const double f = (v - x[lo]) / (x[hi] - x[lo]);
    return y[lo] + f * (y[hi] - y[lo]);
  }
};

// Clamped cubic spline through the nodes of a Curve (zero slope at both ends), C2 across the
// nodes and zero outside them. The coefficients are the standard clamped (zero end slope) natural
// interpolation spline through the nodes, solved as a tridiagonal system. With fewer than
// four nodes there is no spline and at() is the linear curve.
struct SplineCurve {
  Curve nodes;
  // Interval i (x[i] <= v < x[i+1]): a[i] + b[i] r + c[i] r^2 + d[i] r^3 with r = v - x[i].
  std::vector<double> a;
  std::vector<double> b;
  std::vector<double> c;
  std::vector<double> d;

  SplineCurve() = default;

  // Throws std::invalid_argument for invalid nodes (see Curve::validate).
  explicit SplineCurve(Curve curve) : nodes(std::move(curve)) {
    nodes.validate("spline curve");
    const std::size_t n = nodes.x.size();
    if (n < 4) {
      return;
    }
    const std::vector<double> &x = nodes.x;
    const std::vector<double> &y = nodes.y;
    const std::size_t m = n - 1; // intervals
    std::vector<double> h(m);
    for (std::size_t i = 0; i < m; ++i) {
      h[i] = x[i + 1] - x[i];
    }
    // Tridiagonal system for the second-derivative terms (clamped: zero slope at both ends).
    std::vector<double> rhs(n, 0.0);
    for (std::size_t i = 1; i < m; ++i) {
      rhs[i] = 3.0 * (y[i + 1] - y[i]) / h[i] - 3.0 * (y[i] - y[i - 1]) / h[i - 1];
    }
    rhs[0] = 3.0 * (y[1] - y[0]) / h[0];
    rhs[n - 1] = -3.0 * (y[n - 1] - y[n - 2]) / h[n - 2];
    std::vector<double> l(n, 0.0);
    std::vector<double> mu(m, 0.0);
    std::vector<double> z(n, 0.0);
    l[0] = 2.0 * h[0];
    mu[0] = 0.5;
    z[0] = rhs[0] / l[0];
    for (std::size_t i = 1; i < m; ++i) {
      l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
      mu[i] = h[i] / l[i];
      z[i] = (rhs[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    l[n - 1] = h[n - 2] * (2.0 - mu[n - 2]);
    z[n - 1] = (rhs[n - 1] - h[n - 2] * z[n - 2]) / l[n - 1];
    std::vector<double> cc(n, 0.0);
    cc[n - 1] = z[n - 1];
    for (std::size_t j = m; j-- > 0;) {
      cc[j] = z[j] - mu[j] * cc[j + 1];
    }
    a.assign(y.begin(), y.end() - 1);
    b.assign(m, 0.0);
    c.assign(cc.begin(), cc.end() - 1);
    d.assign(m, 0.0);
    for (std::size_t j = 0; j < m; ++j) {
      b[j] = (y[j + 1] - y[j]) / h[j] - h[j] * (cc[j + 1] + 2.0 * cc[j]) / 3.0;
      d[j] = (cc[j + 1] - cc[j]) / (3.0 * h[j]);
    }
  }

  // Integral over the nodes (ns when the abscissa is in ns). Exact for the cubic pieces:
  // a h + b h^2 / 2 + c h^3 / 3 + d h^4 / 4 per interval of width h. Zero outside the nodes.
  [[nodiscard]] double area() const {
    const std::vector<double> &x = nodes.x;
    double total = 0.0;
    if (x.size() < 4) {
      // Linear curve: trapezoid rule over the nodes.
      for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        total += 0.5 * (nodes.y[i] + nodes.y[i + 1]) * (x[i + 1] - x[i]);
      }
      return total;
    }
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
      const double h = x[i + 1] - x[i];
      total += a[i] * h + b[i] * h * h / 2.0 + c[i] * h * h * h / 3.0 + d[i] * h * h * h * h / 4.0;
    }
    return total;
  }

  [[nodiscard]] double at(double v) const {
    const std::vector<double> &x = nodes.x;
    if (x.size() < 4) {
      return nodes.at(v);
    }
    if (!(v >= x.front()) || !(v <= x.back())) {
      return 0.0;
    }
    // Interval holding v; the last node belongs to the last interval.
    std::size_t i = static_cast<std::size_t>(std::upper_bound(x.begin(), x.end(), v) - x.begin());
    i = i == 0 ? 0 : i - 1;
    i = std::min(i, x.size() - 2);
    const double r = v - x[i];
    return ((d[i] * r + c[i]) * r + b[i]) * r + a[i];
  }
};

// value(u, v) on strictly increasing u (rows) and v (columns), values row-major
// (values[i * v.size() + j] at u[i], v[j]); bilinear inside, zero outside.
struct Table2D {
  std::vector<double> u;
  std::vector<double> v;
  std::vector<double> values;

  void validate(const std::string &name) const {
    Curve{u, std::vector<double>(u.size(), 0.0)}.validate(name + " (rows)");
    Curve{v, std::vector<double>(v.size(), 0.0)}.validate(name + " (columns)");
    if (values.size() != u.size() * v.size()) {
      throw std::invalid_argument(name + ": table needs rows x columns values");
    }
    for (const double value : values) {
      if (!std::isfinite(value)) {
        throw std::invalid_argument(name + ": table values must be finite");
      }
    }
  }

  [[nodiscard]] double at(double a, double b) const {
    if (u.empty() || v.empty() || !(a >= u.front()) || !(a <= u.back()) || !(b >= v.front()) ||
        !(b <= v.back())) {
      return 0.0;
    }
    const auto bracket = [](const std::vector<double> &axis, double value, std::size_t &lo,
                            double &f) {
      lo = 0;
      f = 0.0;
      if (axis.size() == 1) {
        return;
      }
      std::size_t hi = axis.size() - 1;
      while (hi - lo > 1) {
        const std::size_t mid = lo + (hi - lo) / 2;
        if (axis[mid] <= value) {
          lo = mid;
        } else {
          hi = mid;
        }
      }
      f = (value - axis[lo]) / (axis[lo + 1] - axis[lo]);
    };
    std::size_t i = 0;
    std::size_t j = 0;
    double fu = 0.0;
    double fv = 0.0;
    bracket(u, a, i, fu);
    bracket(v, b, j, fv);
    const std::size_t n = v.size();
    const std::size_t i1 = u.size() == 1 ? i : i + 1;
    const std::size_t j1 = n == 1 ? j : j + 1;
    const double v00 = values[i * n + j];
    const double v01 = values[i * n + j1];
    const double v10 = values[i1 * n + j];
    const double v11 = values[i1 * n + j1];
    return (1.0 - fu) * ((1.0 - fv) * v00 + fv * v01) + fu * ((1.0 - fv) * v10 + fv * v11);
  }
};

} // namespace obdeect::camera
