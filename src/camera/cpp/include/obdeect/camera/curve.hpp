#pragma once

// Tabulated response curves of a camera model: piecewise-linear in one variable (Curve) or
// bilinear in two (Table2D). Values outside the tabulated range are zero: a response is never
// extrapolated. The tables are immutable after validate().

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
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
