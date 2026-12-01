#pragma once

// Pixel geometry in the x/y projection of the C frame: point-in-pixel tests and an immutable grid
// index over the pixels of a validated camera model. Units: m for positions and sizes, rad for
// rotations. The pixel shapes are defined in model.hpp (PixelShape, pixel_size, pixel_rotation).

#include "obdeect/camera/model.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace obdeect::camera {

// Boundary inclusion tolerance (m). A point within this distance outside a pixel edge counts as
// inside, so points on a shared edge are inside both pixels (the index then reports the lower
// pixel index). It is far below any pixel size and far above double rounding at focal-plane
// scales (about 1e-17 m).
inline constexpr double pixel_boundary_tolerance = 1e-12;

namespace detail {

// Radius of the circle that bounds a pixel centred on its position (circumradius of the shape).
[[nodiscard]] inline double circumradius(PixelShape shape, double size) {
  switch (shape) {
  case PixelShape::circle:
    return 0.5 * size;
  case PixelShape::square:
    return 0.5 * size * std::sqrt(2.0);
  case PixelShape::hexagon:
    return size / std::sqrt(3.0);
  }
  return 0.5 * size;
}

// Containment in the canonical frame of a pixel (rotation 0, centre at the origin).
[[nodiscard]] inline bool inside_canonical(PixelShape shape, double size, double u, double v) {
  const double tol = pixel_boundary_tolerance;
  switch (shape) {
  case PixelShape::circle: {
    const double r = 0.5 * size + tol;
    return u * u + v * v <= r * r;
  }
  case PixelShape::square: {
    const double h = 0.5 * size + tol;
    return std::abs(u) <= h && std::abs(v) <= h;
  }
  case PixelShape::hexagon: {
    // Vertices on the x axis: the flat sides have normals at 90, 30 and 150 degrees (and their
    // opposites), at distance `apothem` from the centre.
    const double apothem = 0.5 * size + tol;
    const double c30 = 0.5 * std::sqrt(3.0);
    return std::abs(v) <= apothem && std::abs(0.5 * v + c30 * u) <= apothem &&
           std::abs(0.5 * v - c30 * u) <= apothem;
  }
  }
  return false;
}

// Containment of (x, y) for a pixel at (cx, cy) whose rotation has cosine c and sine s. The
// point is turned by -rotation about the centre and tested in the canonical frame.
[[nodiscard]] inline bool contains_frame(PixelShape shape, double size, double cx, double cy,
                                         double c, double s, double x, double y) {
  if (!std::isfinite(x) || !std::isfinite(y)) {
    return false;
  }
  const double dx = x - cx;
  const double dy = y - cy;
  const double u = c * dx + s * dy;
  const double v = -s * dx + c * dy;
  return inside_canonical(shape, size, u, v);
}

// Grid coordinate (fractional cell number from `origin`). Used for both the build and the lookup,
// so a point and the pixels that contain it always map to consistent cells.
[[nodiscard]] inline double cell_coord(double value, double origin, double cell) {
  return std::floor((value - origin) / cell);
}

} // namespace detail

// True if (x, y) lies inside pixel `i` of model `m` (boundary points count as inside within
// pixel_boundary_tolerance). Non-finite coordinates are outside. Throws std::out_of_range for an
// invalid pixel index. Pixels::enabled is not consulted.
[[nodiscard]] inline bool pixel_contains(const CameraModel &m, std::size_t i, double x, double y) {
  if (i >= m.pixels.size()) {
    throw std::out_of_range("obdeect::camera::pixel_contains: pixel index out of range");
  }
  return detail::contains_frame(m.pixel_shape, m.pixel_size, m.pixels.x[i], m.pixels.y[i],
                                std::cos(m.pixel_rotation), std::sin(m.pixel_rotation), x, y);
}

// Immutable spatial index over the pixels of a validated camera model. Built once; find() does not
// allocate. The index copies the pixel positions and the shape parameters, so it does not keep
// a reference to the model.
//
// Grid: the bounding box of the pixel centres, expanded by the pixel circumradius, is divided into
// square cells of at least twice the circumradius (and at most 1024 cells per axis). Each cell
// lists, in ascending order, the pixels whose bounding box overlaps the cell (CSR layout).
class PixelIndex {
public:
  // Validates `m` (throws std::invalid_argument) and builds the index.
  explicit PixelIndex(const CameraModel &m);

  // Lowest index of a pixel containing (x, y), or -1 in a gap, outside the grid or for non-finite
  // input. Pixels::enabled is ignored. Gives the same result as a brute-force loop over
  // pixel_contains in ascending index order.
  [[nodiscard]] std::int32_t find(double x, double y) const;

  // Number of indexed pixels.
  [[nodiscard]] std::size_t size() const { return x_.size(); }

private:
  PixelShape shape_;
  double size_;
  double cos_;
  double sin_;
  double radius_{}; // circumradius plus index padding (m)
  double origin_x_{};
  double origin_y_{};
  double cell_{}; // cell edge length (m)
  std::size_t nx_{};
  std::size_t ny_{};
  std::vector<double> x_;
  std::vector<double> y_;
  std::vector<std::size_t> offsets_; // nx_ * ny_ + 1 entries
  std::vector<std::uint32_t> indices_;
};

inline PixelIndex::PixelIndex(const CameraModel &m)
    : shape_(m.pixel_shape), size_(m.pixel_size), cos_(std::cos(m.pixel_rotation)),
      sin_(std::sin(m.pixel_rotation)) {
  m.validate();
  const std::size_t n = m.pixels.size();
  if (n > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
    throw std::invalid_argument("obdeect::camera::PixelIndex: too many pixels");
  }
  x_ = m.pixels.x;
  y_ = m.pixels.y;

  // The padding (1e-9 m) is far above rounding and far below any pixel, so the cell ranges of a
  // pixel always cover every point the pixel contains.
  constexpr double index_padding = 1e-9;
  constexpr double max_cells_per_axis = 1024.0;
  radius_ = detail::circumradius(shape_, size_) + index_padding;

  const auto [xmin, xmax] = std::minmax_element(x_.begin(), x_.end());
  const auto [ymin, ymax] = std::minmax_element(y_.begin(), y_.end());
  origin_x_ = *xmin - radius_;
  origin_y_ = *ymin - radius_;
  const double span_x = (*xmax - *xmin) + 2.0 * radius_;
  const double span_y = (*ymax - *ymin) + 2.0 * radius_;
  cell_ = std::max(2.0 * radius_, std::max(span_x, span_y) / max_cells_per_axis);
  nx_ = static_cast<std::size_t>(std::floor(span_x / cell_)) + 1;
  ny_ = static_cast<std::size_t>(std::floor(span_y / cell_)) + 1;

  // Inclusive cell range of an interval [lo, hi] along one axis.
  const auto cell_range = [this](double lo, double hi, double origin, std::size_t count) {
    const auto clamp_cell = [count](double f) {
      const double top = static_cast<double>(count - 1);
      return static_cast<std::size_t>(std::min(std::max(f, 0.0), top));
    };
    return std::pair<std::size_t, std::size_t>{clamp_cell(detail::cell_coord(lo, origin, cell_)),
                                               clamp_cell(detail::cell_coord(hi, origin, cell_))};
  };
  // Calls fn(cell) for every cell that the bounding box of pixel i overlaps.
  const auto for_each_cell = [&](std::size_t i, auto &&fn) {
    const auto [ix0, ix1] = cell_range(x_[i] - radius_, x_[i] + radius_, origin_x_, nx_);
    const auto [iy0, iy1] = cell_range(y_[i] - radius_, y_[i] + radius_, origin_y_, ny_);
    for (std::size_t iy = iy0; iy <= iy1; ++iy) {
      for (std::size_t ix = ix0; ix <= ix1; ++ix) {
        fn(iy * nx_ + ix);
      }
    }
  };

  // Two passes: count the entries per cell, then fill. Pixels are visited in ascending order, so
  // every cell lists its pixels in ascending index order.
  offsets_.assign(nx_ * ny_ + 1, 0);
  for (std::size_t i = 0; i < n; ++i) {
    for_each_cell(i, [this](std::size_t k) { ++offsets_[k + 1]; });
  }
  for (std::size_t k = 1; k < offsets_.size(); ++k) {
    offsets_[k] += offsets_[k - 1];
  }
  indices_.resize(offsets_.back());
  std::vector<std::size_t> next(offsets_.begin(), offsets_.end() - 1);
  for (std::size_t i = 0; i < n; ++i) {
    for_each_cell(i, [this, &next, i](std::size_t k) {
      indices_[next[k]++] = static_cast<std::uint32_t>(i);
    });
  }
}

inline std::int32_t PixelIndex::find(double x, double y) const {
  if (!std::isfinite(x) || !std::isfinite(y)) {
    return -1;
  }
  const double fx = detail::cell_coord(x, origin_x_, cell_);
  const double fy = detail::cell_coord(y, origin_y_, cell_);
  if (!(fx >= 0.0) || !(fy >= 0.0) || fx >= static_cast<double>(nx_) ||
      fy >= static_cast<double>(ny_)) {
    return -1;
  }
  const std::size_t k = static_cast<std::size_t>(fy) * nx_ + static_cast<std::size_t>(fx);
  for (std::size_t j = offsets_[k]; j < offsets_[k + 1]; ++j) {
    const std::uint32_t p = indices_[j];
    if (detail::contains_frame(shape_, size_, x_[p], y_[p], cos_, sin_, x, y)) {
      return static_cast<std::int32_t>(p);
    }
  }
  return -1;
}

} // namespace obdeect::camera
