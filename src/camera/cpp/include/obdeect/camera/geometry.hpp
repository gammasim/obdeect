#pragma once

// Pixel geometry of the C frame: point-in-pixel tests and an immutable grid index over the pixels
// of a validated camera model. A pixel is a flat sensitive surface through its centre (x, y, z)
// with unit normal (nx, ny, nz). A photon starts at (x, y, z), a point of the camera frame (z = 0
// on the camera plane, or its hit height on a curved focal surface), and is followed along its
// direction to the sensitive surface of the pixel it reaches. Units: m for positions and sizes, rad
// for rotations. The pixel shapes are defined in model.hpp (PixelShape, pixel_size,
// pixel_rotation).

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

// Pixel reached by a photon: index (-1 for none) and the path length (m) from the photon's start
// point to the pixel's sensitive surface along the photon direction.
struct PixelLanding {
  std::int32_t pixel{-1};
  double path{};
};

// Immutable spatial index over the pixels of a validated camera model. Built once; find(),
// nearest() and locate() do not allocate. The index copies the pixel geometry and the shape
// parameters, so it does not keep a reference to the model.
//
// Grid: the bounding box of the pixel centres, expanded by the pixel circumradius, is divided into
// square cells of at least twice the circumradius (and at most 1024 cells per axis). Each cell
// lists, in ascending order, the pixels whose bounding box overlaps the cell (CSR layout).
class PixelIndex {
public:
  // Bound on the pixel changes of one locate() (a photon crossing module planes of different
  // height). A photon that has not settled within this many steps is in no pixel.
  static constexpr int max_locate_steps = 16;

  // Validates `m` (throws std::invalid_argument) and builds the index.
  explicit PixelIndex(const CameraModel &m);

  // Lowest index of a pixel whose footprint in the x/y projection contains (x, y), or -1 in a gap,
  // outside the grid or for non-finite input. Pixels::enabled is ignored. Gives the same result as
  // a brute-force loop over the x/y footprints in ascending index order.
  [[nodiscard]] std::int32_t find(double x, double y) const;

  // Index of the pixel whose centre is nearest to (x, y) (lowest index on ties), or -1 for
  // non-finite input or an empty camera. Inside the grid this is the exact nearest centre. A point
  // outside the grid is clamped onto it first, so the result is the nearest centre to the clamped
  // point (the search start of locate()), not the exact nearest centre.
  [[nodiscard]] std::int32_t nearest(double x, double y) const;

  // Pixel reached by the photon at (x, y, z) with direction (cx, cy, cz) (any length; cz > 0, or
  // cz < 0 for a dual-mirror camera with pixel_frame T and normals towards -z). The pixel planes
  // are followed from the nearest pixel: the photon is intersected with the plane of the current
  // pixel; if the crossing lies inside that pixel's shape (in the plane) the photon is
  // detected there, otherwise the crossing is looked up again and the search repeats until it
  // settles or max_locate_steps is reached. Pixel rotation and shape apply in the pixel plane. For
  // flat pixels (normal along z, centre on z = 0) and a photon on z = 0 the crossing is (x, y)
  // itself, so this is the x/y lookup of find() with path 0.
  [[nodiscard]] PixelLanding locate(double x, double y, double z, double cx, double cy,
                                    double cz) const;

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
  std::vector<double> z_;
  std::vector<double> normal_x_;
  std::vector<double> normal_y_;
  std::vector<double> normal_z_;
  bool flat_{}; // every pixel has normal (0, 0, 1), or every pixel (0, 0, -1), and centre z = 0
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
  z_ = m.pixels.z;
  normal_x_ = m.pixels.nx;
  normal_y_ = m.pixels.ny;
  normal_z_ = m.pixels.nz;
  flat_ = std::all_of(normal_x_.begin(), normal_x_.end(), [](double v) { return v == 0.0; }) &&
          std::all_of(normal_y_.begin(), normal_y_.end(), [](double v) { return v == 0.0; }) &&
          (std::all_of(normal_z_.begin(), normal_z_.end(), [](double v) { return v == 1.0; }) ||
           std::all_of(normal_z_.begin(), normal_z_.end(), [](double v) { return v == -1.0; })) &&
          std::all_of(z_.begin(), z_.end(), [](double v) { return v == 0.0; });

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

inline std::int32_t PixelIndex::nearest(double x, double y) const {
  if (!std::isfinite(x) || !std::isfinite(y) || x_.empty()) {
    return -1;
  }
  const double x_end = origin_x_ + static_cast<double>(nx_) * cell_;
  const double y_end = origin_y_ + static_cast<double>(ny_) * cell_;
  const double xc = std::clamp(x, origin_x_, x_end);
  const double yc = std::clamp(y, origin_y_, y_end);
  const auto ix0 = static_cast<std::ptrdiff_t>(std::min(
      static_cast<double>(nx_ - 1), std::max(0.0, detail::cell_coord(xc, origin_x_, cell_))));
  const auto iy0 = static_cast<std::ptrdiff_t>(std::min(
      static_cast<double>(ny_ - 1), std::max(0.0, detail::cell_coord(yc, origin_y_, cell_))));
  const auto nxl = static_cast<std::ptrdiff_t>(nx_);
  const auto nyl = static_cast<std::ptrdiff_t>(ny_);

  std::int32_t best = -1;
  double best_d2 = std::numeric_limits<double>::infinity();
  const std::ptrdiff_t rmax = std::max(nxl, nyl);
  constexpr double index_margin = 5e-10; // half of the index padding of the constructor
  // Ring r holds the cells at Chebyshev distance r from the cell of (xc, yc). A pixel listed in a
  // cell of ring r + 1 or further has its centre at least r * cell - radius from the point, so the
  // search stops once the best centre is closer than that.
  for (std::ptrdiff_t r = 0; r <= rmax; ++r) {
    for (std::ptrdiff_t iy = iy0 - r; iy <= iy0 + r; ++iy) {
      if (iy < 0 || iy >= nyl) {
        continue;
      }
      const bool full_row = (iy == iy0 - r || iy == iy0 + r);
      for (std::ptrdiff_t ix = ix0 - r; ix <= ix0 + r; ++ix) {
        if (ix < 0 || ix >= nxl || (!full_row && ix != ix0 - r && ix != ix0 + r)) {
          continue;
        }
        const auto k = static_cast<std::size_t>(iy) * nx_ + static_cast<std::size_t>(ix);
        for (std::size_t j = offsets_[k]; j < offsets_[k + 1]; ++j) {
          const std::uint32_t p = indices_[j];
          const double dx = x_[p] - xc;
          const double dy = y_[p] - yc;
          const double d2 = dx * dx + dy * dy;
          if (d2 < best_d2 || (d2 == best_d2 && static_cast<std::int32_t>(p) < best)) {
            best_d2 = d2;
            best = static_cast<std::int32_t>(p);
          }
        }
      }
    }
    // Ring 0: a pixel that is not listed in the cell of the point has a bounding box (centre +-
    // radius_) that does not reach the cell, so its centre is farther than radius_ from the point.
    // The margin keeps the stop inside the index padding.
    const double reach = r == 0 ? radius_ - index_margin : static_cast<double>(r) * cell_ - radius_;
    if (best >= 0 && std::sqrt(best_d2) <= reach) {
      break;
    }
  }
  return best;
}

inline PixelLanding PixelIndex::locate(double x, double y, double z, double cx, double cy,
                                       double cz) const {
  const double length = std::sqrt(cx * cx + cy * cy + cz * cz);
  if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) || !std::isfinite(length) ||
      !(length > 0.0)) {
    return {};
  }
  const double ux = cx / length;
  const double uy = cy / length;
  const double uz = cz / length;
  // Flat camera and a photon on the camera plane: the crossing is (x, y) itself (path 0), so a
  // point outside the grid, or in a grid cell that lists no pixel, is in no pixel. This is the
  // result of the search below without the nearest-centre search, which is expensive for a point
  // far outside the camera (it clamps the point onto the grid and visits rings of empty cells).
  if (flat_ && z == 0.0) {
    const double fx = detail::cell_coord(x, origin_x_, cell_);
    const double fy = detail::cell_coord(y, origin_y_, cell_);
    if (!(fx >= 0.0) || !(fy >= 0.0) || fx >= static_cast<double>(nx_) ||
        fy >= static_cast<double>(ny_)) {
      return {};
    }
    const std::size_t k = static_cast<std::size_t>(fy) * nx_ + static_cast<std::size_t>(fx);
    if (offsets_[k] == offsets_[k + 1]) {
      return {};
    }
  }
  std::int32_t candidate = nearest(x, y);
  for (int step = 0; step < max_locate_steps && candidate >= 0; ++step) {
    const auto i = static_cast<std::size_t>(candidate);
    const double nx = normal_x_[i];
    const double ny = normal_y_[i];
    const double nz = normal_z_[i];
    const double facing = ux * nx + uy * ny + uz * nz;
    if (facing == 0.0) {
      return {};
    }
    // Crossing of the photon line (through (x, y, z)) with the plane of pixel i.
    const double path = ((x_[i] - x) * nx + (y_[i] - y) * ny + (z_[i] - z) * nz) / facing;
    const double lx = x + path * ux;
    const double ly = y + path * uy;
    const double lz = z + path * uz;
    // Rotate the camera axes with the pixel normal, as for a tilted module. The
    // tilt axis is (-ny, nx, 0), so there is no additional roll about the normal.
    // The correction is the transverse outer product divided by 1 + nz. A normal with
    // nz < 0 (a pixel facing -z, as for a dual-mirror camera in the T orientation) uses the
    // frame of its opposite normal -n, so that a flat pixel has the plain (dx, dy) frame and
    // no cancellation occurs in 1 + nz. For nz >= 0 the arithmetic is unchanged.
    const double sign = nz >= 0.0 ? 1.0 : -1.0;
    const double fx = sign * nx;
    const double fy = sign * ny;
    const double scale = 1.0 / (1.0 + sign * nz);
    const double xx = fx * fx * scale;
    const double xy = fx * fy * scale;
    const double yy = fy * fy * scale;
    const double dx = lx - x_[i];
    const double dy = ly - y_[i];
    const double dz = lz - z_[i];
    const double u = (1.0 - xx) * dx - xy * dy - fx * dz;
    const double v = (1.0 - yy) * dy - xy * dx - fy * dz;
    if (detail::contains_frame(shape_, size_, 0.0, 0.0, cos_, sin_, u, v)) {
      return {candidate, path};
    }
    const std::int32_t next = nearest(lx, ly);
    if (next == candidate) {
      return {};
    }
    candidate = next;
  }
  return {};
}

} // namespace obdeect::camera
