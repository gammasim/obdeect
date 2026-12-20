#include "check.hpp"
#include "obdeect/sources/emit.hpp"
#include "obdeect/sources/source.hpp"
#include "obdeect/stream/photons.hpp"
#include <cmath>
#include <cstdio>

int main() {
  return run_checks([] {
    using namespace obdeect::sources;
    using obdeect::stream::Column;
    Line line;
    line.start = {10., -5., 200.};
    line.direction = normalised({0.2, -0.1, -1.});
    line.length_m = 100.;
    line.beta = 0.5;
    constexpr double u = 0.1; // 1 - cos(theta)
    line.angular = FixedAngle{.u0 = u};
    Source source;
    source.photons = 1024.;
    source.geometry = line;
    source.pulse = Fixed{.value = 5.};
    source.spectrum = InverseSquare{.low = 300., .high = 600.};
    obdeect::stream::PhotonChunk chunk;
    const auto count = emit(source, 21, 1, 2, 0, 1024, chunk);
    CHECK(count == 1024);
    // Project float32 positions back onto the line to recover the
    // emission time independently of the source sampler.
    for (std::size_t i = 0; i < count; ++i) {
      const Vec3 position{chunk[Column::x][i], chunk[Column::y][i], chunk[Column::z][i]};
      const Vec3 direction{chunk[Column::cx][i], chunk[Column::cy][i], chunk[Column::cz][i]};
      const double along = dot(position - line.start, line.direction);
      CHECK(along >= -1e-3 && along <= line.length_m + 1e-3);
      CHECK(norm(position - line.start - line.direction * along) < 1e-3);
      CHECK_NEAR(norm(direction), 1., 1e-6);
      CHECK_NEAR(dot(direction, line.direction), 1 - u, 1e-6);
      CHECK_NEAR(chunk[Column::t][i], 5. + along / (line.beta * speed_of_light_m_per_ns), 1e-3);
      CHECK(chunk[Column::wavelength][i] >= 300. && chunk[Column::wavelength][i] <= 600.);
      if (check_failures) {
        std::fprintf(stderr, "source photon %zu\n", i);
        return;
      }
    }
  });
}
