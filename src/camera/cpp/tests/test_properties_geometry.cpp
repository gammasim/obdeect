#include "camera_fixtures.hpp"
#include "check.hpp"
#include "obdeect/camera/geometry.hpp"

#include <cstddef>
#include <cstdint>

int main() {
  return run_checks([] {
    using namespace obdeect::camera;
    for (const CameraModel &original :
         {camera_fixtures::hex7(), camera_fixtures::square4_curved()}) {
      CameraModel shifted = original;
      for (double &x : shifted.pixels.x) {
        x += 2.0;
      }
      for (double &y : shifted.pixels.y) {
        y -= 3.0;
      }
      const PixelIndex first(original), second(shifted);
      for (std::size_t i = 0; i < original.pixels.x.size(); ++i)
        CHECK(second.find(shifted.pixels.x[i], shifted.pixels.y[i]) ==
              static_cast<std::int32_t>(i));
      for (int ix = -50; ix <= 50; ++ix) {
        for (int iy = -50; iy <= 50; ++iy) {
          const double x = ix * 0.0021;
          const double y = iy * 0.0023;
          CHECK(first.find(x, y) == second.find(x + 2.0, y - 3.0));
        }
      }
    }
  });
}
