#include "check.hpp"

#include "obdeect/camera/run_eventio.hpp"

#include <cstdint>

// Event numbers of the array events as sim_telarray writes them: 100 * shower + array index
// (reuse), the index below 100 and the number below 2^31.

using obdeect::camera::run::sim_telarray_event_number;

int main() {
  return run_checks([&] {
    CHECK(sim_telarray_event_number(3, 2) == 302U);
    CHECK(sim_telarray_event_number(1, 0) == 100U);
    CHECK(sim_telarray_event_number(1, 1) == 101U);
    CHECK(sim_telarray_event_number(0, 0) == 0U);
    CHECK(sim_telarray_event_number(0, 99) == 99U);
    // Largest identifier: 100 * 21474836 + 47 = 2^31 - 1.
    CHECK(sim_telarray_event_number(21474836U, 47U) == 2147483647U);
    CHECK(throws_with([] { sim_telarray_event_number(3, 100); }, "not below 100"));
    CHECK(throws_with([] { sim_telarray_event_number(7, 150); }, "not below 100"));
    CHECK(throws_with([] { sim_telarray_event_number(21474836U, 48U); }, "exceeds 2^31"));
  });
}
