#pragma once

// Length units of the photon stream and of the telescope and CORSIKA formats. The stream stores
// lengths in m. TELPOS (sim_telarray telescope positions, EventIO 1201) and CORSIKA (EventIO
// 1200-1217) store them in cm, so the conversions below are used at those boundaries only.
// Header-only, standard library only.

namespace obdeect::stream {

// Telescope geometry (double): cm <-> m.
[[nodiscard]] constexpr double cm_to_m(double value_cm) { return value_cm / 100.0; }
[[nodiscard]] constexpr double m_to_cm(double value_m) { return 100.0 * value_m; }

// CORSIKA lengths (float, cm <-> m). The division is done in double and rounded
// to float once. A round trip back to cm is not always exact (see test_corsika).
[[nodiscard]] inline float corsika_cm_to_m(float value_cm) {
  return static_cast<float>(static_cast<double>(value_cm) / 100.0);
}
[[nodiscard]] inline float corsika_m_to_cm(float value_m) {
  return static_cast<float>(static_cast<double>(value_m) * 100.0);
}

} // namespace obdeect::stream
