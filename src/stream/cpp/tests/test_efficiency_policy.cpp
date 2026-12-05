#include "check.hpp"

#include "obdeect/stream/efficiency_policy.hpp"
#include "obdeect/stream/simtel.hpp"

#include <optional>
#include <string>

using namespace obdeect::stream;

int main() {
  return run_checks([] {
    // Place of each factor on the light path, and the names outside the vocabulary.
    CHECK(factor_stage("atmosphere") == PathStage::atmosphere);
    CHECK(factor_stage("scattering") == PathStage::atmosphere);
    CHECK(factor_stage("mirror_reflectivity") == PathStage::telescope);
    CHECK(factor_stage("telescope_transmission") == PathStage::telescope);
    CHECK(factor_stage("telescope_transmission_constant") == PathStage::telescope);
    CHECK(factor_stage("qe") == PathStage::camera);
    CHECK(factor_stage("camera_transmission") == PathStage::camera);
    CHECK(factor_stage("camera_filter") == PathStage::camera);
    CHECK(factor_stage("camera_window") == PathStage::camera);
    CHECK(factor_stage("wavelength") == PathStage::none);
    CHECK(!factor_stage("unknown_factor").has_value());
    CHECK(known_factor("camera_window"));
    CHECK(!known_factor("unknown_factor"));

    // A factor acts on the photons of a frame when its place lies downstream of the frame.
    CHECK(acts_downstream_of(PhotonFrame::ground, PathStage::telescope));
    CHECK(acts_downstream_of(PhotonFrame::ground, PathStage::camera));
    CHECK(!acts_downstream_of(PhotonFrame::ground, PathStage::atmosphere));
    CHECK(acts_downstream_of(PhotonFrame::camera, PathStage::camera));
    CHECK(!acts_downstream_of(PhotonFrame::camera, PathStage::telescope));

    // sim_telarray applies the factors it models, in the frames where they act: the camera
    // factors in both frames, the mirror and telescope factors in the ground frame only.
    for (const std::string factor : {"qe", "camera_transmission", "camera_filter"}) {
      CHECK(simtel_detail::sim_telarray_applies(factor, false));
      CHECK(simtel_detail::sim_telarray_applies(factor, true));
    }
    for (const std::string factor : {"mirror_reflectivity", "telescope_transmission"}) {
      CHECK(simtel_detail::sim_telarray_applies(factor, false));
      CHECK(!simtel_detail::sim_telarray_applies(factor, true));
    }
    for (const std::string factor : {"atmosphere", "scattering", "telescope_transmission_constant",
                                     "camera_window", "wavelength", "unknown_factor"}) {
      CHECK(!simtel_detail::sim_telarray_applies(factor, false));
      CHECK(!simtel_detail::sim_telarray_applies(factor, true));
    }
  });
}
