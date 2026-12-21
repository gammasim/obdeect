#include "camera_fixtures.hpp"
#include "check.hpp"

#include "obdeect/camera/curve.hpp"
#include "obdeect/camera/model.hpp"
#include "obdeect/camera/random.hpp"

#include <set>
#include <stdexcept>

using namespace obdeect::camera;

int main() {
  return run_checks([] {
    // The random-number identity holds 16 bits of pixel index: 65536 pixels pass, 65537 are
    // rejected when the model is validated (not later from inside a draw).
    {
      CameraModel big = camera_fixtures::hex7();
      for (std::size_t i = big.pixels.size(); i < 65536; ++i) {
        camera_fixtures::add_pixel(big, 1.0, 1.0);
      }
      big.validate();
      camera_fixtures::add_pixel(big, 1.0, 1.0);
      CHECK(throws_with([&] { big.validate(); }, "at most 65536 pixels"));
    }
    // Curve: linear inside, zero outside, exact at nodes.
    const Curve c{.x = {1.0, 2.0, 4.0}, .y = {10.0, 20.0, 0.0}};
    c.validate("c");
    CHECK_NEAR(c.at(1.0), 10.0, 0.0);
    CHECK_NEAR(c.at(1.5), 15.0, 1e-12);
    CHECK_NEAR(c.at(3.0), 10.0, 1e-12);
    CHECK_NEAR(c.at(4.0), 0.0, 0.0);
    CHECK(c.at(0.999) == 0.0);
    CHECK(c.at(4.001) == 0.0);
    CHECK(
        throws_with([] { Curve{.x = {1.0, 1.0}, .y = {0.0, 0.0}}.validate("bad"); }, "increasing"));
    CHECK(throws_with([] { Curve{.x = {1.0}, .y = {}}.validate("bad"); }, "bad"));

    // Table2D: bilinear.
    const Table2D t{.u = {0.0, 1.0}, .v = {0.0, 2.0}, .values = {0.0, 2.0, 1.0, 3.0}};
    t.validate("t");
    CHECK_NEAR(t.at(0.5, 1.0), 1.5, 1e-12);
    CHECK_NEAR(t.at(1.0, 2.0), 3.0, 1e-12);
    CHECK(t.at(-0.1, 1.0) == 0.0);

    // Fixtures validate; inconsistent models are rejected.
    camera_fixtures::hex7().validate();
    camera_fixtures::square4_curved().validate();
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.pixels.qe_scale.pop_back();
          m.validate();
        },
        "qe_scale"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.detection.camera_transmission = 1.5;
          m.validate();
        },
        "camera_transmission"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.trigger.groups[0].pixels.push_back(99);
          m.trigger.groups[0].required.push_back(0);
          m.validate();
        },
        "outside the camera"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.trigger.kind = TriggerKind::majority;
          m.trigger.groups[0].multiplicity = 8;
          m.validate();
        },
        "multiplicity"));
    CHECK(throws_with(
        [] {
          auto m = camera_fixtures::hex7();
          m.pixels.nz[0] = 0.5;
          m.validate();
        },
        "unit normal"));

    // Every non-negative trigger parameter must reject non-finite values.
    for (double Trigger::*field :
         {&Trigger::time_step, &Trigger::clipping, &Trigger::gate_length, &Trigger::hysteresis,
          &Trigger::time_over_threshold, &Trigger::sigsum_over_threshold,
          &Trigger::output_amplitude, &Trigger::output_rise_time, &Trigger::output_fall_time,
          &Trigger::min_time, &Trigger::min_sigsum, &Trigger::amplitude}) {
      auto m = camera_fixtures::hex7();
      m.trigger.*field = std::numeric_limits<double>::infinity();
      CHECK(throws_with([&] { m.validate(); }, "trigger"));
    }
    // An empty sensitivity list means no variation, including when gains are shared.
    {
      Variations variations;
      variations.sensitivity_shared_between_gains = true;
      variations.validate(2);
    }

    // Optics (optional): the focal length is positive; the effective focal length is 0 (unknown) or
    // within [0.9, 1.25] x focal length (implausible values are zeroed).
    {
      auto with = [](double focal, double effective) {
        auto m = camera_fixtures::hex7();
        m.optics = Optics{focal, effective};
        m.validate();
      };
      with(28.0, 29.237);
      with(28.0, 0.0);
      with(28.0, 0.9 * 28.0);
      with(28.0, 1.25 * 28.0);
      CHECK(throws_with([&] { with(0.0, 0.0); }, "optics.focal_length"));
      CHECK(throws_with([&] { with(-28.0, 0.0); }, "optics.focal_length"));
      CHECK(throws_with([&] { with(28.0, 1.3 * 28.0); }, "effective_focal_length"));
      CHECK(throws_with([&] { with(28.0, 0.5 * 28.0); }, "effective_focal_length"));
      CHECK(throws_with([&] { with(28.0, -1.0); }, "effective_focal_length"));
    }

    // Random keys: distinct streams, reuses and pixels give distinct draws; same key repeats.
    const EventKey e{.seed = 42, .event = 7, .telescope = 3, .reuse = 0};
    std::set<double> seen;
    seen.insert(photon_uniforms(e, Stream::detection, 5)[0]);
    seen.insert(photon_uniforms(e, Stream::nsb, 5)[0]);
    seen.insert(photon_uniforms(EventKey{.seed = 42, .event = 7, .telescope = 3, .reuse = 1},
                                Stream::detection, 5)[0]);
    seen.insert(pixel_uniforms(e, Stream::nsb, 1, 0)[0]);
    seen.insert(pixel_uniforms(e, Stream::nsb, 2, 0)[0]);
    seen.insert(pixel_uniforms(e, Stream::nsb, 1, std::uint64_t{1} << 24)[0]);
    CHECK(seen.size() == 6);
    CHECK(photon_uniforms(e, Stream::detection, 5) == photon_uniforms(e, Stream::detection, 5));
    CHECK(throws_with<std::out_of_range>([] {
      (void)photon_uniforms(EventKey{.seed = 1, .event = 1, .telescope = 1, .reuse = max_reuse + 1},
                            Stream::detection, 0);
    }));
    CHECK(throws_with<std::out_of_range>(
        [] { (void)pixel_uniforms(EventKey{}, Stream::nsb, max_pixel + 1, 0); }));

    // Optional NSB amplitude distribution and telescope skip cut: validated when given.
    {
      CameraModel m = camera_fixtures::hex7();
      m.spe.amplitude_pdf_nsb = Curve{.x = {0.0, 0.5, 1.0}, .y = {0.0, 1.0, 0.0}};
      m.validate();
      m.spe.amplitude_pdf_nsb = Curve{.x = {1.0, 0.5}, .y = {0.0, 1.0}};
      CHECK(throws_with([&] { m.validate(); }, "amplitude_pdf_nsb"));
      m = camera_fixtures::hex7();
      m.trigger.min_photons = -1.0;
      CHECK(throws_with([&] { m.validate(); }, "min_photons"));
      m.trigger.min_photons = 250.0;
      m.trigger.min_photoelectrons = 3;
      m.validate();
    }
  });
}
