#include "check.hpp"

#include "obdeect/camera/model_json.hpp"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>

using namespace obdeect::camera;

namespace {

// A labelled synthetic model (schema 1.0.0): two hexagonal pixels, one analog-sum trigger, two
// gains. Values
// are round numbers, not a real camera.
constexpr std::string_view kValid = R"JSON({
  "schema": "obdeect.camera.model",
  "schema_version": "1.0.0",
  "name": "test-json-2",
  "camera": {
    "pixels": {
      "shape": "hexagon",
      "size": 0.05,
      "rotation": 0.0,
      "layout": {
        "id": [0, 1],
        "module": [0, 0],
        "enabled": [1, 0],
        "x": [0.0, 0.05],
        "y": [0.0, 0.0],
        "z": [0.0, 0.0],
        "nx": [0.0, 0.0],
        "ny": [0.0, 0.0],
        "nz": [1.0, 1.0],
        "relative_qe": [1.0, 1.0],
        "relative_gain": [1.0, 1.0],
        "nsb_rate": [0.0, 0.0],
        "time_offset": [0.0, 0.0]
      },
      "light_guide": null
    },
    "entrance": {"window": null},
    "photodetector": {
      "type": "sipm",
      "detection_efficiency": {"x": [300.0, 400.0, 600.0], "y": [0.2, 0.3, 0.1]},
      "collection_efficiency": 1.0,
      "gain": {"value": 1.0},
      "sipm": null,
      "pmt": null,
      "timing": {"photon_jitter": 0.0},
      "single_pe_response": {"amplitude_pdf": {"x": [0.0, 1.0, 2.0], "y": [0.0, 1.0, 0.0]}},
      "equalisation": {"flatfielding": false}
    },
    "signal_chain": {
      "coupling": false,
      "gain_channels": [
        {"name": "high_gain", "pulse_shape": {"x": [0.0, 2.0], "y": [0.0, 1.0]},
         "amplitude": 10.0, "pedestal": 400.0, "noise": 0.0, "saturation": 4095.0},
        {"name": "low_gain", "pulse_shape": {"x": [0.0, 2.0], "y": [0.0, 1.0]},
         "amplitude": 0.5, "pedestal": 400.0, "noise": 0.0, "saturation": 4095.0}
      ]
    },
    "digitiser": {"sampling_rate": 1.0},
    "readout": {"window": {"bins": 40, "offset": -10.0}},
    "trigger": {
      "algorithm": "analog_sum",
      "groups": [{"id": 0, "pixels": [0, 1], "required": [0, 0], "multiplicity": 2}],
      "delay_compensation": 0.0,
      "time_step": 0.25,
      "pixel_signal": {"amplitude": 2.0, "coupling": false,
                       "pulse_shape": {"x": [0.0, 2.0], "y": [0.0, 1.0]}},
      "analog_sum": {"threshold": 20.0, "clipping": 0.0, "offset": 0.0}
    }
  },
  "conditions": {"night_sky": {"airmass_scaling": null}},
  "run": {"analog_step": 0.25, "trace_start": -20.0, "trace_length": 120.0},
  "provenance": {"model_version": "test", "telescope": "TEST-02", "parameters": {}}
})JSON";

// Replaces the first occurrence of `from` in `text` (the fixture text is fixed, so it exists).
std::string edit(std::string text, std::string_view from, std::string_view to) {
  const auto at = text.find(from);
  if (at == std::string::npos)
    throw std::logic_error("fixture edit: text not found: " + std::string(from));
  text.replace(at, from.size(), to);
  return text;
}

// Reports whether load(text) throws std::invalid_argument with `fragment` in the message.
bool rejects(const std::string &text, std::string_view fragment) {
  return throws_with([&] { (void)load_camera_model_json(text); }, fragment);
}

// The model kValid describes, built by hand.
CameraModel expected_model() {
  CameraModel m;
  m.name = "test-json-2";
  m.pixel_shape = PixelShape::hexagon;
  m.pixel_size = 0.05;
  m.pixel_rotation = 0.0;
  Pixels &p = m.pixels;
  p.x = {0.0, 0.05};
  p.y = {0.0, 0.0};
  p.z = {0.0, 0.0};
  p.nx = {0.0, 0.0};
  p.ny = {0.0, 0.0};
  p.nz = {1.0, 1.0};
  p.id = {0, 1};
  p.module = {0, 0};
  p.enabled = {1, 0};
  p.qe_scale = {1.0, 1.0};
  p.gain_scale = {1.0, 1.0};
  p.nsb_rate = {0.0, 0.0};
  p.time_offset = {0.0, 0.0};
  m.detection.quantum_efficiency = Curve{.x = {300.0, 400.0, 600.0}, .y = {0.2, 0.3, 0.1}};
  m.detection.collection_efficiency = 1.0;
  m.spe.amplitude_pdf = Curve{.x = {0.0, 1.0, 2.0}, .y = {0.0, 1.0, 0.0}};
  m.spe.time_jitter = 0.0;
  Electronics &e = m.electronics;
  e.sampling_rate = 1.0;
  e.n_samples = 40;
  e.readout_offset = -10.0;
  e.analog_step = 0.25;
  e.trace_start = -20.0;
  e.trace_length = 120.0;
  const Curve pulse{.x = {0.0, 2.0}, .y = {0.0, 1.0}};
  e.gains = {GainChannel{.pulse_shape = pulse,
                         .amplitude = 10.0,
                         .pedestal = 400.0,
                         .noise = 0.0,
                         .max_signal = 4095.0},
             GainChannel{.pulse_shape = pulse,
                         .amplitude = 0.5,
                         .pedestal = 400.0,
                         .noise = 0.0,
                         .max_signal = 4095.0}};
  Trigger &t = m.trigger;
  t.kind = TriggerKind::analog_sum;
  TriggerGroup group;
  group.pixels = {0, 1};
  group.required = {0, 0};
  group.multiplicity = 2;
  t.groups = {group};
  t.pulse_shape = pulse;
  t.amplitude = 2.0;
  t.threshold = 20.0;
  t.clipping = 0.0;
  t.hysteresis = 0.0;
  t.time_step = 0.25;
  t.delay = 0.0;
  return m;
}

void check_same_model(const CameraModel &a, const CameraModel &b) {
  CHECK(a.name == b.name);
  CHECK(a.pixel_shape == b.pixel_shape);
  CHECK_NEAR(a.pixel_size, b.pixel_size, 0.0);
  CHECK_NEAR(a.pixel_rotation, b.pixel_rotation, 0.0);
  CHECK(a.pixels.x == b.pixels.x);
  CHECK(a.pixels.y == b.pixels.y);
  CHECK(a.pixels.z == b.pixels.z);
  CHECK(a.pixels.nx == b.pixels.nx);
  CHECK(a.pixels.ny == b.pixels.ny);
  CHECK(a.pixels.nz == b.pixels.nz);
  CHECK(a.pixels.id == b.pixels.id);
  CHECK(a.pixels.module == b.pixels.module);
  CHECK(a.pixels.enabled == b.pixels.enabled);
  CHECK(a.pixels.qe_scale == b.pixels.qe_scale);
  CHECK(a.pixels.gain_scale == b.pixels.gain_scale);
  CHECK(a.pixels.nsb_rate == b.pixels.nsb_rate);
  CHECK(a.pixels.time_offset == b.pixels.time_offset);
  CHECK(a.detection.quantum_efficiency.x == b.detection.quantum_efficiency.x);
  CHECK(a.detection.quantum_efficiency.y == b.detection.quantum_efficiency.y);
  CHECK_NEAR(a.detection.collection_efficiency, b.detection.collection_efficiency, 0.0);
  CHECK_NEAR(a.detection.camera_transmission, b.detection.camera_transmission, 0.0);
  CHECK(a.detection.pixel_cells == b.detection.pixel_cells);
  CHECK(a.detection.filter.values.empty() && b.detection.filter.values.empty());
  CHECK(a.detection.light_guide.x.empty() && b.detection.light_guide.x.empty());
  CHECK(a.spe.amplitude_pdf.x == b.spe.amplitude_pdf.x);
  CHECK(a.spe.amplitude_pdf.y == b.spe.amplitude_pdf.y);
  CHECK_NEAR(a.spe.time_jitter, b.spe.time_jitter, 0.0);
  CHECK_NEAR(a.electronics.sampling_rate, b.electronics.sampling_rate, 0.0);
  CHECK(a.electronics.n_samples == b.electronics.n_samples);
  CHECK_NEAR(a.electronics.readout_offset, b.electronics.readout_offset, 0.0);
  CHECK_NEAR(a.electronics.analog_step, b.electronics.analog_step, 0.0);
  CHECK_NEAR(a.electronics.trace_start, b.electronics.trace_start, 0.0);
  CHECK_NEAR(a.electronics.trace_length, b.electronics.trace_length, 0.0);
  CHECK(a.electronics.gains.size() == b.electronics.gains.size());
  for (std::size_t g = 0; g < a.electronics.gains.size() && g < b.electronics.gains.size(); ++g) {
    const GainChannel &x = a.electronics.gains[g];
    const GainChannel &y = b.electronics.gains[g];
    CHECK(x.pulse_shape.x == y.pulse_shape.x);
    CHECK(x.pulse_shape.y == y.pulse_shape.y);
    CHECK_NEAR(x.amplitude, y.amplitude, 0.0);
    CHECK_NEAR(x.pedestal, y.pedestal, 0.0);
    CHECK_NEAR(x.noise, y.noise, 0.0);
    CHECK_NEAR(x.max_signal, y.max_signal, 0.0);
  }
  CHECK(a.trigger.kind == b.trigger.kind);
  CHECK(a.trigger.groups.size() == b.trigger.groups.size());
  if (a.trigger.groups.size() == 1 && b.trigger.groups.size() == 1) {
    CHECK(a.trigger.groups[0].pixels == b.trigger.groups[0].pixels);
    CHECK(a.trigger.groups[0].required == b.trigger.groups[0].required);
    CHECK(a.trigger.groups[0].multiplicity == b.trigger.groups[0].multiplicity);
    CHECK(a.trigger.groups[0].presum_from.empty() && b.trigger.groups[0].presum_from.empty());
  }
  CHECK(a.trigger.pulse_shape.y == b.trigger.pulse_shape.y);
  CHECK_NEAR(a.trigger.amplitude, b.trigger.amplitude, 0.0);
  CHECK_NEAR(a.trigger.threshold, b.trigger.threshold, 0.0);
  CHECK_NEAR(a.trigger.clipping, b.trigger.clipping, 0.0);
  CHECK_NEAR(a.trigger.gate_length, b.trigger.gate_length, 0.0);
  CHECK_NEAR(a.trigger.hysteresis, b.trigger.hysteresis, 0.0);
  CHECK_NEAR(a.trigger.time_step, b.trigger.time_step, 0.0);
  CHECK_NEAR(a.trigger.delay, b.trigger.delay, 0.0);
  CHECK(a.trigger.gate_strict == b.trigger.gate_strict);
  CHECK(a.optics.has_value() == b.optics.has_value());
}

} // namespace

int main() {
  return run_checks([] {
    // The valid model loads and equals the hand-built model field by field.
    const CameraModel loaded = load_camera_model_json(kValid);
    check_same_model(loaded, expected_model());
    loaded.validate();
    CHECK(loaded.pixels.size() == 2);
    CHECK(!loaded.optics.has_value());

    // Optional sections that are null count as absent; optional sections given are read.
    const std::string with_optics =
        edit(std::string(kValid), "\"provenance\"",
             "\"optics\": {\"focal_length\": 16.0, \"effective_focal_length\": 17.0},\n"
             "  \"provenance\"");
    const CameraModel optical = load_camera_model_json(with_optics);
    CHECK(optical.optics.has_value());
    if (optical.optics) {
      CHECK_NEAR(optical.optics->focal_length, 16.0, 0.0);
      CHECK_NEAR(optical.optics->effective_focal_length, 17.0, 0.0);
    }

    // Pixel frame and mirror class (optional, in camera.pixels): mirror_class is required with
    // frame "T".
    {
      const auto with_keys = [&](const std::string &text, const std::string &keys) {
        return edit(text, "\"rotation\": 0.0,", "\"rotation\": 0.0, " + keys + ",");
      };
      const std::string valid(kValid);
      // A dual-mirror camera in the T frame has its pixel normals along -z.
      const std::string dual_text =
          with_keys(edit(valid, "\"nz\": [1.0, 1.0]", "\"nz\": [-1.0, -1.0]"),
                    "\"frame\": \"T\", \"mirror_class\": 2");
      const CameraModel dual = load_camera_model_json(dual_text);
      CHECK(dual.pixel_frame == PixelFrame::T);
      CHECK(dual.mirror_class.has_value() && *dual.mirror_class == 2);
      CHECK(loaded.pixel_frame == PixelFrame::sim_telarray);
      CHECK(!loaded.mirror_class.has_value());
      CHECK(rejects(with_keys(valid, "\"frame\": \"T\""), "pixel_frame \"T\" needs mirror_class"));
      CHECK(rejects(with_keys(valid, "\"mirror_class\": 2"),
                    "mirror_class is given with pixel_frame"));
      CHECK(rejects(with_keys(valid, "\"frame\": \"t\", \"mirror_class\": 2"),
                    "unknown pixel frame 't'"));
      CHECK(rejects(with_keys(valid, "\"frame\": \"T\", \"mirror_class\": 3"),
                    "model.camera.pixels.mirror_class: expected 1 or 2, not 3"));
      CHECK(rejects(with_keys(valid, "\"frame\": \"T\", \"mirror_class\": 2.0"),
                    "model.camera.pixels.mirror_class"));
      // The sign of nz must follow the mirror class: -z for class 2, +z for class 1.
      CHECK(rejects(with_keys(valid, "\"frame\": \"T\", \"mirror_class\": 2"),
                    "mirror_class 2 needs nz < 0"));
      CHECK(rejects(edit(dual_text, "\"mirror_class\": 2", "\"mirror_class\": 1"),
                    "mirror_class 1 needs nz > 0"));
      const CameraModel single =
          load_camera_model_json(with_keys(valid, "\"frame\": \"T\", \"mirror_class\": 1"));
      CHECK(single.mirror_class.has_value() && *single.mirror_class == 1);
    }

    // Key errors, as the Python check reports them.
    CHECK(rejects(edit(std::string(kValid), "\"provenance\"", "\"extra\": 1, \"provenance\""),
                  "model: unknown extra"));
    CHECK(rejects(edit(std::string(kValid), ", \"trace_length\": 120.0", ""),
                  "model.run: missing trace_length"));
    CHECK(rejects(edit(std::string(kValid), "\"trigger\": {", "\"trigger2\": {"),
                  "model.camera: missing trigger"));
    CHECK(rejects(edit(std::string(kValid), "\"time_step\": 0.25", "\"time_step\": 0.25, \"x\": 1"),
                  "model.camera.trigger: unknown x"));
    CHECK(rejects(edit(std::string(kValid), "\"time_offset\": [0.0, 0.0]",
                       "\"time_offset\": [0.0, 0.0], \"nsb\": [1]"),
                  "model.camera.pixels.layout: unknown nsb"));
    CHECK(
        rejects(edit(std::string(kValid), "\"time_offset\": [0.0, 0.0]", "\"time_offset\": [0.0]"),
                "model.camera.pixels.layout.time_offset: expected 2 values"));
    CHECK(rejects(edit(std::string(kValid), "\"id\": [0, 1]", "\"id\": [1, 1]"),
                  "model.camera.pixels.layout.id: pixel ids must be unique"));
    CHECK(rejects(edit(std::string(kValid), "\"pixels\": [0, 1]", "\"pixels\": [0, 7]"),
                  "model.camera.trigger.group.definition[0].pixels: unknown pixel ids [7]"));
    CHECK(rejects(edit(std::string(kValid), "\"multiplicity\": 2", "\"multiplicity\": 0"),
                  "group.definition[0].multiplicity: expected an integer >= 1, found 0"));
    CHECK(rejects(edit(std::string(kValid), "\"analog_sum\": {", "\"majority\": {"),
                  "model.camera.trigger.analog_sum: must be given for analog_sum only"));
    CHECK(rejects(edit(std::string(kValid), "\"name\": \"low_gain\"", "\"name\": \"high_gain\""),
                  "gain_channels: names must be high_gain, then low_gain"));
    CHECK(rejects(edit(std::string(kValid), "\"window\": null", "\"window\": {\"type\": \"x\"}"),
                  "model.camera.entrance.window: expected null or a type of traced, filter"));

    // Schema name and version.
    CHECK(rejects(edit(std::string(kValid), "\"obdeect.camera.model\"", "\"other\""),
                  "model: schema must be 'obdeect.camera.model', not 'other'"));
    CHECK(rejects(
        edit(std::string(kValid), "\"schema_version\": \"1.0.0\"", "\"schema_version\": \"0.1.0\""),
        "unsupported schema_version 0.1.0"));

    // Wrong types are reported with the key path.
    CHECK(rejects(edit(std::string(kValid), "\"bins\": 40", "\"bins\": \"40\""),
                  "model.camera.readout.window.bins: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"bins\": 40", "\"bins\": 40.5"),
                  "model.camera.readout.window.bins: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"bins\": 40", "\"bins\": true"),
                  "model.camera.readout.window.bins: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"name\": \"test-json-2\"", "\"name\": 3"),
                  "model.name: expected a string"));
    CHECK(rejects(edit(std::string(kValid), "\"photon_jitter\": 0.0", "\"photon_jitter\": true"),
                  "model.camera.photodetector.timing.photon_jitter: expected a number"));
    CHECK(rejects(edit(std::string(kValid), "\"shape\": \"hexagon\"", "\"shape\": \"octagon\""),
                  "model.camera.pixels.shape: expected one of circle, hexagon, square"));
    CHECK(rejects(edit(std::string(kValid), "\"enabled\": [1, 0]", "\"enabled\": [1, 2]"),
                  "model.camera.pixels.layout.enabled: expected 0 or 1"));
    CHECK(rejects(edit(std::string(kValid), "\"trace_start\": -20.0",
                       "\"trace_start\": -20.0, \"store_photoelectrons\": -2"),
                  "model.run.store_photoelectrons: expected an integer >= -1"));

    // Non-finite values: JSON has no NaN or Infinity, and 1e400 overflows the parser.
    CHECK(rejects(edit(std::string(kValid), "\"photon_jitter\": 0.0", "\"photon_jitter\": 1e400"),
                  "not valid JSON"));
    CHECK(rejects(edit(std::string(kValid), "\"photon_jitter\": 0.0", "\"photon_jitter\": NaN"),
                  "not valid JSON"));

    // Syntax errors are rejected too.
    CHECK(rejects(std::string(kValid) + " x", "not valid JSON"));
    CHECK(rejects("[1, 2]", "model: expected an object"));

    // Integer fields take integer literals only, as in Python: 40.0 is a float there.
    CHECK(rejects(edit(std::string(kValid), "\"bins\": 40", "\"bins\": 40.0"),
                  "model.camera.readout.window.bins: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"bins\": 40", "\"bins\": 4e1"),
                  "model.camera.readout.window.bins: expected an integer"));
    CHECK(rejects(edit(std::string(kValid), "\"id\": [0, 1]", "\"id\": [0.0, 1]"),
                  "model.camera.pixels.layout.id: expected an integer"));

    // Run settings: skip cuts and the photo-electron list selection.
    const CameraModel cuts = load_camera_model_json(
        edit(std::string(kValid), "\"trace_start\": -20.0",
             "\"trace_start\": -20.0, \"min_photons\": 50.0, \"min_photoelectrons\": 5, "
             "\"store_photoelectrons\": 10"));
    CHECK_NEAR(cuts.trigger.min_photons, 50.0, 0.0);
    CHECK(cuts.trigger.min_photoelectrons == 5);
    CHECK(cuts.trigger.store_photoelectrons == 10);
    CHECK(loaded.trigger.store_photoelectrons == -1);

    // Canonical text: layout and key order do not change it; a changed value does; a float 1.0
    // is not the integer 1 (Python's json.dumps(sort_keys=True) differs too).
    const std::string canonical = json_model::canonical_text(json::Parser::parse(kValid));
    const std::string reformatted = edit(std::string(kValid), "\"size\": 0.05,", "\"size\":0.05,");
    const std::string reordered =
        edit(std::string(kValid), "\"size\": 0.05,\n      \"rotation\": 0.0,",
             "\"rotation\": 0.0,\n      \"size\": 0.05,");
    CHECK(json_model::canonical_text(json::Parser::parse(reformatted)) == canonical);
    CHECK(json_model::canonical_text(json::Parser::parse(reordered)) == canonical);
    CHECK(json_model::canonical_text(json::Parser::parse(
              edit(std::string(kValid), "\"size\": 0.05", "\"size\": 0.5"))) != canonical);
    CHECK(json_model::canonical_text(
              json::Parser::parse(edit(std::string(kValid), "\"collection_efficiency\": 1.0",
                                       "\"collection_efficiency\": 1"))) !=
          json_model::canonical_text(json::Parser::parse(kValid)));

    // Files: the same loader; a missing file is an error.
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() / "obdeect_test_model_json";
    std::filesystem::create_directories(dir);
    const std::filesystem::path good = dir / "valid.json";
    {
      std::ofstream out(good);
      out << kValid;
    }
    check_same_model(load_camera_model_file(good), expected_model());
    const CameraModelFile document = load_camera_model_document(good);
    check_same_model(document.model, expected_model());
    CHECK(document.canonical == canonical);
    const std::filesystem::path bad = dir / "bad.json";
    {
      std::ofstream out(bad);
      out << edit(std::string(kValid), "\"bins\": 40", "\"bins\": 40,,");
    }
    CHECK(throws_with([&] { (void)load_camera_model_file(bad); }, "bad.json: not valid JSON"));
    CHECK(throws_with<std::runtime_error>(
        [&] { (void)load_camera_model_file(dir / "missing.json"); }, "cannot open"));
    std::error_code ignored;
    std::filesystem::remove_all(dir, ignored);
  });
}
