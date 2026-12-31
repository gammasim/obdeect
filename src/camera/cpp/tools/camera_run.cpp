// obdeect camera run: the camera response of a camera-frame photon stream (docs/camera/index.md).
// Reads a photon stream from a file or stdin, simulates every telescope event with the camera
// model (detection, electronics, local trigger, readout) and writes the results.

#include "obdeect/camera/array_config.hpp"
#include "obdeect/camera/model_json.hpp"
#include "obdeect/camera/run.hpp"
#include "obdeect/camera/run_eventio.hpp"
#include "obdeect/camera/run_output.hpp"
#include "obdeect/camera/run_streaming.hpp"
#include "obdeect/stream/cli.hpp"
#include "obdeect/stream/stdin_buffer.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

namespace cam = obdeect::camera;
using obdeect::stream::cli::UsageError;

void usage() {
  std::fprintf(
      stderr,
      "usage: obdeect camera run [MODEL] [--telescope-model ID=FILE]... --seed N [-i FILE|-]\n"
      "                          [--workers N] [--telescope ID]... [--nsb] [--nsb-scale X]\n"
      "                          [--zenith-deg DEG] [--pointing-zenith-deg DEG\n"
      "                          --pointing-azimuth-deg DEG] [--nominal] [--allow-weighted]\n"
      "                          [--readout-all] [--forced-readout-time NS] [--trigger-only]\n"
      "                          [--pedestal-events N [--no-input]] [--run-number N]\n"
      "                          [--focal-length M]\n"
      "                          [--array-config CONFIG.json] [--eventio OUT.simtel]\n"
      "                          [--metadata FILE.json]\n"
      "                          [--output OUT.npz] [--keep-all-events] [--buffered]\n"
      "                          [--tmpdir DIR]\n"
      "Without -i and INPUT, --pedestal-events N simulates pedestal events only\n"
      "(--run-number, default 1; -i - reads the photon stream from stdin). With\n"
      "--telescope-model, --no-input selects a pedestal-only run, so that one positional\n"
      "is the default MODEL and not INPUT.\n");
}

// The pointing recorded in the EventIO output and used for its array configuration. A
// pedestal-only run without pointing records zenith 0, azimuth 0; the simulation is not affected.
std::optional<std::array<double, 2>> file_pointing(const cam::run::Run &run,
                                                   const cam::run::Options &options) {
  const auto pointing = run.pointing();
  if (!pointing && options.no_stream) {
    return std::array<double, 2>{0.0, 0.0};
  }
  return pointing;
}

void print_calibration_events(const cam::run::Options &options, const char *path) {
  if (options.pedestal_events > 0) {
    std::printf("obdeect camera run: %zu calibration events written to %s\n",
                options.telescopes.size() * options.pedestal_events, path);
  }
}

// The run with --array-config: each shower is decided and written as soon as it is complete, so the
// the memory of the telescope events does not grow with the number of showers (run_streaming.hpp;
// small per-shower bookkeeping does). The files written are those
// of the buffered path.
int run_streaming(cam::run::Run &run, std::istream &in, const cam::run::Options &options,
                  const cam::run::Models &models, const cam::ArrayConfig &array,
                  const std::optional<std::string> &eventio_path,
                  const std::optional<std::string> &output_path,
                  const std::optional<std::string> &tmpdir, std::optional<double> focal_length,
                  const obdeect::camera::eventio_output::HistoryMetadata *history,
                  std::uint64_t seed) {
  std::optional<cam::run::TempDir> temp;
  if (eventio_path || output_path) {
    temp.emplace(
        cam::run::streaming_detail::temp_base(tmpdir, eventio_path ? *eventio_path : *output_path));
  }
  std::optional<cam::run::NpzSpooler> npz;
  if (output_path) {
    npz.emplace(*output_path, *temp, models.single(), seed);
  }
  std::optional<cam::run::EventioStreamWriter> writer;
  if (eventio_path) {
    writer.emplace(*eventio_path, *temp, array, models, focal_length, history);
  }
  cam::run::ShowerPipeline pipeline(
      array, [&run, &options] { return file_pointing(run, options); }, run.info(),
      writer ? &*writer : nullptr, npz ? &*npz : nullptr);
  run.simulate_to(
      in, [&pipeline](cam::run::EventRecord &&record) { pipeline(std::move(record)); },
      [&pipeline] { pipeline.close_shower(); }, true);
  if (!options.telescopes.empty() && options.pedestal_events == 0) {
    for (const std::uint32_t t : options.telescopes) {
      if (run.stream_telescopes().count(t) == 0) {
        std::fprintf(stderr, "obdeect camera run: telescope %u is not in the stream\n", t);
      }
    }
  }
  pipeline.finish();
  const auto pointing =
      cam::run::require_pointing(file_pointing(run, options), "the array decision");
  if (npz) {
    npz->finish(run.realized(), run.info().run);
  }
  std::printf("obdeect camera run: %zu telescope events, %zu triggered, %zu skipped, %zu "
              "read out, written to %s\n",
              pipeline.records(), pipeline.triggered(), pipeline.skipped(), pipeline.read_out(),
              output_path ? output_path->c_str() : "None");
  if (writer) {
    const std::size_t events =
        writer->finish(cam::run::decision_config(array, pointing), run.info());
    std::printf("obdeect camera run: %zu array events written to %s\n", events,
                eventio_path->c_str());
    print_calibration_events(options, eventio_path->c_str());
  }
  return 0;
}

} // namespace

int main(int argc, char **argv) {
  std::ios::sync_with_stdio(false);
  return obdeect::stream::cli::run_tool(
      "obdeect camera run", obdeect::stream::cli::core_version(), argc, argv, usage, [&] {
        cam::run::Options options;
        std::optional<std::string> model_path;
        std::vector<std::pair<std::uint32_t, std::string>> telescope_models;
        std::optional<std::uint64_t> seed;
        bool keep_all_events = false, buffered = false, no_input = false;
        std::optional<std::string> tmpdir;
        std::optional<double> pointing_zenith_deg, pointing_azimuth_deg, focal_length;
        std::optional<std::uint32_t> run_number;
        std::optional<std::string> array_config, eventio_path, output_path, input_path,
            metadata_path;
        // Positionals: INPUT, or MODEL INPUT (the form `obdeect camera run` passes on).
        std::vector<std::string> positionals;
        {
          obdeect::stream::cli::Args args(argc, argv);
          std::string arg;
          while (args.next(arg)) {
            const auto value = [&](const char *name) { return args.value(name); };
            const auto number = [&](const char *name) {
              return obdeect::stream::cli::number(value(name), name);
            };
            if (arg == "--telescope-model") {
              const std::string spec = value("--telescope-model");
              const auto equals = spec.find('=');
              if (equals == std::string::npos || equals == 0 || equals + 1 == spec.size() ||
                  spec.find_first_not_of("0123456789") < equals) {
                throw UsageError("--telescope-model needs ID=FILE, got " + spec);
              }
              telescope_models.emplace_back(
                  static_cast<std::uint32_t>(obdeect::stream::cli::integer(
                      spec.substr(0, equals), "--telescope-model", 0, 0xFFFFFFFFLL)),
                  spec.substr(equals + 1));
            } else if (arg == "--seed") {
              const std::string text = value("--seed");
              if (text.empty() || text.find_first_not_of("0123456789") != std::string::npos) {
                throw UsageError("--seed: not an unsigned integer: " + text);
              }
              try {
                seed = std::stoull(text);
              } catch (const std::exception &) {
                throw UsageError("--seed: out of range (0 to 2^64 - 1): " + text);
              }
            } else if (arg == "--workers") {
              options.workers = static_cast<std::size_t>(
                  obdeect::stream::cli::integer(value("--workers"), "--workers", 1, 1 << 16));
            } else if (arg == "--telescope") {
              options.telescopes.insert(static_cast<std::uint32_t>(obdeect::stream::cli::integer(
                  value("--telescope"), "--telescope", 0, 0xFFFFFFFFLL)));
            } else if (arg == "--nsb") {
              options.nsb = true;
            } else if (arg == "--nsb-scale") {
              options.nsb_scale = number("--nsb-scale");
            } else if (arg == "--zenith-deg") {
              options.zenith_deg = number("--zenith-deg");
            } else if (arg == "--pointing-zenith-deg") {
              pointing_zenith_deg = number("--pointing-zenith-deg");
            } else if (arg == "--pointing-azimuth-deg") {
              pointing_azimuth_deg = number("--pointing-azimuth-deg");
            } else if (arg == "--nominal") {
              options.nominal = true;
            } else if (arg == "--allow-weighted") {
              options.allow_weighted = true;
            } else if (arg == "--readout-all") {
              options.readout_all = true;
            } else if (arg == "--trigger-only") {
              options.trigger_only = true;
            } else if (arg == "--keep-all-events") {
              keep_all_events = true;
            } else if (arg == "--buffered") {
              buffered = true;
            } else if (arg == "--tmpdir") {
              tmpdir = value("--tmpdir");
            } else if (arg == "--forced-readout-time") {
              options.forced_readout_time = number("--forced-readout-time");
            } else if (arg == "--pedestal-events") {
              options.pedestal_events = static_cast<std::uint32_t>(obdeect::stream::cli::integer(
                  value("--pedestal-events"), "--pedestal-events", 0, 0x7FFFFFFFLL));
            } else if (arg == "--no-input") {
              no_input = true;
            } else if (arg == "--run-number") {
              run_number = static_cast<std::uint32_t>(obdeect::stream::cli::integer(
                  value("--run-number"), "--run-number", 0, 0x7FFFFFFFLL));
            } else if (arg == "--focal-length") {
              focal_length = number("--focal-length");
            } else if (arg == "--array-config") {
              array_config = value("--array-config");
            } else if (arg == "--eventio") {
              eventio_path = value("--eventio");
            } else if (arg == "--metadata") {
              metadata_path = value("--metadata");
            } else if (arg == "--output") {
              output_path = value("--output");
            } else if (arg == "-i" || arg == "--input") {
              input_path = value("--input");
            } else if (arg == "-h" || arg == "--help") {
              usage();
              return 0;
            } else if (!arg.empty() && arg[0] == '-' && arg != "-") {
              throw UsageError("unknown option: " + arg);
            } else {
              positionals.push_back(arg);
            }
          }
        }
        // With -i/--input the positionals are the model only; without it, INPUT or MODEL INPUT.
        // Pedestal-only run: pedestal events and no input, i.e. no positionals, or one positional
        // without --telescope-model (the model). With --telescope-model, one positional is the
        // input unless --no-input says that it is the default model.
        if (no_input && input_path) {
          throw UsageError("--no-input conflicts with -i/--input");
        }
        if (no_input && options.pedestal_events == 0) {
          throw UsageError("--no-input needs --pedestal-events");
        }
        options.no_stream = options.pedestal_events > 0 && !input_path &&
                            (no_input || positionals.empty() ||
                             (positionals.size() == 1 && telescope_models.empty()));
        if (input_path || options.no_stream) {
          if (positionals.size() > 1) {
            throw UsageError("unexpected argument: " + positionals[1]);
          }
          if (!positionals.empty()) {
            model_path = positionals.front();
          }
        } else if (positionals.size() > 2) {
          throw UsageError("unexpected argument: " + positionals[2]);
        } else if (positionals.size() == 2) {
          model_path = positionals[0];
          input_path = positionals[1];
        } else if (positionals.size() == 1) {
          input_path = positionals[0];
        }
        const std::string input = input_path.value_or("-");
        if (!seed) {
          throw UsageError("--seed is required");
        }
        options.seed = *seed;
        // Option checks.
        if (metadata_path && !eventio_path) {
          throw UsageError(
              "--metadata needs --eventio: the metadata is written to the EventIO file");
        }
        if (options.nsb_scale && options.zenith_deg) {
          throw UsageError("--nsb-scale and --zenith-deg conflict: give one of them");
        }
        if (options.zenith_deg && !(*options.zenith_deg >= 0.0 && *options.zenith_deg <= 90.0)) {
          throw UsageError("--zenith-deg must be from 0 to 90");
        }
        if (pointing_zenith_deg.has_value() != pointing_azimuth_deg.has_value()) {
          throw UsageError(
              "give both --pointing-zenith-deg and --pointing-azimuth-deg, or neither");
        }
        if (pointing_zenith_deg && !(*pointing_zenith_deg >= 0.0 && *pointing_zenith_deg <= 90.0)) {
          throw UsageError("--pointing-zenith-deg must be from 0 to 90");
        }
        if (options.nsb_scale && !(*options.nsb_scale >= 0.0)) {
          throw UsageError("--nsb-scale must be >= 0");
        }
        if (options.pedestal_events > 0 && options.telescopes.empty()) {
          throw UsageError("--pedestal-events needs --telescope (the telescopes to simulate)");
        }
        if (options.forced_readout_time && !(options.readout_all || options.pedestal_events > 0)) {
          throw UsageError("--forced-readout-time needs --readout-all or --pedestal-events");
        }
        if (run_number && !options.no_stream) {
          throw UsageError("--run-number is for pedestal-only runs (no input); else the photon "
                           "stream gives the run number");
        }
        options.run_number = run_number.value_or(1);
        if (options.trigger_only) {
          if (options.readout_all || options.pedestal_events > 0) {
            throw UsageError("--trigger-only conflicts with --readout-all and --pedestal-events: "
                             "they need the samples");
          }
          if (array_config || eventio_path) {
            throw UsageError("--trigger-only conflicts with --array-config and --eventio: "
                             "the readout needs the samples");
          }
        }
        if (keep_all_events && options.trigger_only) {
          throw UsageError("--keep-all-events conflicts with --trigger-only: the samples and the "
                           "per-pixel arrays are not kept");
        }
        // The npz output holds every measurement of every telescope event, so it keeps them all, as
        // does --keep-all-events. Without both, what no output reads is freed during the run.
        options.keep_all_events = keep_all_events || output_path.has_value();
        options.eventio_output = eventio_path.has_value();
        if (focal_length && !(*focal_length > 0.0)) {
          throw UsageError("--focal-length must be positive");
        }
        if (array_config && options.readout_all) {
          throw UsageError("--array-config conflicts with --readout-all: the array decision reads "
                           "out triggered telescopes only");
        }
        if (pointing_zenith_deg) {
          constexpr double deg = 3.14159265358979323846 / 180.0;
          options.pointing =
              std::array<double, 2>{*pointing_zenith_deg * deg, *pointing_azimuth_deg * deg};
        }
        if (!model_path && telescope_models.empty()) {
          throw UsageError("give a camera model (MODEL) or --telescope-model ID=FILE");
        }

        // Camera models: each file once; errors name the file.
        cam::run::Models models;
        std::map<std::string, cam::run::Models::Entry> loaded;
        const auto load = [&](const std::string &path) {
          const auto it = loaded.find(path);
          if (it != loaded.end()) {
            return it->second;
          }
          cam::CameraModelFile file = cam::load_camera_model_document(path);
          cam::run::Models::Entry entry{
              std::make_shared<const cam::CameraModel>(std::move(file.model)),
              std::move(file.canonical)};
          return loaded.emplace(path, entry).first->second;
        };
        for (const auto &[id, path] : telescope_models) {
          models.set(id, load(path));
        }
        if (model_path) {
          models.set_default(load(*model_path));
        }
        // The array configuration; its pointing is the telescope pointing unless the command line
        // gives one.
        std::optional<cam::ArrayConfig> array;
        if (array_config) {
          array = cam::load_array_config(*array_config);
          if (array->pointing) {
            if (options.pointing) {
              throw std::invalid_argument(
                  "give the telescope pointing once: --pointing-zenith-deg or pointing_zenith in "
                  "--array-config, not both");
            }
            options.pointing = array->pointing;
          }
        }

        // The pedestal events are written to the EventIO output, so their telescopes must be in
        // the array configuration.
        if (array && eventio_path && options.pedestal_events > 0) {
          std::set<std::uint32_t> known;
          for (const cam::ArrayTelescope &t : array->decide.telescopes) {
            known.insert(t.telescope);
          }
          std::vector<std::uint32_t> absent;
          for (const std::uint32_t t : options.telescopes) {
            if (known.count(t) == 0) {
              absent.push_back(t);
            }
          }
          if (!absent.empty()) {
            throw std::invalid_argument("--array-config lacks telescopes " +
                                        cam::run::id_list(absent) + " of --pedestal-events");
          }
        }

        std::ifstream in_file;
        if (!options.no_stream && input != "-") {
          in_file.open(input, std::ios::binary);
          if (!in_file) {
            throw std::runtime_error("cannot open input stream: " + input);
          }
        }
        // Read before the simulation, so that a bad metadata file does not cost the run.
        std::optional<obdeect::camera::eventio_output::HistoryMetadata> history;
        if (metadata_path) {
          history = cam::run::load_history(*metadata_path);
        }
        obdeect::stream::StdinBuffer stdin_buffer;
        std::istream stdin_stream(&stdin_buffer);
        std::istream &in =
            input == "-" || options.no_stream ? stdin_stream : static_cast<std::istream &>(in_file);

        const cam::run::Models &models_ref = models;
        cam::run::Run run(options, models);
        if (array && !buffered) {
          return run_streaming(run, in, options, models_ref, *array, eventio_path, output_path,
                               tmpdir, focal_length, history ? &*history : nullptr, *seed);
        }
        auto records = run.simulate(in);

        if (!options.telescopes.empty() && options.pedestal_events == 0) {
          for (const std::uint32_t t : options.telescopes) {
            if (run.stream_telescopes().count(t) == 0) {
              std::fprintf(stderr, "obdeect camera run: telescope %u is not in the stream\n", t);
            }
          }
        }
        // The array decision: the telescopes of the stream must be in the array; the
        // stream's own array (positions of the stream) when there is no --array-config.
        const std::size_t n_stream = run.stream_records();
        if (array) {
          cam::run::check_array_telescopes(*array, records, n_stream);
        }
        std::optional<cam::run::ArrayFields> fields;
        std::optional<std::array<double, 2>> decided_pointing;
        std::vector<cam::run::ArrayEvent> decisions;
        if (array || eventio_path) {
          if (!array) {
            // The telescopes of the stream and, in the EventIO output, of the pedestal events.
            // Without a stream there are no positions: the telescopes are placed at (0, 0, 0).
            auto telescopes = run.stream_telescopes();
            auto positions = run.positions();
            if (eventio_path && options.pedestal_events > 0) {
              for (const std::uint32_t t : options.telescopes) {
                telescopes.insert(t);
                if (options.no_stream) {
                  positions.emplace(t, std::array<double, 3>{});
                }
              }
            }
            array = cam::run::stream_array_config(telescopes, positions);
          }
          decided_pointing =
              cam::run::require_pointing(file_pointing(run, options), "the array decision");
          decisions = cam::run::decide_events(*array, records, n_stream, *decided_pointing);
        }
        if (array_config) {
          fields = cam::run::array_fields(*array, records, decisions);
          cam::run::apply_readout_mask(records, n_stream, *fields);
        }
        std::size_t triggered = 0, skipped = 0, read_out = 0;
        for (const auto &r : records) {
          triggered += r.result.local.trigger.triggered ? 1 : 0;
          skipped += r.result.skipped ? 1 : 0;
          read_out += r.result.read ? 1 : 0;
        }
        if (output_path) {
          cam::run::write_npz(*output_path, records, models_ref.single(), *seed, run.realized(),
                              run.info().run, fields ? &*fields : nullptr, options.trigger_only);
        }
        std::printf("obdeect camera run: %zu telescope events, %zu triggered, %zu skipped, %zu "
                    "read out, written to %s\n",
                    records.size(), triggered, skipped, read_out,
                    output_path ? output_path->c_str() : "None");
        if (eventio_path) {
          // The EventIO output reads only the telescopes that the decision reads out, so the
          // readout mask above does not change it.
          const std::size_t events = cam::run::write_eventio(
              *eventio_path, records, decisions, *array, *decided_pointing, run.info(), models_ref,
              focal_length, history ? &*history : nullptr);
          std::printf("obdeect camera run: %zu array events written to %s\n", events,
                      eventio_path->c_str());
          print_calibration_events(options, eventio_path->c_str());
        }
        return 0;
      });
}
