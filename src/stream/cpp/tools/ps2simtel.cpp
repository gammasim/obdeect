// obdeect stream to-simtel: photon stream (file or stdin) to sim_telarray input (EventIO) on stdout
// or -o FILE.

#include "obdeect/stream/simtel.hpp"
#include "tool_io.hpp"
#include "tool_version.hpp"

#include <cstdio>
#include <fstream>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>

namespace {

void usage() {
  std::fprintf(stderr, "usage: obdeect stream to-simtel [--camera-map FILE] [--atmprof FILE] "
                       "[--bypass-optics 1|2|3] [--allow-pending FACTOR]... "
                       "[--allow-pending-atmosphere] [--scaled-factor FACTOR]... "
                       "[--unity-factor camera_transmission]... "
                       "[-o FILE|-] [input|-]\n");
}

// Value of --bypass-optics: sim_telarray Bypass_Optics mode 1, 2 or 3.
int parse_bypass_optics(const std::string &value) {
  if (value == "1") {
    return 1;
  }
  if (value == "2") {
    return 2;
  }
  if (value == "3") {
    return 3;
  }
  throw obdeect::stream::cli::UsageError("--bypass-optics must be 1, 2 or 3, not '" + value + "'");
}

} // namespace

int main(int argc, char **argv) {
  std::ios::sync_with_stdio(false);
  return run_stream_tool("obdeect stream to-simtel", argc, argv, usage, [&] {
    obdeect::stream::cli::Args args(argc, argv);
    std::string input = "-";
    std::string output = "-";
    std::string camera_path;
    std::string atmprof_path;
    std::set<std::string> allow_pending;
    std::set<std::string> scaled;
    std::set<std::string> unity;
    std::optional<int> bypass_optics;
    bool keep_telpos_height = false;
    bool have_input = false;
    std::string arg;
    while (args.next(arg)) {
      if (arg == "-h" || arg == "--help") {
        usage();
        return 0;
      }
      if (arg == "-o") {
        output = args.value(arg);
      } else if (arg == "--allow-pending") {
        allow_pending.insert(args.value(arg));
      } else if (arg == "--allow-pending-atmosphere") {
        allow_pending.insert("atmosphere");
      } else if (arg == "--scaled-factor") {
        scaled.insert(args.value(arg));
      } else if (arg == "--unity-factor") {
        unity.insert(args.value(arg));
      } else if (arg == "--bypass-optics") {
        const int mode = parse_bypass_optics(args.value(arg));
        if (bypass_optics && *bypass_optics != mode) {
          throw obdeect::stream::cli::UsageError("--bypass-optics given twice with different "
                                                 "modes");
        }
        bypass_optics = mode;
      } else if (arg == "--keep-telpos-height") {
        keep_telpos_height = true;
      } else if (arg == "--atmprof") {
        atmprof_path = args.value(arg);
      } else if (arg == "--camera-map") {
        camera_path = args.value(arg);
      } else if (arg.size() > 1 && arg[0] == '-') {
        throw obdeect::stream::cli::UsageError("unknown option " + arg);
      } else if (have_input) {
        throw obdeect::stream::cli::UsageError("only one input is accepted");
      } else {
        input = arg;
        have_input = true;
      }
    }

    // --keep-telpos-height is a deprecated alias of --bypass-optics 3 (heights are kept in mode 3).
    if (keep_telpos_height) {
      std::cerr << "obdeect stream to-simtel: warning: --keep-telpos-height is deprecated; it "
                   "implies --bypass-optics 3\n";
      if (bypass_optics && *bypass_optics != 3) {
        throw obdeect::stream::cli::UsageError("--keep-telpos-height implies --bypass-optics 3 "
                                               "and cannot be combined with --bypass-optics " +
                                               std::to_string(*bypass_optics));
      }
      bypass_optics = 3;
    }

    obdeect::stream::SimtelOptions options;
    options.warnings = &std::cerr;
    options.allow_pending = std::move(allow_pending);
    options.scaled = std::move(scaled);
    options.unity = std::move(unity);
    options.bypass_optics = bypass_optics;
    if (!camera_path.empty()) {
      std::ifstream map_file(camera_path);
      if (!map_file) {
        throw std::runtime_error("cannot open camera map " + camera_path);
      }
      options.camera = obdeect::stream::read_camera_map(map_file);
    }
    if (!atmprof_path.empty()) {
      std::ifstream table_file(atmprof_path);
      if (!table_file) {
        throw std::runtime_error("cannot open atmospheric table " + atmprof_path);
      }
      options.atmprof = obdeect::stream::read_atmprof_text(table_file, atmprof_path);
    }

    obdeect::stream::reject_same_file(input, output);
    obdeect::stream::tool::Input in{input};
    obdeect::stream::tool::Output out{output};
    obdeect::stream::stream_to_simtel(in.stream(), out.stream(), std::move(options));
    out.finish();
    return 0;
  });
}
