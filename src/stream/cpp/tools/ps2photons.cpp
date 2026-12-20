// obdeect stream to-photons: weighted photon stream (file or stdin) to unit-weight photons on
// stdout or -o FILE.

#include "obdeect/stream/parse.hpp"
#include "obdeect/stream/unit_photons.hpp"
#include "tool_io.hpp"
#include "tool_version.hpp"

#include <cstdio>
#include <string>

namespace {

void usage() {
  std::fprintf(stderr, "usage: obdeect stream to-photons [--keep FRACTION] [--fov-radius RADIUS "
                       "--telescope-zenith D --telescope-azimuth D] [--seed N] "
                       "[--max-photons N] [-o FILE|-] [input|-]\n");
}

} // namespace

int main(int argc, char **argv) {
  std::ios::sync_with_stdio(false);
  return run_stream_tool("obdeect stream to-photons", argc, argv, usage, [&] {
    obdeect::stream::cli::Args args(argc, argv);
    std::string input = "-";
    std::string output = "-";
    obdeect::stream::UnitPhotonOptions options;
    options.producer = std::string("obdeect stream to-photons ") + OBDEECT_STREAM_PACKAGE_VERSION;
    bool have_input = false;
    std::string arg;
    while (args.next(arg)) {
      if (arg == "-h" || arg == "--help") {
        usage();
        return 0;
      }
      if (arg == "-o") {
        output = args.value(arg);
      } else if (arg == "--keep") {
        options.keep = obdeect::stream::cli::number(args.value(arg), arg);
      } else if (arg == "--fov-radius") {
        options.fov_radius_deg = obdeect::stream::cli::number(args.value(arg), arg);
      } else if (arg == "--telescope-zenith") {
        options.telescope_zenith_deg = obdeect::stream::cli::number(args.value(arg), arg);
      } else if (arg == "--telescope-azimuth") {
        options.telescope_azimuth_deg = obdeect::stream::cli::number(args.value(arg), arg);
      } else if (arg == "--seed") {
        options.seed =
            static_cast<std::uint64_t>(obdeect::stream::cli::integer(args.value(arg), arg, 0));
      } else if (arg == "--max-photons") {
        options.max_photons = obdeect::stream::cli::number(args.value(arg), arg);
      } else if (arg.size() > 1 && arg[0] == '-') {
        throw obdeect::stream::cli::UsageError("unknown option " + arg);
      } else if (have_input) {
        throw obdeect::stream::cli::UsageError("only one input is accepted");
      } else {
        input = arg;
        have_input = true;
      }
    }
    obdeect::stream::reject_same_file(input, output);
    obdeect::stream::tool::Input in{input};
    obdeect::stream::tool::Output out{output};
    const double n = obdeect::stream::stream_to_unit_photons(in.stream(), out.stream(), options);
    out.finish();
    std::fprintf(stderr, "obdeect stream to-photons: %.0f photons\n", n);
    return 0;
  });
}
