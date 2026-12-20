#include "check.hpp"

#include "obdeect/stream/file_output.hpp"

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

using namespace obdeect::stream;
namespace fs = std::filesystem;

namespace {

std::string read_file(const fs::path &path) {
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

void write_file(const fs::path &path, const std::string &text) {
  std::ofstream out(path, std::ios::binary);
  out << text;
}

// The output appears under its name only after commit(); the partial file never does.
void commit_publishes_and_failure_leaves_nothing(const fs::path &dir) {
  const fs::path target = dir / "out.bin";
  {
    FileOutput output{target.string()};
    output.stream() << "partial";
    CHECK(!fs::exists(target));
  } // destroyed without commit
  CHECK(!fs::exists(target));
  CHECK(!fs::exists(target.string() + ".part"));

  {
    FileOutput output{target.string()};
    output.stream() << "complete";
    CHECK(!fs::exists(target));
    output.commit();
  }
  CHECK(read_file(target) == "complete");
  CHECK(!fs::exists(target.string() + ".part"));

  // A failed replacement keeps the earlier output.
  {
    FileOutput output{target.string()};
    output.stream() << "broken";
  }
  CHECK(read_file(target) == "complete");
}

// A symbolic link as output is followed: the link stays a link and its target is replaced.
void symbolic_link_output_is_followed(const fs::path &dir) {
  const fs::path target = dir / "target.bin";
  const fs::path link = dir / "link.bin";
  write_file(target, "old");
  fs::create_symlink(target, link);
  {
    FileOutput output{link.string()};
    output.stream() << "new";
    output.commit();
  }
  CHECK(fs::is_symlink(link));
  CHECK(read_file(target) == "new");
}

// An existing output that is not a regular file (here /dev/null) is written directly.
void special_file_is_written_directly() {
  if (!fs::exists("/dev/null")) {
    return;
  }
  {
    FileOutput output{"/dev/null"};
    output.stream() << "discarded";
    output.commit();
  }
  CHECK(fs::exists("/dev/null") && !fs::is_regular_file("/dev/null"));
  CHECK(!fs::exists("/dev/null.part"));
}

void same_file_is_rejected(const fs::path &dir) {
  const fs::path input = dir / "in.bin";
  const fs::path hard = dir / "hard.bin";
  const fs::path soft = dir / "soft.bin";
  write_file(input, "data");
  fs::create_hard_link(input, hard);
  fs::create_symlink(input, soft);
  const std::string in = input.string();
  for (const fs::path &alias : {input, hard, soft, dir / "." / "in.bin"}) {
    CHECK(throws_with<std::invalid_argument>([&] { reject_same_file(in, alias.string()); },
                                             "same file"));
  }
  reject_same_file(in, (dir / "other.bin").string()); // a different file: no exception
  reject_same_file("-", in);
  reject_same_file(in, "-");
  reject_same_file((dir / "missing.bin").string(), (dir / "other.bin").string());
  CHECK(read_file(input) == "data");
}

} // namespace

int main() {
  return run_checks([] {
    const fs::path dir = fs::temp_directory_path() / "obdeect_file_output_test";
    fs::remove_all(dir);
    fs::create_directories(dir);
    commit_publishes_and_failure_leaves_nothing(dir);
    symbolic_link_output_is_followed(dir);
    special_file_is_written_directly();
    same_file_is_rejected(dir);
    fs::remove_all(dir);
  });
}
