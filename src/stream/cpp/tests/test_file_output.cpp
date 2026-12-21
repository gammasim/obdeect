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

// Partial files ("*.part") in `dir`.
int partial_files(const fs::path &dir) {
  int count = 0;
  for (const auto &entry : fs::directory_iterator(dir)) {
    count += entry.path().extension() == ".part" ? 1 : 0;
  }
  return count;
}

// The output appears under its name only after commit(); the partial file never does.
void commit_publishes_and_failure_leaves_nothing(const fs::path &dir) {
  const fs::path target = dir / "out.bin";
  {
    FileOutput output{target.string()};
    output.stream() << "partial";
    CHECK(!fs::exists(target));
    CHECK(partial_files(dir) == 1);
  } // destroyed without commit
  CHECK(!fs::exists(target));
  CHECK(partial_files(dir) == 0);

  {
    FileOutput output{target.string()};
    output.stream() << "complete";
    CHECK(!fs::exists(target));
    output.commit();
  }
  CHECK(read_file(target) == "complete");
  CHECK(partial_files(dir) == 0);

  // Output larger than the buffer goes through the direct write path.
  const std::string large(3000, 'x');
  {
    FileOutput output{target.string(), 1024};
    output.stream() << "a" << large << "b";
    output.stream().write(large.data(), static_cast<std::streamsize>(large.size()));
    output.commit();
  }
  CHECK(read_file(target) == "a" + large + "b" + large);
  {
    FileOutput output{target.string()};
    output.stream() << "complete";
    output.commit();
  }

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

// The partial file is created exclusively under a fresh name: a symbolic link planted under the
// old predictable name "<name>.part" (or any other existing file) is not written through.
void planted_partial_link_is_not_followed(const fs::path &dir) {
  const fs::path target = dir / "planted.bin";
  const fs::path victim = dir / "victim.bin";
  const fs::path planted = dir / "planted.bin.part";
  write_file(victim, "victim");
  fs::create_symlink(victim, planted);
  {
    FileOutput output{target.string()};
    output.stream() << "output";
    output.commit();
  }
  CHECK(read_file(target) == "output");
  CHECK(read_file(victim) == "victim");
  CHECK(fs::is_symlink(planted));
  fs::remove(planted);
  CHECK(partial_files(dir) == 0);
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
    planted_partial_link_is_not_followed(dir);
    special_file_is_written_directly();
    same_file_is_rejected(dir);
    fs::remove_all(dir);
  });
}
