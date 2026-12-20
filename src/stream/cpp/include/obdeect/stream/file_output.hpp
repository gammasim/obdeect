#pragma once

// Safe output files for conversions: the output is written to "<name>.part" and renamed to its
// final name only when the whole conversion succeeded, so a failed or interrupted conversion
// leaves neither a partial file under the final name nor a truncated old file. Standard library
// only.

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace obdeect::stream {

// Throws std::invalid_argument if `output` is the same file as `input`, also through hard links
// and symbolic links. "-" (standard input or output) and a file that does not exist yet are never
// the same file.
inline void reject_same_file(const std::string &input, const std::string &output) {
  if (input == "-" || output == "-") {
    return;
  }
  std::error_code error;
  if (std::filesystem::exists(input, error) && std::filesystem::exists(output, error) &&
      std::filesystem::equivalent(input, output, error)) {
    throw std::invalid_argument("input and output are the same file: " + output);
  }
}

// An output file that appears under its final name only after commit(). Destroyed without
// commit() (for example by an exception) it removes the partial file and keeps any existing
// output. An existing output that is not a regular file (for example /dev/null or a pipe) is
// written directly, and a symbolic link as output is followed (the link target is replaced).
class FileOutput {
public:
  explicit FileOutput(const std::string &name, std::size_t buffer_size = std::size_t{1} << 20)
      : name_{name}, buffer_(buffer_size) {
    namespace fs = std::filesystem;
    std::error_code error;
    const fs::path resolved = fs::canonical(name, error);
    const bool exists = !error;
    direct_ = exists && !fs::is_regular_file(resolved, error);
    final_ = exists ? resolved : fs::path{name};
    temporary_ = direct_ ? final_ : fs::path{final_.string() + ".part"};
    file_.rdbuf()->pubsetbuf(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    file_.open(temporary_, std::ios::binary);
    if (!file_) {
      throw std::runtime_error("cannot open " + name + " for writing");
    }
  }
  FileOutput(const FileOutput &) = delete;
  FileOutput &operator=(const FileOutput &) = delete;
  ~FileOutput() {
    if (!committed_ && !direct_) {
      file_.close();
      std::error_code error;
      std::filesystem::remove(temporary_, error);
    }
  }

  [[nodiscard]] std::ostream &stream() { return file_; }

  // Flushes, closes and moves the file to its final name. Throws std::runtime_error when any
  // write failed (the partial file is then removed by the destructor).
  void commit() {
    file_.close();
    if (!file_) {
      throw std::runtime_error("write error on " + name_);
    }
    if (!direct_) {
      std::error_code error;
      std::filesystem::rename(temporary_, final_, error);
      if (error) {
        throw std::runtime_error("cannot rename " + temporary_.string() + " to " + final_.string() +
                                 ": " + error.message());
      }
    }
    committed_ = true;
  }

private:
  std::string name_;
  std::vector<char> buffer_;
  std::filesystem::path final_;
  std::filesystem::path temporary_;
  std::ofstream file_;
  bool direct_{false};
  bool committed_{false};
};

} // namespace obdeect::stream
