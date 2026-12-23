#pragma once

// Safe output files for conversions: the output is written to "<name>.<random>.part" and renamed to
// its final name only when the whole conversion succeeded, so a failed or interrupted conversion
// leaves neither a partial file under the final name nor a truncated old file. Standard library
// only.

#include <algorithm>
#include <cerrno>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <ostream>
#include <random>
#include <stdexcept>
#include <streambuf>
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

namespace detail {

// An output buffer over a C FILE. The staging file is created with fopen mode "x" (C11, O_EXCL),
// which std::ofstream cannot do before C++23: it fails on any existing directory entry, a symbolic
// link included, so a prepared link cannot redirect the output. The FILE is then written to
// directly and never reopened by name.
class FileBuffer : public std::streambuf {
public:
  explicit FileBuffer(std::size_t buffer_size) : buffer_(buffer_size == 0 ? 1 : buffer_size) {
    setp(buffer_.data(), buffer_.data() + buffer_.size());
  }
  FileBuffer(const FileBuffer &) = delete;
  FileBuffer &operator=(const FileBuffer &) = delete;
  ~FileBuffer() override { (void)close(); }

  // Opens `path` for writing; with `exclusive` only if no entry of that name exists. Returns
  // false (errno set by fopen) when it cannot.
  bool open(const std::filesystem::path &path, bool exclusive) {
    file_ = std::fopen(path.string().c_str(), exclusive ? "wbx" : "wb");
    if (file_ != nullptr) {
      std::setvbuf(file_, nullptr, _IONBF, 0); // this class buffers
    }
    return file_ != nullptr;
  }
  // Flushes and closes; false if any write, the flush or the close failed.
  bool close() {
    if (file_ == nullptr) {
      return ok_;
    }
    ok_ = flush() && ok_;
    ok_ = std::fclose(file_) == 0 && ok_;
    file_ = nullptr;
    return ok_;
  }

protected:
  int_type overflow(int_type ch) override {
    if (!flush()) {
      return traits_type::eof();
    }
    if (!traits_type::eq_int_type(ch, traits_type::eof())) {
      *pptr() = traits_type::to_char_type(ch);
      pbump(1);
    }
    return traits_type::not_eof(ch);
  }
  std::streamsize xsputn(const char *data, std::streamsize count) override {
    if (count > epptr() - pptr()) {
      if (!flush()) {
        return 0;
      }
      if (count >= static_cast<std::streamsize>(buffer_.size())) {
        return write(data, count) ? count : 0;
      }
    }
    std::copy_n(data, count, pptr());
    pbump(static_cast<int>(count));
    return count;
  }
  int sync() override { return flush() ? 0 : -1; }

private:
  bool write(const char *data, std::streamsize count) {
    if (file_ == nullptr || std::fwrite(data, 1, static_cast<std::size_t>(count), file_) !=
                                static_cast<std::size_t>(count)) {
      ok_ = false;
    }
    return ok_;
  }
  bool flush() {
    const std::streamsize count = pptr() - pbase();
    setp(buffer_.data(), buffer_.data() + buffer_.size());
    return count == 0 ? ok_ : write(buffer_.data(), count);
  }

  std::vector<char> buffer_;
  std::FILE *file_{nullptr};
  bool ok_{true};
};

} // namespace detail

// An output file that appears under its final name only after commit(). Destroyed without
// commit() (for example by an exception) it removes the partial file and keeps any existing
// output. An existing output that is not a regular file (for example /dev/null or a pipe) is
// written directly, and a symbolic link as output is followed (the link target is replaced).
// The partial file is "<name>.<random>.part" in the directory of the output, created exclusively
// (see detail::FileBuffer), so neither a stale nor a planted file of that name is written to.
class FileOutput {
public:
  explicit FileOutput(const std::string &name, std::size_t buffer_size = std::size_t{1} << 20)
      : name_{name}, buffer_{buffer_size}, file_{&buffer_} {
    namespace fs = std::filesystem;
    std::error_code error;
    const fs::path resolved = fs::canonical(name, error);
    const bool exists = !error;
    direct_ = exists && !fs::is_regular_file(resolved, error);
    final_ = exists ? resolved : fs::path{name};
    if (direct_) {
      temporary_ = final_;
      if (!buffer_.open(temporary_, false)) {
        throw std::runtime_error("cannot open " + name + " for writing");
      }
      return;
    }
    // A random suffix only names the partial file; it never enters the output.
    std::random_device random;
    for (int attempt = 0; attempt < 16; ++attempt) {
      char suffix[17];
      std::snprintf(suffix, sizeof suffix, "%08x%08x", random(), random());
      temporary_ = fs::path{final_.string() + "." + suffix + ".part"};
      errno = 0;
      if (buffer_.open(temporary_, true)) {
        return;
      }
      if (errno != EEXIST) {
        break;
      }
    }
    temporary_.clear();
    throw std::runtime_error("cannot create a partial file for " + name);
  }
  FileOutput(const FileOutput &) = delete;
  FileOutput &operator=(const FileOutput &) = delete;
  ~FileOutput() {
    if (!committed_ && !direct_ && !temporary_.empty()) {
      (void)buffer_.close();
      std::error_code error;
      std::filesystem::remove(temporary_, error);
    }
  }

  [[nodiscard]] std::ostream &stream() { return file_; }

  // Flushes, closes and moves the file to its final name. Throws std::runtime_error when any
  // write failed (the partial file is then removed by the destructor).
  void commit() {
    if (!buffer_.close() || !file_) {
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
  detail::FileBuffer buffer_;
  std::ostream file_;
  std::filesystem::path final_;
  std::filesystem::path temporary_;
  bool direct_{false};
  bool committed_{false};
};

} // namespace obdeect::stream
