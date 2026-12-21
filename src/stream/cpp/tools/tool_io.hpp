#pragma once

// Input and output of the stream tools. "-" is standard input or output (buffered); any other name
// is a file. Output is finished with finish(), which flushes and reports every write error,
// including those of the final flush and of close (a deferred error must not end with exit status
// 0). Standard output is also checked with fflush and ferror.

#include "obdeect/stream/file_output.hpp"
#include "obdeect/stream/stdin_buffer.hpp"

#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace obdeect::stream::tool {

inline constexpr std::size_t io_buffer_size = std::size_t{1} << 20;

// The one standard input of the process. Read errors throw (the stream sets its exceptions mask,
// so they are not taken for the end of the input). Its buffer is kept between uses, so a tool
// that reads "-" twice does not lose the bytes buffered by the first read.
inline std::istream &standard_input() {
  static StdinBuffer buffer;
  static std::istream stream{&buffer};
  stream.exceptions(std::ios::badbit);
  return stream;
}

// Input from a file, or from standard input for "-".
class Input {
public:
  explicit Input(const std::string &name) {
    if (name == "-") {
      in_ = &standard_input();
      return;
    }
    buffer_.resize(io_buffer_size);
    file_.rdbuf()->pubsetbuf(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    file_.open(name, std::ios::binary);
    if (!file_) {
      throw std::runtime_error("cannot open " + name);
    }
    file_.exceptions(std::ios::badbit);
    in_ = &file_;
  }

  [[nodiscard]] std::istream &stream() { return *in_; }

private:
  std::vector<char> buffer_;
  std::ifstream file_;
  std::istream *in_{nullptr};
};

// Output to a file, or to standard output for "-". Create it, write to stream(), then finish().
// A file appears under its name only when finish() succeeds (see FileOutput).
class Output {
public:
  explicit Output(const std::string &name) {
    if (name == "-") {
      buffer_.resize(io_buffer_size);
      std::cout.rdbuf()->pubsetbuf(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
      out_ = &std::cout;
      return;
    }
    file_.emplace(name, io_buffer_size);
    out_ = &file_->stream();
  }

  [[nodiscard]] std::ostream &stream() { return *out_; }

  // Flushes and closes the output. Throws std::runtime_error when any write failed.
  void finish() {
    if (!file_) {
      std::cout.flush();
      if (std::fflush(stdout) != 0 || std::ferror(stdout) != 0 || !std::cout) {
        throw std::runtime_error("write error on standard output");
      }
      return;
    }
    file_->commit();
  }

private:
  std::vector<char> buffer_;
  std::optional<FileOutput> file_;
  std::ostream *out_{nullptr};
};

} // namespace obdeect::stream::tool
