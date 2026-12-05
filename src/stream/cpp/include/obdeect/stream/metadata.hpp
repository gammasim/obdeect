#pragma once

// Typed access to the metadata of a photon record (Metadata, photons.hpp). Format-neutral: used by
// the CORSIKA, sim_telarray and GrISU adapters. Header-only, standard library only.
//
// The accessors throw std::runtime_error when a key is missing or has the wrong type. The optional
// `needed_for` text names the use of the value in that message (e.g. "needed to synthesise the
// CORSIKA run header"); it is appended to the message as written.

#include "obdeect/stream/photons.hpp"

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

namespace obdeect::stream {

namespace metadata_detail {

inline std::string missing_message(const std::string &key, const char *needed_for) {
  std::string message = "record lacks metadata key " + key;
  if (needed_for != nullptr) {
    message += ", ";
    message += needed_for;
  }
  return message;
}

inline std::string wrong_type_message(const std::string &key, const char *type,
                                      const char *needed_for) {
  std::string message = "metadata key " + key + " is not " + type;
  if (needed_for != nullptr) {
    message += ", ";
    message += needed_for;
  }
  return message;
}

} // namespace metadata_detail

// Rounds a value read from a file to the nearest integer. std::llround is undefined for NaN,
// infinities and values outside the 64-bit range, so those throw std::runtime_error naming `what`.
inline std::int64_t round_to_int(double value, const char *what) {
  constexpr double limit = 9.0e18; // below 2^63; NaN fails the comparison as well
  if (!(std::abs(value) < limit)) {
    throw std::runtime_error(std::string(what) + " is not a finite integer in range");
  }
  return static_cast<std::int64_t>(std::llround(value));
}

// Integer metadata value. Throws when the key is absent or not an int.
[[nodiscard]] inline std::int64_t metadata_int(const Metadata &metadata, const std::string &key,
                                               const char *needed_for = nullptr) {
  const auto it = metadata.find(key);
  if (it == metadata.end()) {
    throw std::runtime_error(metadata_detail::missing_message(key, needed_for));
  }
  const auto *value = std::get_if<std::int64_t>(&it->second);
  if (value == nullptr) {
    throw std::runtime_error(metadata_detail::wrong_type_message(key, "an int", needed_for));
  }
  return *value;
}

// Numeric metadata value (int or double) as a double. Throws when the key is absent or not a
// number.
[[nodiscard]] inline double metadata_number(const Metadata &metadata, const std::string &key,
                                            const char *needed_for = nullptr) {
  const auto it = metadata.find(key);
  if (it == metadata.end()) {
    throw std::runtime_error(metadata_detail::missing_message(key, needed_for));
  }
  if (const auto *real = std::get_if<double>(&it->second)) {
    return *real;
  }
  if (const auto *integer = std::get_if<std::int64_t>(&it->second)) {
    return static_cast<double>(*integer);
  }
  throw std::runtime_error(metadata_detail::wrong_type_message(key, "a number", needed_for));
}

// Float-array metadata value by reference, or nullptr when the key is absent or not an array.
[[nodiscard]] inline const std::vector<double> *find_array(const Metadata &metadata,
                                                           const std::string &key) {
  const auto it = metadata.find(key);
  return it == metadata.end() ? nullptr : std::get_if<std::vector<double>>(&it->second);
}

// Float-array metadata value by reference. Throws when the key is absent or not an array.
[[nodiscard]] inline const std::vector<double> &
array_field(const Metadata &metadata, const std::string &key, const char *needed_for = nullptr) {
  const auto it = metadata.find(key);
  if (it == metadata.end()) {
    throw std::runtime_error(metadata_detail::missing_message(key, needed_for));
  }
  const auto *values = std::get_if<std::vector<double>>(&it->second);
  if (values == nullptr) {
    throw std::runtime_error(metadata_detail::wrong_type_message(key, "a float array", needed_for));
  }
  return *values;
}

} // namespace obdeect::stream
