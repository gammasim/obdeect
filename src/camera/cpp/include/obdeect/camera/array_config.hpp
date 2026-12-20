#pragma once

// Array configuration of `obdeect camera run --array-config` (docs/camera/model.md, array
// configuration; schema obdeect.camera.array_trigger, major 0). The C++ counterpart of _ArrayConfig
// and load_array_config in python/obdeect/camera/cli.py: the same key and value checks and
// messages. The file is read with the shared JSON reader (obdeect/stream/json.hpp). Errors are
// std::invalid_argument (a file that cannot be opened is std::runtime_error).
//
// Integers: a telescope id, group member or multiplicity must be an integer from 0 to 2^32 - 1
// (Python accepts any integer here and the decision rejects it later; the message differs).

#include "obdeect/camera/array_trigger.hpp"
#include "obdeect/camera/model_json.hpp"
#include "obdeect/stream/json.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace obdeect::camera {

// The array configuration of one run. `decide` is the array of the decision (its pointing is set
// per run), `delays` the fixed telescope delays (ns, by id), `pointing` the telescope pointing
// (zenith, azimuth [rad]) given by the file, if any.
struct ArrayConfig {
  ArrayTriggerConfig decide;
  std::map<std::uint32_t, double> delays;
  std::optional<std::array<double, 2>> pointing;
};

namespace array_config_detail {

namespace json = obdeect::stream::json;
using Kind = json::Value::Kind;
using Keys = std::initializer_list<std::string_view>;

inline constexpr std::string_view schema_name = "obdeect.camera.array_trigger";
inline constexpr std::string_view schema_major = "0";
inline const Keys array_keys{"schema",          "schema_version",  "name",
                             "provenance",      "telescopes",      "groups",
                             "wavefront_speed", "pointing_zenith", "pointing_azimuth"};
inline const Keys telescope_keys{"telescope", "name", "x", "y", "z", "delay"};
inline const Keys group_keys{"telescopes", "multiplicity", "window", "hard_stereo",
                             "min_separation"};

[[noreturn]] inline void fail(const std::string &what) { throw std::invalid_argument(what); }

// Python list repr of strings: ['a', 'b'].
inline std::string string_list(const std::set<std::string> &names) {
  std::string out = "[";
  for (const std::string &name : names) {
    out += out.size() > 1 ? ", " : "";
    out += json_model::py_string_repr(name);
  }
  return out + "]";
}

// Python _keys_check: no key outside `allowed`.
inline void keys_check(const json::Value &section, Keys allowed, const std::string &where) {
  std::set<std::string> unknown;
  const auto &object = std::get<json::Value::Object>(section.data);
  for (const std::string &name : object.names) {
    bool known = false;
    for (const std::string_view key : allowed) {
      known = known || key == name;
    }
    if (!known) {
      unknown.insert(name);
    }
  }
  if (!unknown.empty()) {
    fail(where + " has unknown keys " + string_list(unknown));
  }
}

// Python _number_of for a value under `where` (a key name for the messages).
inline double number_value(const json::Value &value, const std::string &key,
                           const std::string &where) {
  if (value.kind() != Kind::number) {
    fail(where + ": '" + key + "' must be a number, not " + json_model::py_repr(value));
  }
  return std::get<double>(value.data);
}

// Python _number_of: the key must be present (the default is applied by the caller).
inline double number_of(const json::Value &section, const std::string &key,
                        const std::string &where) {
  const json::Value *value = section.find(key);
  if (value == nullptr) {
    fail(where + " lacks '" + key + "'");
  }
  return number_value(*value, key, where);
}

// Python _integer_of for an id or a count: an integer from 0 to 2^32 - 1.
inline std::uint32_t integer_value(const json::Value &value, const std::string &key,
                                   const std::string &where) {
  const double number = number_value(value, key, where);
  if (!std::isfinite(number) || std::trunc(number) != number) {
    fail(where + ": '" + key + "' must be an integer, not " + json_model::py_number(number));
  }
  if (number < 0.0 || number > 4294967295.0) {
    fail(where + ": '" + key + "' must be an integer from 0 to 4294967295, not " +
         json_model::py_number(number));
  }
  return static_cast<std::uint32_t>(number);
}

inline std::uint32_t integer_of(const json::Value &section, const std::string &key,
                                const std::string &where) {
  const json::Value *value = section.find(key);
  if (value == nullptr) {
    fail(where + " lacks '" + key + "'");
  }
  return integer_value(*value, key, where);
}

// Python _entries_of: a non-empty list of objects with the allowed keys only.
inline const json::Value::Array &entries_of(const json::Value &document, std::string_view key,
                                            Keys allowed, const std::string &where) {
  const std::string name(key);
  const json::Value *list = document.find(key);
  if (list == nullptr || list->kind() != Kind::array ||
      std::get<json::Value::Array>(list->data).empty()) {
    fail(where + ": '" + name + "' must be a non-empty list");
  }
  const auto &items = std::get<json::Value::Array>(list->data);
  for (std::size_t index = 0; index < items.size(); ++index) {
    const std::string item = where + ": " + name + "[" + std::to_string(index) + "]";
    if (items[index].kind() != Kind::object) {
      fail(item + " must be an object");
    }
    keys_check(items[index], allowed, item);
  }
  return items;
}

// Python _group_of.
inline CoincidenceGroup group_of(const json::Value &entry, const std::string &where) {
  const json::Value *members = entry.find("telescopes");
  if (members == nullptr || members->kind() != Kind::array ||
      std::get<json::Value::Array>(members->data).empty()) {
    fail(where + ": 'telescopes' must be a non-empty list of ids");
  }
  bool hard = false;
  if (const json::Value *flag = entry.find("hard_stereo"); flag != nullptr) {
    if (flag->kind() != Kind::boolean) {
      fail(where + ": 'hard_stereo' must be true or false");
    }
    hard = std::get<bool>(flag->data);
  }
  CoincidenceGroup group;
  for (const json::Value &member : std::get<json::Value::Array>(members->data)) {
    group.telescopes.push_back(integer_value(member, "t", where));
  }
  group.multiplicity = integer_of(entry, "multiplicity", where);
  group.window = number_of(entry, "window", where);
  group.hard_stereo = hard;
  group.min_separation = 0.0;
  if (entry.find("min_separation") != nullptr) {
    group.min_separation = number_of(entry, "min_separation", where);
  }
  return group;
}

// Python: the major of schema_version (str(value), "" when absent) must be 0.
inline void check_version(const json::Value &document, const std::string &where) {
  const json::Value *value = document.find("schema_version");
  const std::string version = value == nullptr ? std::string() : json_model::py_str(*value);
  const std::string major = version.substr(0, version.find('.'));
  if (major != schema_major) {
    fail(where + ": unsupported schema_version '" + version + "' (major 0 is read)");
  }
}

} // namespace array_config_detail

// Parses an array configuration (`where` names it in the messages, as the path in Python).
inline ArrayConfig parse_array_config(std::string_view text, const std::string &where) {
  namespace detail = array_config_detail;
  json::Value document;
  try {
    document = json::Parser::parse(text);
  } catch (const std::runtime_error &error) {
    detail::fail(where + ": not valid JSON (" + error.what() + ")");
  }
  if (document.kind() != detail::Kind::object) {
    detail::fail(where + ": the array configuration must be a JSON object");
  }
  detail::keys_check(document, detail::array_keys, where);
  const json::Value *schema = document.find("schema");
  if (schema == nullptr || schema->kind() != detail::Kind::string ||
      std::get<std::string>(schema->data) != detail::schema_name) {
    detail::fail(where + ": schema must be '" + std::string(detail::schema_name) + "'");
  }
  detail::check_version(document, where);

  ArrayConfig config;
  for (const json::Value &entry :
       detail::entries_of(document, "telescopes", detail::telescope_keys, where)) {
    // Python reads the entries one by one: the id, the position, then the delay.
    const std::size_t index = config.decide.telescopes.size();
    const std::string item = where + ": telescopes[" + std::to_string(index) + "]";
    ArrayTelescope telescope;
    telescope.telescope = detail::integer_of(entry, "telescope", item);
    telescope.x = detail::number_of(entry, "x", item);
    telescope.y = detail::number_of(entry, "y", item);
    telescope.z = detail::number_of(entry, "z", item);
    double delay = 0.0;
    if (entry.find("delay") != nullptr) {
      delay = detail::number_of(entry, "delay", item);
    }
    config.delays[telescope.telescope] = delay;
    config.decide.telescopes.push_back(telescope);
  }
  for (const json::Value &entry :
       detail::entries_of(document, "groups", detail::group_keys, where)) {
    const std::size_t index = config.decide.groups.size();
    config.decide.groups.push_back(
        detail::group_of(entry, where + ": groups[" + std::to_string(index) + "]"));
  }
  if (document.find("wavefront_speed") != nullptr) {
    config.decide.wavefront_speed = detail::number_of(document, "wavefront_speed", where);
  }
  const bool has_zenith = document.find("pointing_zenith") != nullptr;
  const bool has_azimuth = document.find("pointing_azimuth") != nullptr;
  if (has_zenith != has_azimuth) {
    detail::fail(where + ": pointing_zenith and pointing_azimuth must be given together");
  }
  if (has_zenith) {
    config.pointing = std::array<double, 2>{detail::number_of(document, "pointing_zenith", where),
                                            detail::number_of(document, "pointing_azimuth", where)};
  }
  return config;
}

// Reads and validates an array configuration file (Python load_array_config).
inline ArrayConfig load_array_config(const std::string &path) {
  std::ifstream file(path, std::ios::binary);
  if (!file) {
    throw std::runtime_error("cannot open array configuration: " + path);
  }
  const std::string text((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
  return parse_array_config(text, path);
}

} // namespace obdeect::camera
