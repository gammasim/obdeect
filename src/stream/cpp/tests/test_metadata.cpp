#include "check.hpp"

#include "obdeect/stream/metadata.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace obdeect::stream;

int main() {
  return run_checks([] {
    Metadata metadata;
    metadata["as_int"] = std::int64_t{7};
    metadata["as_double"] = 2.5;
    metadata["as_string"] = std::string("text");
    metadata["as_array"] = std::vector<double>{1.0, 2.0};

    // Numbers: int and double both read as double; missing and wrong types throw.
    CHECK(metadata_number(metadata, "as_int") == 7.0);
    CHECK(metadata_number(metadata, "as_double") == 2.5);
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(metadata_number(metadata, "missing")); },
        "record lacks metadata key missing"));
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(metadata_number(metadata, "as_string")); }, "is not a number"));
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(metadata_number(metadata, "missing", "needed to test")); },
        "record lacks metadata key missing, needed to test"));

    // Integers: a double is not an int.
    CHECK(metadata_int(metadata, "as_int") == 7);
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(metadata_int(metadata, "as_double")); }, "is not an int"));
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(metadata_int(metadata, "missing")); },
        "record lacks metadata key"));

    // Arrays: find_array returns nullptr when absent or not an array; array_field throws.
    CHECK(find_array(metadata, "as_array") != nullptr);
    CHECK(find_array(metadata, "as_array")->size() == 2);
    CHECK(find_array(metadata, "missing") == nullptr);
    CHECK(find_array(metadata, "as_double") == nullptr);
    CHECK(array_field(metadata, "as_array")[1] == 2.0);
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(array_field(metadata, "as_double")); }, "is not a float array"));
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(array_field(metadata, "missing", "needed to test")); },
        "record lacks metadata key missing, needed to test"));

    // round_to_int rejects values that have no 64-bit integer.
    CHECK(round_to_int(2.4, "x") == 2);
    CHECK(round_to_int(-2.6, "x") == -3);
    CHECK(throws_with<std::runtime_error>(
        [&] { static_cast<void>(round_to_int(std::numeric_limits<double>::quiet_NaN(), "value")); },
        "value is not a finite integer in range"));
    CHECK(throws_with<std::runtime_error>([&] { static_cast<void>(round_to_int(1e19, "value")); },
                                          "not a finite integer in range"));
  });
}
