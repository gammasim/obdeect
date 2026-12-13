#include "check.hpp"

#include "obdeect/stream/json.hpp"

#include <stdexcept>
#include <string>

using namespace obdeect::stream::json;

int main() {
  return run_checks([] {
    // Numbers keep whether the literal was an integer (no fraction or exponent).
    const Value integers = Parser::parse(R"([0, -7, 40, 1e3, 40.0, 4E1, -0.5])");
    const auto &items = std::get<Value::Array>(integers.data);
    CHECK(items.size() == 7);
    CHECK(items[0].integer_literal && std::get<double>(items[0].data) == 0.0);
    CHECK(items[1].integer_literal && std::get<double>(items[1].data) == -7.0);
    CHECK(items[2].integer_literal && std::get<double>(items[2].data) == 40.0);
    CHECK(!items[3].integer_literal && std::get<double>(items[3].data) == 1000.0);
    CHECK(!items[4].integer_literal && std::get<double>(items[4].data) == 40.0);
    CHECK(!items[5].integer_literal && std::get<double>(items[5].data) == 40.0);
    CHECK(!items[6].integer_literal && std::get<double>(items[6].data) == -0.5);

    // Non-numbers are not integer literals.
    CHECK(!Parser::parse("true").integer_literal);
    CHECK(!Parser::parse("\"3\"").integer_literal);

    // Syntax and range errors are still reported.
    bool failed = false;
    try {
      (void)Parser::parse("[1.]");
    } catch (const std::runtime_error &) {
      failed = true;
    }
    CHECK(failed);
  });
}
