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

    const auto rejects = [](const std::string &text, std::string_view fragment) {
      return throws_with<std::runtime_error>([&] { (void)Parser::parse(text); }, fragment);
    };
    const auto string_of = [](const std::string &literal) {
      return std::get<std::string>(Parser::parse("\"" + literal + "\"").data);
    };

    // Nesting: max_depth levels are accepted, one more is rejected (arrays and objects).
    const std::string open_array(max_depth, '['), close_array(max_depth, ']');
    CHECK(rejects(open_array + "[0]" + close_array, "nesting too deep"));
    (void)Parser::parse(open_array + "0" + close_array);
    std::string open_object, close_object;
    for (int i = 0; i < max_depth; ++i) {
      open_object += "{\"a\":";
      close_object += "}";
    }
    (void)Parser::parse(open_object + "0" + close_object);
    CHECK(rejects(open_object + "{\"a\":0}" + close_object, "nesting too deep"));
    // Far beyond the limit still fails cleanly (no unbounded recursion).
    CHECK(rejects(std::string(10000, '[') + std::string(10000, ']'), "nesting too deep"));

    // UTF-8 encoding at the edges of each length (1, 2, 3 and 4 bytes).
    CHECK(string_of("\\u007f") == "\x7f");
    CHECK(string_of("\\u0080") == "\xc2\x80");
    CHECK(string_of("\\u07ff") == "\xdf\xbf");
    CHECK(string_of("\\u0800") == "\xe0\xa0\x80");
    CHECK(string_of("\\uffff") == "\xef\xbf\xbf");
    // The code points next to the surrogate range are ordinary characters.
    CHECK(string_of("\\ud7ff") == "\xed\x9f\xbf");
    CHECK(string_of("\\ue000") == "\xee\x80\x80");
    // Surrogate pairs: first, last and a known middle code point (U+1F600).
    CHECK(string_of("\\ud800\\udc00") == "\xf0\x90\x80\x80");
    CHECK(string_of("\\udbff\\udfff") == "\xf4\x8f\xbf\xbf");
    CHECK(string_of("\\ud83d\\ude00") == "\xf0\x9f\x98\x80");
    CHECK(string_of("\\ud800\\udfff") == "\xf0\x90\x8f\xbf");

    // Lone or mismatched surrogates are rejected at both ends of both ranges.
    for (const char *lone : {"\\ud800", "\\udbff", "\\udc00", "\\udfff"})
      CHECK(rejects(std::string("\"") + lone + "\"", "unpaired surrogate"));
    for (const char *low : {"\\ud7ff", "\\ud800", "\\udbff", "\\ue000"})
      CHECK(rejects(std::string("\"\\ud800") + low + "\"", "unpaired surrogate"));
    CHECK(rejects("\"\\ud800x\"", "unpaired surrogate"));

    // \u escapes need exactly four hex digits.
    CHECK(rejects("\"\\u004", "truncated"));
    CHECK(rejects("\"\\u0041", "unterminated string"));
    CHECK(rejects("\"\\u00g1\"", "invalid \\u escape"));
    CHECK(string_of("\\u0041") == "A");

    // Simple escapes, one by one, and the characters that must be rejected.
    CHECK(string_of("\\\"\\\\\\/") == "\"\\/");
    CHECK(string_of("\\b\\f\\n\\r\\t") == "\b\f\n\r\t");
    CHECK(rejects("\"\\x\"", "unsupported escape sequence"));
    CHECK(rejects("\"\\", "unterminated string"));
    CHECK(rejects("\"abc", "unterminated string"));
    CHECK(rejects(std::string("\"a") + '\x1f' + "\"", "control character"));
    CHECK(string_of("a b") == "a b"); // 0x20 is the first character allowed unescaped

    // Integer literals longer than 15 digits keep their text; the sign does not count.
    CHECK(Parser::parse("123456789012345").integer_text.empty());
    CHECK(Parser::parse("-123456789012345").integer_text.empty());
    CHECK(Parser::parse("1234567890123456").integer_text == "1234567890123456");
    CHECK(Parser::parse("-1234567890123456").integer_text == "-1234567890123456");
    CHECK(Parser::parse("1234567890123456.0").integer_text.empty());
  });
}
