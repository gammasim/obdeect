#pragma once

// The JSON reader is shared with the other components: it lives in the stream component.
#include "obdeect/stream/json.hpp"

namespace obdeect::ray_tracing {
namespace json = ::obdeect::stream::json;
} // namespace obdeect::ray_tracing
