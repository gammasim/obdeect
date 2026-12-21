#!/usr/bin/env bash
# The two longest propagation tests each use all runner cores to build tables.
set -eu
build=$1
component=$2
test_name=${3:-}
if [[ -n "$test_name" ]]; then
    cmake --build "$build" --parallel --target "obdeect_${component}_test_$test_name"
    ctest --test-dir "$build" --output-on-failure --no-tests=error -R "^${component}_${test_name}$"
    exit
fi

# Keep the default build intact so it also checks tools and non-test targets.
cmake --build "$build" --parallel
ctest --test-dir "$build" --output-on-failure --parallel 4 -LE slow
if [[ "$component" == propagation ]]; then
    ctest --test-dir "$build" --output-on-failure --parallel 4 -L slow -E '^propagation_(curvature_modes|dispersion)$'
else
    ctest --test-dir "$build" --output-on-failure --parallel 4 -L slow
fi
