#!/usr/bin/env bash
# Keep separate pytest processes for components with identically named modules.
set -eu
export OBDEECT_REQUIRE_TOOLS=1
logs=$(mktemp -d)
trap 'rm -rf "$logs"' EXIT
components=(stream propagation ray_tracing sources shower camera)
pids=()
for component in "${components[@]}"; do
    pytest "src/$component/python/tests" --durations=5 -o "cache_dir=$logs/$component" >"$logs/$component.log" 2>&1 &
    pids+=("$!")
done

status=0
for i in "${!components[@]}"; do
    wait "${pids[$i]}" || status=1
    echo "::group::${components[$i]}"
    cat "$logs/${components[$i]}.log"
    echo "::endgroup::"
done
exit "$status"
