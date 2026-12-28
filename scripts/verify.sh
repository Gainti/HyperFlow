#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
preset=${1:-release}
shift || :
cmake --preset "$preset" "$@"
cmake --build "build-$preset" -j "${JOBS:-2}"
ctest --test-dir "build-$preset" --output-on-failure
