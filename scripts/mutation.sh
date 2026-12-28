#!/bin/bash
set -euo pipefail
# Build an isolated dependency without installing anything system-wide.
target=${1:?Specify an empty working directory}
mkdir -p "$target"
target=$(realpath "$target")
git clone --no-checkout https://github.com/mutationpp/Mutationpp.git "$target/source"
git -C "$target/source" checkout --detach 40267651f7057609f8b1e9fb9de9b0764befc9a1
extra=()
if [ -n "${EIGEN_SOURCE:-}" ]; then
  extra+=("-DFETCHCONTENT_SOURCE_DIR_EIGEN3=$EIGEN_SOURCE")
fi
cmake -S "$target/source" -B "$target/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$target/install" "${extra[@]}"
cmake --build "$target/build" -j "${JOBS:-2}"
cmake --install "$target/build"
printf 'MPP_DATA_DIRECTORY=%s/source/data\nCMAKE_PREFIX_PATH=%s/install\n' "$target" "$target"
