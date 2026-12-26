#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p runs
find src cases tests scripts python .github -type f ! -path '*/__pycache__/*' -print0 | sort -z | xargs -0 sha256sum > reports/source.sha256
sha256sum CMakeLists.txt CMakePresets.json dependencies.yaml >>reports/source.sha256
tar --exclude='__pycache__' --exclude='.pytest_cache' -czf runs/hyperflow-source.tar.gz .github .gitignore CMakeLists.txt CMakePresets.json README.md PROGRESS.md STATUS.md dependencies.yaml tasks.json cases docs python references reports scripts src tests
