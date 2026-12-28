#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p runs
find apps cmake src cases tests scripts python .github -type f ! -path '*/results/*' ! -path '*/__pycache__/*' -print0 | sort -z | xargs -0 sha256sum > runs/source.sha256
sha256sum CMakeLists.txt CMakePresets.json dependencies.yaml >>runs/source.sha256
tar --exclude='__pycache__' --exclude='.pytest_cache' -czf runs/hyperflow-source.tar.gz .github .gitignore AGENTS.md CMakeLists.txt CMakePresets.json README.md PROGRESS.md STATUS.md dependencies.yaml tasks.json cases docs python references scripts apps cmake src tests -C runs source.sha256
