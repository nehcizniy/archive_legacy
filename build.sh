#!/usr/bin/env bash
set -euo pipefail
legacy_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$legacy_dir"
mkdir -p install/lib
./root-env.sh -l -b -q build.C 2>&1 | tee "${LEGACY_BUILD_LOG:-build.log}"
