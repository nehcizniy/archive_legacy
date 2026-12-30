#!/usr/bin/env bash
set -euo pipefail
legacy_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if [[ $# -lt 1 || $# -gt 4 ]]; then
  echo "Usage: $0 SCENARIO [ACCEPTED_EVENTS=1000] [SEED=193001] [OUTPUT.root]" >&2
  echo "Scenarios: AuAu_7GeV AuAu_15GeV AuAu_19GeV AuAu_27GeV AuAu_39GeV AuAu_62GeV CuCu_062GeV CuCu_200GeV" >&2
  exit 2
fi
case "$1" in
  AuAu_7GeV|AuAu_15GeV|AuAu_19GeV|AuAu_27GeV|AuAu_39GeV|AuAu_62GeV|CuCu_062GeV|CuCu_200GeV) ;;
  *) echo "Unsupported legacy scenario: $1" >&2; exit 2 ;;
esac
export LEGACY_SCENARIO="$1"
export LEGACY_EVENTS="${2:-1000}"
export LEGACY_SEED="${3:-193001}"
[[ "$LEGACY_EVENTS" =~ ^[1-9][0-9]{0,8}$ ]] || { echo "Event count must be 1–999999999" >&2; exit 2; }
[[ "$LEGACY_SEED" =~ ^[1-9][0-9]{0,8}$ ]] || { echo "Seed must be 1–999999999" >&2; exit 2; }
export LEGACY_OUTPUT
LEGACY_OUTPUT=$(realpath -m -- "${4:-$legacy_dir/output/${LEGACY_SCENARIO}_seed${LEGACY_SEED}_n${LEGACY_EVENTS}.root}")
[[ ! -e "$LEGACY_OUTPUT" && ! -L "$LEGACY_OUTPUT" ]] || { echo "Refusing to overwrite: $LEGACY_OUTPUT" >&2; exit 2; }
[[ -r "$legacy_dir/install/lib/libglauberDP3Quark.so" ]] || { echo "Run $legacy_dir/build.sh first." >&2; exit 2; }
mkdir -p -- "$(dirname -- "$LEGACY_OUTPUT")"
cd "$legacy_dir"
./root-env.sh -l -b -q run_legacy.C 2>&1 | tee "${LEGACY_LOG:-root-run.log}"
