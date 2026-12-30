#!/usr/bin/env bash
set -euo pipefail
if [[ -n "${LEGACY_ROOT_BIN:-}" ]]; then
  exec stdbuf -oL -eL "$LEGACY_ROOT_BIN" "$@"
fi
legacy_runtime="${SINGULARITY:-/usr/bin/singularity}"
legacy_image="${SIF:-/home/nehcizniy/eic/local/lib/eic_xl-nightly.sif}"
[[ -x "$legacy_runtime" ]] || { echo "Missing container runtime: $legacy_runtime" >&2; exit 127; }
[[ -r "$legacy_image" ]] || { echo "Missing ROOT container: $legacy_image; set SIF or LEGACY_ROOT_BIN." >&2; exit 127; }
exec "$legacy_runtime" exec --bind /home,/mnt/e,/tmp "$legacy_image" stdbuf -oL -eL root --web=off "$@"
