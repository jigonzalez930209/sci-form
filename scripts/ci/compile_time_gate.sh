#!/usr/bin/env bash
# Compile-time gate: a lightweight crate must be materially cheaper to check
# than the full facade. Runs each measurement in a fresh target directory so
# the comparison is not contaminated by incremental state.
#
# Usage: scripts/ci/compile_time_gate.sh [--warn-only] [min_reduction_percent]
# Default gate: 40 % (docs/plan-stage-4.md, Workstream A).
#
# The wall-clock ratio depends on the machine: the conformer's critical path
# (wide -> simba -> nalgebra) is serial while the facade's extra crates build
# in parallel, so a 4-vCPU GitHub runner measures ~34 % where the release
# machine measures ~43 %. The blocking gate runs in scripts/release-check.sh;
# CI passes --warn-only and reports the figure as a warning.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WARN_ONLY=false
if [ "${1:-}" = "--warn-only" ]; then WARN_ONLY=true; shift; fi
MIN_REDUCTION="${1:-40}"
WORK="$(mktemp -d -t sci-form-compile-time.XXXXXX)"
trap 'rm -rf "$WORK"' EXIT

measure() {
  local package="$1"
  local target="$WORK/$package"
  local start end
  start="$(date +%s.%N)"
  CARGO_TARGET_DIR="$target" cargo check -p "$package" --quiet
  end="$(date +%s.%N)"
  echo "$(awk -v s="$start" -v e="$end" 'BEGIN { printf "%.3f", e - s }')"
}

echo "Compile-time gate (fresh target directories)"
conformer_seconds="$(measure sci-form-conformer)"
full_seconds="$(measure sci-form)"
reduction="$(awk -v c="$conformer_seconds" -v f="$full_seconds" 'BEGIN { printf "%.1f", 100.0 * (f - c) / f }')"

printf 'sci-form-conformer: %6.2f s\n' "$conformer_seconds"
printf 'sci-form (facade):  %6.2f s\n' "$full_seconds"
printf 'reduction:          %6.1f %% (gate: >= %s %%)\n' "$reduction" "$MIN_REDUCTION"

awk -v r="$reduction" -v min="$MIN_REDUCTION" 'BEGIN { exit (r + 0 >= min + 0) ? 0 : 1 }' || {
  if $WARN_ONLY; then
    echo "::warning::compile-time reduction ${reduction}% is below the ${MIN_REDUCTION}% gate on this machine (blocking gate: scripts/release-check.sh)"
    exit 0
  fi
  echo "FAIL: compile-time reduction ${reduction}% is below the ${MIN_REDUCTION}% gate" >&2
  exit 1
}
echo "PASS"
