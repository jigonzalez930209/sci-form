#!/usr/bin/env bash
# Every published package must carry the same version: the crates, the PyPI
# distribution and its shim, and the npm packages. The release workflow and
# scripts/release-check.sh both run this, so the local gate cannot pass a tree
# that the workflow would reject after the tag is public.
#
#   scripts/ci/check_versions.sh          # must agree with Cargo.toml
#   scripts/ci/check_versions.sh 3.2.0    # must equal this version (the tag)
set -uo pipefail
cd "$(dirname "$0")/../.."

toml_field() { sed -n "s/^$2 = \"\(.*\)\"\$/\1/p" "$1" | head -1; }
want="${1:-$(toml_field Cargo.toml version)}"
want="${want#v}"
[ -n "$want" ] || { echo "::error::no version to compare with"; exit 1; }
status=0

check() { # check <file> <package> <found name> <found version>
  if [ "$3" != "$2" ]; then
    echo "::error file=$1::expected package '$2', found '$3'"; status=1
  elif [ "$4" != "$want" ]; then
    echo "::error file=$1::$2 is '${4:-<unknown>}' but the release is $want"; status=1
  else
    echo "OK  $2 $4  ($1)"
  fi
}
check_toml() { check "$1" "$2" "$(toml_field "$1" name)" "$(toml_field "$1" version)"; }

check_toml Cargo.toml sci-form
check_toml crates/cli/Cargo.toml sci-form-cli
check_toml crates/python/Cargo.toml sci-form-python
check_toml crates/wasm/Cargo.toml sci-form-wasm
# The workspace subcrates are published before the facade.
check_toml crates/core/Cargo.toml sci-form-core
check_toml crates/ff/Cargo.toml sci-form-ff
check_toml crates/conformer/Cargo.toml sci-form-conformer
check_toml crates/qm/Cargo.toml sci-form-qm
check_toml crates/dynamics/Cargo.toml sci-form-dynamics
check_toml crates/spectroscopy/Cargo.toml sci-form-spectroscopy
# The lightweight npm package (sci-form-conformer) takes its version from here.
check_toml crates/wasm-conformer/Cargo.toml sci-form-conformer-wasm
# PyPI: the distribution and the deprecated `sciforma` shim.
check_toml crates/python/pyproject.toml sci-form-rs
check_toml crates/python-shim/pyproject.toml sciforma
npm_field() { sed -n "s/^  \"$1\": \"\(.*\)\",\{0,1\}\$/\1/p" package.json | head -1; }
check package.json sci-form "$(npm_field name)" "$(npm_field version)"

[ "$status" -eq 0 ] || echo "::error::package versions do not match $want: bump them or retag"
exit "$status"
