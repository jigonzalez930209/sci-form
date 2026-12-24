#!/usr/bin/env bash
# The release gate. Every test of the project runs HERE, on the maintainer's
# machine; GitHub only builds and publishes (see .github/workflows/).
#
#   scripts/release-check.sh              # the whole gate
#   scripts/release-check.sh --heavy      # + the #[ignore]d heavy tests (long)
#   scripts/release-check.sh --skip-wasm  # when the wasm toolchain is not installed
#
# On success it writes .release-check.ok with the commit it verified;
# scripts/release.sh refuses to tag anything else.
set -uo pipefail
cd "$(dirname "$0")/.."
ROOT="$PWD"

HEAVY=false; SKIP_WASM=false
for a in "$@"; do case "$a" in --heavy) HEAVY=true;; --skip-wasm) SKIP_WASM=true;; esac; done

RUST_FEATS="$(python3 scripts/_features.py RUST_EXPERIMENTAL_FEATURES)"
PY_FEATS="$(python3 scripts/_features.py PYTHON_BINDING_FEATURES --comma)"
WASM_WEB="$(python3 scripts/_features.py WASM_WEB_FEATURES)"
WASM_NODE="$(python3 scripts/_features.py WASM_NODE_FEATURES)"
CLI_FEATS="$(sed -n '/^\[features\]/,/^\[/p' crates/cli/Cargo.toml | grep -E '^(experimental|alpha|beta)-' | cut -d' ' -f1 | paste -sd, -)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

FAILED=()
step() { # step "name" command...
  local name="$1"; shift
  printf '\n\033[1m== %s\033[0m\n' "$name"
  if "$@"; then printf '\033[32m   ok: %s\033[0m\n' "$name"; else printf '\033[31m   FAILED: %s\033[0m\n' "$name"; FAILED+=("$name"); fi
}

# Steps that share neither a cargo target directory nor results can overlap:
# start them with step_bg and collect them, in order, with step_wait.
BG_NAMES=(); BG_PIDS=()
step_bg() { # step_bg "name" command...
  BG_NAMES+=("$1"); shift
  "$@" >"$WORK/bg-${#BG_NAMES[@]}.log" 2>&1 &
  BG_PIDS+=("$!")
}
wait_logged() { local rc=0; wait "$1" || rc=$?; tail -n "$([ $rc -eq 0 ] && echo 5 || echo 80)" "$2"; return $rc; }
step_wait() {
  local i
  for i in "${!BG_PIDS[@]}"; do
    step "${BG_NAMES[$i]}" wait_logged "${BG_PIDS[$i]}" "$WORK/bg-$((i + 1)).log"
  done
  BG_NAMES=(); BG_PIDS=()
}

# ── 1. Versions ────────────────────────────────────────────────────────────
step "versions agree in every manifest" bash scripts/ci/check_versions.sh
step "CI / release feature lists agree" python3 scripts/check_feature_parity.py
step "validation summary and error report are current" python3 scripts/validation/collect.py --check

# ── 2. Rust ────────────────────────────────────────────────────────────────
step "cargo fmt" cargo fmt --all -- --check
step "compile-time reduction (sci-form-conformer vs facade, >= 40 %)" bash scripts/ci/compile_time_gate.sh 40
step "clippy -D warnings" cargo clippy --workspace --all-targets --features "$RUST_FEATS" -- -D warnings
# ANI-2x: rebuild both official weight files from the pinned upstream commit,
# check they are byte-identical to the published ones (SHA-256 pinned in
# crates/qm/src/ani/model.rs), and gate on TorchANI parity. The exported paths
# are picked up by the python and wasm ANI tests below.
ANI2X_COMMIT=3a3368bb1b6d3ae707235f7f1dedcbb7b8b8cbc2
ani2x_weights() {
  local d="$ROOT/target/ani2x" model="crates/qm/src/ani/model.rs"
  bash scripts/ani/fetch_upstream.sh "$ANI2X_COMMIT" "$d/upstream" || return 1
  python3 -I scripts/ani/convert_ani2x.py --upstream "$d/upstream" --out "$d/ani2x-8x.safetensors" || return 1
  python3 -I scripts/ani/convert_ani2x.py --upstream "$d/upstream" --out "$d/ani2x-member0.safetensors" \
    --members 0 --model-id ani2x-member0 || return 1
  local want got
  for pair in "ani2x-8x:ANI2X_8X_SHA256" "ani2x-member0:ANI2X_MEMBER0_SHA256"; do
    want="$(grep -A1 "${pair#*:}: &str" "$model" | grep -oE '[0-9a-f]{64}')"
    got="$(sha256sum "$d/${pair%%:*}.safetensors" | cut -d' ' -f1)"
    echo "   ${pair%%:*}: $got"
    [ "$want" = "$got" ] || { echo "   expected $want"; return 1; }
  done
  export SCI_FORM_ANI2X_WEIGHTS="$d/ani2x-8x.safetensors" SCI_FORM_ANI2X_MEMBER0="$d/ani2x-member0.safetensors"
  cargo test --release --features experimental-ani --test ani2x_parity
}
step "ANI-2x weights + TorchANI parity" ani2x_weights
# Cargo runs test binaries one at a time; many integration binaries contain a
# single expensive test. Run the built binaries in a bounded pool instead.
step "rust tests (workspace, release)" python3 scripts/run_test_binaries_parallel.py \
  --jobs "${SCI_FORM_TEST_JOBS:-8}" --threads "${SCI_FORM_TEST_THREADS:-3}" \
  -- cargo test --workspace --exclude sci-form-python \
  --tests --release --no-fail-fast --features "$RUST_FEATS"
# Every doctest links the library with LTO: one per core exhausts the memory.
step_bg "doctests" cargo test --doc --release --features "$RUST_FEATS" -- --test-threads="${SCI_FORM_DOCTEST_THREADS:-6}"
step_bg "CLI guide with every command compiled in" cargo test --release -p sci-form-cli --features "$CLI_FEATS" --test guide --target-dir "$WORK/clifull"
step_wait
if $HEAVY; then
  step "heavy tests (#[ignore])" cargo test --release --features "$RUST_FEATS" -- --ignored --skip bench
fi

# ── 3. The CLI as users get it ─────────────────────────────────────────────
cli_package() {
  cargo build --release -p sci-form-cli || return 1
  local host; host="$(rustc -vV | sed -n 's/^host: //p')"
  rm -rf "$WORK/dist" && bash scripts/package-cli.sh "$host" "$WORK/dist" >/dev/null || return 1
  local tgz; tgz="$(ls "$WORK"/dist/*.tar.gz 2>/dev/null | head -1)"
  [ -n "$tgz" ] || { echo "no tar.gz produced"; return 1; }
  mkdir -p "$WORK/unpack" && tar -xzf "$tgz" -C "$WORK/unpack"
  local exe; exe="$(find "$WORK/unpack" -name sci-form -type f | head -1)"
  local guide runex
  "$exe" --version || return 1
  guide="$("$exe")" && grep -q "Try, in this order" <<<"$guide" || { echo "bare guide missing"; return 1; }
  runex="$("$exe" examples tpsa --run)" && grep -q '20.2' <<<"$runex" || { echo "examples --run failed"; return 1; }
  ls "$WORK"/dist
}
step "CLI packages (tar.gz/deb/rpm) install and run" cli_package

# ── 4. Python ──────────────────────────────────────────────────────────────
python_tests() {
  (cd crates/python && maturin build --release --features "$PY_FEATS" --out "$WORK/wheels") >"$WORK/wheel.log" 2>&1 || { tail -20 "$WORK/wheel.log"; return 1; }
  if python3 -m venv "$WORK/venv" 2>/dev/null; then
    "$WORK/venv/bin/pip" install -q "$WORK"/wheels/*.whl pytest numpy || return 1
  elif command -v uv >/dev/null 2>&1; then
    rm -rf "$WORK/venv"
    uv venv "$WORK/venv" >/dev/null || return 1
    uv pip install --python "$WORK/venv/bin/python" -q "$WORK"/wheels/*.whl pytest numpy || return 1
  else
    echo "no venv backend (ensurepip or uv) available"; return 1
  fi
  # test_cisd takes most of the suite's time, so it runs beside the rest
  local cisd="$ROOT/tests/integration/test_python_integration.py::test_cisd" cisd_pid status=0
  (cd /tmp && "$WORK/venv/bin/python" -I -m pytest -q --no-header -p no:cacheprovider "$cisd") >"$WORK/cisd.log" 2>&1 &
  cisd_pid=$!
  (cd /tmp && "$WORK/venv/bin/python" -I -m pytest -q --no-header -p no:cacheprovider -k "not test_cisd" \
      "$ROOT/tests/integration/test_python_integration.py" "$ROOT/crates/python/tests/test_bindings.py" "$ROOT/crates/python/tests/test_ani_download.py") || status=1
  wait "$cisd_pid" || status=1
  cat "$WORK/cisd.log"
  [ "$status" -eq 0 ] || return 1
  (cd /tmp && "$WORK/venv/bin/python" -I "$ROOT/tests/integration/test_smirks_reactions.py") || return 1
}
step "python wheel + pytest + smirks" python_tests

# ── 5. WASM, docs examples ────────────────────────────────────────────────
wasm_tests() {
  (cd crates/wasm && bash build.sh --web-features "$WASM_WEB" --node-features "$WASM_NODE" && bash build.sh --docs-only --node-features "$WASM_NODE") >"$WORK/wasm.log" 2>&1 || { tail -20 "$WORK/wasm.log"; return 1; }
  node tests/integration/test_wasm_integration.js || return 1
  node scripts/test-live-examples.mjs || return 1
  # the published package, installed by name, as a user would
  (cd crates/wasm/pkg && npm pack --pack-destination "$WORK" >/dev/null) && mkdir "$WORK/npmt" && (cd "$WORK/npmt" && npm init -y >/dev/null && npm install --no-audit --no-fund "$WORK"/sci-form-wasm-*.tgz >/dev/null && node -e "const s=require('sci-form-wasm'); const r=JSON.parse(s.embed('CCO',42)); if(r.num_atoms!==9) throw new Error('npm package broken'); console.log('npm package ok')")
}
if $SKIP_WASM; then echo "(skipping wasm)"; else step "wasm build + node tests + live examples + npm install" wasm_tests
  step "sci-form-conformer npm package (500 KB gate)" bash crates/wasm-conformer/build.sh; fi

cross_language() {
  # needs the wheel venv, the release CLI and the node wasm package
  [ -x "$WORK/venv/bin/python" ] && [ -d crates/wasm/pkg-node ] || { echo "skipped: needs the python and wasm steps"; return 0; }
  "$WORK/venv/bin/python" -I tests/integration/test_cross_language.py | tail -3
}
$SKIP_WASM || step "python / cli / wasm agree (cross-language)" cross_language

# ── 6. Documentation ───────────────────────────────────────────────────────
docs_build() {
  $SKIP_WASM || node scripts/copy-docs-wasm.mjs
  npm run docs:build 2>&1 | tail -3
}
step "documentation site builds" docs_build

# ── 7. Workflows ───────────────────────────────────────────────────────────
if command -v actionlint >/dev/null 2>&1; then step "actionlint" actionlint .github/workflows/*.yml; fi

# ── Result ─────────────────────────────────────────────────────────────────
echo
if [ ${#FAILED[@]} -eq 0 ]; then
  if [ -n "$(git status --porcelain)" ]; then
    echo "All checks passed, but the working tree has uncommitted changes:"
    echo "commit them and run the gate again (the stamp is per commit)."
    exit 1
  fi
  git rev-parse HEAD > .release-check.ok
  printf '\033[32mALL CHECKS PASSED for %s\033[0m\nNext: scripts/release.sh <version>\n' "$(git rev-parse --short HEAD)"
else
  printf '\033[31mFAILED (%d):\033[0m\n' "${#FAILED[@]}"; printf '  - %s\n' "${FAILED[@]}"
  rm -f .release-check.ok
  exit 1
fi
