#!/usr/bin/env bash
# Build the sci-form-conformer npm package and enforce its size budget.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
wasm-pack build --target web --release --out-dir pkg
node -e '
const fs = require("fs");
const p = "pkg/package.json";
const pkg = JSON.parse(fs.readFileSync(p, "utf8"));
const version = fs.readFileSync("Cargo.toml", "utf8").match(/^version = "(.+)"$/m)[1];
pkg.name = "sci-form-conformer";
pkg.version = version;
pkg.description = "Lightweight conformer generation and UFF force-field WASM package";
fs.writeFileSync(p, JSON.stringify(pkg, null, 2) + "\n");
'
node ../../scripts/check-wasm-bundle-size.mjs pkg/sci_form_conformer_wasm_bg.wasm 512000
