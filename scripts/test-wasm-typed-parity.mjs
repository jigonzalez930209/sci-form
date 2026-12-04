#!/usr/bin/env node
// Bit-identical parity between typed-array and legacy JSON WASM entry points.
// Requires `cd crates/wasm && wasm-pack build --target nodejs --out-dir pkg-node`.
import { createRequire } from "node:module";
import assert from "node:assert/strict";

const require = createRequire(import.meta.url);

function assertClose(actual, expected, tolerance = 1e-10, label = "array") {
  assert.equal(actual.length, expected.length, `${label} length`);
  for (let i = 0; i < actual.length; i += 1) {
    const delta = Math.abs(actual[i] - expected[i]);
    assert.ok(delta <= tolerance, `${label}[${i}] delta ${delta}`);
  }
}
const wasm = require("../crates/wasm/pkg-node/sci_form_wasm.js");

const smiles = "CCO";
const jsonEmbed = JSON.parse(wasm.embed(smiles, 42));
const typedEmbed = wasm.embed_typed(smiles, 42n);
assert.equal(typedEmbed.num_atoms, jsonEmbed.num_atoms);
assertClose(Array.from(typedEmbed.coords), jsonEmbed.coords, 0, "coords");
assert.deepEqual(Array.from(typedEmbed.elements), jsonEmbed.elements);

const jsonUff = JSON.parse(wasm.compute_uff_energy(smiles, JSON.stringify(jsonEmbed.coords)));
assert.ok(Math.abs(wasm.compute_uff_energy_typed(smiles, typedEmbed.coords) - jsonUff.energy) < 1e-12);

const elements = new Uint8Array(jsonEmbed.elements);
const coords = new Float64Array(jsonEmbed.coords);
const jsonEht = JSON.parse(wasm.eht_calculate(JSON.stringify(Array.from(elements)), JSON.stringify(Array.from(coords)), 0));
const typedEht = wasm.eht_calculate_typed(elements, coords, 0);
assertClose(Array.from(typedEht.energies), jsonEht.energies, 1e-10, "EHT energies");
assert.ok(Math.abs(typedEht.gap - jsonEht.gap) < 1e-12);

const jsonXtb = JSON.parse(wasm.compute_xtb(JSON.stringify(Array.from(elements)), JSON.stringify(Array.from(coords))));
const typedXtb = wasm.compute_xtb_typed(elements, coords, false);
assert.ok(Math.abs(typedXtb.total_energy - jsonXtb.total_energy) < 1e-12);
assertClose(Array.from(typedXtb.mulliken_charges), jsonXtb.mulliken_charges, 1e-12, "charges");

const jsonMd = JSON.parse(wasm.compute_md_trajectory(smiles, JSON.stringify(jsonEmbed.coords), 4, 0.5, 7));
const typedMd = wasm.compute_md_trajectory_typed(smiles, coords, 4, 0.5, 7n);
assert.equal(typedMd.n_frames, jsonMd.frames.length);
assertClose(Array.from(typedMd.energies), jsonMd.frames.map((f) => f.potential_energy_kcal_mol), 1e-9, "MD energies");
console.log("PASS: typed/JSON parity");
