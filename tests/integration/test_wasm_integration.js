#!/usr/bin/env node
/**
 * sci-form WASM/TypeScript Integration Tests
 *
 * Tests that WASM bindings produce correct results across all API functions.
 *
 * Requires a built WASM package:
 *   npm run wasm:build:node     (emits crates/wasm/pkg-node/sci_form_wasm.js)
 *   npm run wasm:build          (emits crates/wasm/pkg/sci_form_wasm.js, ESM)
 */

const fs = require('node:fs');
const path = require('node:path');

const rootDir = path.resolve(__dirname, '..', '..');
const CANDIDATES = [
  path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'sci_form_wasm.js'),
  path.join(rootDir, 'crates', 'wasm', 'pkg', 'sci_form_wasm.js'),
];

const wasmPath = CANDIDATES.find((candidate) => fs.existsSync(candidate));
if (!wasmPath) {
  console.error(
    'FATAL: no built WASM package found.\n' +
      `Looked in:\n${CANDIDATES.map((c) => `  - ${c}`).join('\n')}\n` +
      'Build it first with: npm run wasm:build:node'
  );
  process.exit(1);
}
console.log(`Using WASM package: ${path.relative(rootDir, wasmPath)}`);
const wasm = require(wasmPath);

let passed = 0;
let failed = 0;
const TEST_FILTER = process.env.SCI_FORM_TEST_FILTER || '';

function selected(name) {
  return !TEST_FILTER || name.includes(TEST_FILTER);
}

function assert(condition, msg) {
  if (!condition) throw new Error(msg);
}

function test(name, fn) {
  if (!selected(name)) return;
  try {
    fn();
    passed++;
    console.log(`  [PASS] ${name}`);
  } catch (e) {
    failed++;
    console.log(`  [FAIL] ${name}: ${e.message}`);
  }
}

async function testAsync(name, fn) {
  if (!selected(name)) return;
  try {
    await fn();
    passed++;
    console.log(`  [PASS] ${name}`);
  } catch (e) {
    failed++;
    console.log(`  [FAIL] ${name}: ${e.message}`);
  }
}

console.log('='.repeat(60));
console.log('sci-form WASM/TypeScript Integration Tests');
console.log('='.repeat(60));

test('Version', () => {
  const v = wasm.version();
  assert(v.startsWith('sci-form'), `Bad version: ${v}`);
  console.log(`    version: ${v}`);
});

test('Canonical SMILES preserves fragments and validates input', () => {
  assert(JSON.parse(wasm.to_canonical_smiles('CCO')) === JSON.parse(wasm.to_canonical_smiles('OCC')), 'order independence');
  assert(JSON.parse(wasm.to_canonical_smiles('C(F)(Cl)(Br)I')) === 'FC(Cl)(Br)I', 'halogen ordering');
  assert(JSON.parse(wasm.to_canonical_smiles('[Na+].[Cl-]')) === '[Cl-].[Na+]', 'salt fragments');
  assert(JSON.parse(wasm.to_canonical_smiles('[Cl-].[Na+]')) === '[Cl-].[Na+]', 'salt order independence');
  for (const smiles of ['', '   ', 'Q', 'C1CC']) {
    assert(JSON.parse(wasm.to_canonical_smiles(smiles)).error !== undefined, `invalid canonical SMILES '${smiles}'`);
  }
});

test('Single embed - ethanol', () => {
  const r = JSON.parse(wasm.embed('CCO', 42));
  assert(!r.error, `Embed failed: ${r.error}`);
  assert(r.num_atoms === 9, `Expected 9 atoms, got ${r.num_atoms}`);
  assert(r.coords.length === 27, `Expected 27 coords, got ${r.coords.length}`);
  assert(r.elements.length === 9, 'Expected 9 elements');
  assert(r.elements[0] === 6, 'First atom should be Carbon');
  assert(r.elements[2] === 8, 'Third atom should be Oxygen');
  assert(r.bonds.length > 0, 'Should have bonds');
  console.log(`    CCO: ${r.num_atoms} atoms, ${r.bonds.length} bonds`);
});

test('Single embed - benzene', () => {
  const r = JSON.parse(wasm.embed('c1ccccc1', 42));
  assert(!r.error, `Embed failed: ${r.error}`);
  assert(r.num_atoms === 12, `Expected 12 atoms, got ${r.num_atoms}`);
  console.log(`    benzene: ${r.num_atoms} atoms`);
});

test('Single embed - aspirin', () => {
  const r = JSON.parse(wasm.embed('CC(=O)Oc1ccccc1C(=O)O', 42));
  assert(!r.error, `Embed failed: ${r.error}`);
  assert(r.num_atoms === 21, `Expected 21 atoms, got ${r.num_atoms}`);
  console.log(`    aspirin: ${r.num_atoms} atoms`);
});

test('Reproducibility', () => {
  const r1 = JSON.parse(wasm.embed('CCO', 42));
  const r2 = JSON.parse(wasm.embed('CCO', 42));
  assert(JSON.stringify(r1.coords) === JSON.stringify(r2.coords), 'Same seed should give same result');
  console.log('    same seed = same coordinates: OK');
});

test('Multiple molecules', () => {
  const mols = {
    'C': 5, 'N': 4, 'O': 3, 'C#N': 3, 'C=C': 6,
    'c1ccncc1': 11, 'CC(=O)O': 8,
  };
  for (const [smi, expected] of Object.entries(mols)) {
    const r = JSON.parse(wasm.embed(smi, 42));
    assert(!r.error, `Failed for ${smi}: ${r.error}`);
    assert(r.num_atoms === expected, `${smi}: expected ${expected} atoms, got ${r.num_atoms}`);
  }
  console.log(`    ${Object.keys(mols).length} molecules: all OK`);
});

test('Embed coords (compact)', () => {
  const r = JSON.parse(wasm.embed_coords('CCO', 42));
  assert(!r.error, `embed_coords failed: ${r.error}`);
  assert(r.num_atoms === 9, `Expected 9 atoms`);
  assert(r.coords.length === 27, `Expected 27 coords`);
  console.log(`    embed_coords: ${r.num_atoms} atoms, ${r.coords.length} coord values`);
});

test('64-bit seed variants match canonical outputs and use all bits', () => {
  const ethanol = JSON.parse(wasm.embed('CCO', 42));
  const coords = JSON.stringify(ethanol.coords);
  const elements = JSON.stringify(ethanol.elements);
  const highSeed = 42n + (1n << 40n);

  assert(wasm.embed('CCO', 42) === wasm.embed_seed64('CCO', 42n), 'embed parity');
  assert(
    wasm.embed_coords('CCO', 42) === wasm.embed_coords_seed64('CCO', 42n),
    'embed_coords parity',
  );
  assert(
    wasm.embed_batch('CCO\nCC', 42) === wasm.embed_batch_seed64('CCO\nCC', 42n),
    'embed_batch parity',
  );
  const typed = wasm.embed_coords_typed('CCO', 42);
  const typed64 = wasm.embed_coords_typed_seed64('CCO', 42n);
  assert(typed.length === typed64.length && [...typed].every((v, i) => v === typed64[i]), 'typed parity');

  assert(
    wasm.search_conformers_with_uff('CCCC', 2, 42, 0.1) ===
      wasm.search_conformers_with_uff_seed64('CCCC', 2, 42n, 0.1),
    'search parity',
  );
  assert(
    wasm.split_worker_tasks('["CCO","CC","C","O"]', 2, 42) ===
      wasm.split_worker_tasks_seed64('["CCO","CC","C","O"]', 2, 42n),
    'split parity',
  );
  assert(
    wasm.compute_md_trajectory('CCO', coords, 2, 1.0, 42) ===
      wasm.compute_md_trajectory_seed64('CCO', coords, 2, 1.0, 42n),
    'NVE parity',
  );
  const nvt = wasm.compute_md_trajectory_nvt('CCO', coords, 2, 1.0, 42, 300, 100);
  assert(
    nvt === wasm.compute_md_trajectory_nvt_seed64('CCO', coords, 2, 1.0, 42n, 300, 100),
    'NVT parity',
  );
  const method = wasm.compute_md_trajectory_with_method(
    'CCO', coords, elements, 2, 1.0, 42, 300, 'uff',
  );
  assert(
    method === wasm.compute_md_trajectory_with_method_seed64(
      'CCO', coords, elements, 2, 1.0, 42n, 300, 'uff',
    ),
    'method parity',
  );

  assert(wasm.embed_seed64('CCO', highSeed) !== wasm.embed_seed64('CCO', 42n), 'embed high bits');
  assert(
    wasm.search_conformers_with_uff_seed64('CCCC', 2, highSeed, 0.1) !==
      wasm.search_conformers_with_uff_seed64('CCCC', 2, 42n, 0.1),
    'search high bits',
  );
  assert(
    wasm.compute_md_trajectory_nvt_seed64('CCO', coords, 2, 1.0, highSeed, 300, 100) !== nvt,
    'NVT high bits',
  );
  assert(
    wasm.split_worker_tasks_seed64('["CCO","CC","C","O"]', 2, highSeed) !==
      wasm.split_worker_tasks_seed64('["CCO","CC","C","O"]', 2, 42n),
    'split high bits',
  );
  assert(
    wasm.embed_seed64('CCO', highSeed) === wasm.embed_seed64('CCO', highSeed),
    'seed64 deterministic',
  );

  for (const badSeed of [2 ** 32, -1, 1.5, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(JSON.parse(wasm.embed('CCO', badSeed)).error !== undefined, `embed seed ${badSeed}`);
    assert(JSON.parse(wasm.embed_coords('CCO', badSeed)).error !== undefined, `coords seed ${badSeed}`);
    assert(JSON.parse(wasm.embed_batch('CCO', badSeed))[0].error !== undefined, `batch seed ${badSeed}`);
    assert(
      JSON.parse(wasm.search_conformers_with_uff('CCCC', 2, badSeed, 0.1)).error !== undefined,
      `search seed ${badSeed}`,
    );
    assert(
      JSON.parse(wasm.split_worker_tasks('["CCO"]', 1, badSeed)).error !== undefined,
      `split seed ${badSeed}`,
    );
    assert(
      JSON.parse(wasm.compute_md_trajectory('CCO', coords, 1, 1.0, badSeed)).error !== undefined,
      `NVE seed ${badSeed}`,
    );
    assert(
      JSON.parse(wasm.compute_md_trajectory_nvt('CCO', coords, 1, 1.0, badSeed, 300, 100)).error !== undefined,
      `NVT seed ${badSeed}`,
    );
    assert(
      JSON.parse(
        wasm.compute_md_trajectory_with_method('CCO', coords, elements, 1, 1.0, badSeed, 300, 'uff'),
      ).error !== undefined,
      `method seed ${badSeed}`,
    );
    assert(wasm.embed_coords_typed('CCO', badSeed).length === 0, `typed seed ${badSeed}`);
  }
  assert(!JSON.parse(wasm.embed('CCO', 4294967295)).error, 'max u32 seed accepted');
});

test('Batch embed', () => {
  const results = JSON.parse(wasm.embed_batch('CCO\nc1ccccc1\nCC(=O)O', 42));
  assert(results.length === 3, `Expected 3 results, got ${results.length}`);
  results.forEach(r => {
    assert(!r.error, `Batch failed for ${r.smiles}: ${r.error}`);
  });

  // Verify batch matches single results
  const single = JSON.parse(wasm.embed('CCO', 42));
  const batchCCO = results.find(r => r.smiles === 'CCO');
  assert(JSON.stringify(single.coords) === JSON.stringify(batchCCO.coords),
    'Batch/single mismatch for CCO');
  console.log(`    batch 3 molecules: all match single results`);
});

test('Parse SMILES', () => {
  const r = JSON.parse(wasm.parse_smiles('CCO'));
  assert(r.num_atoms === 9, `Expected 9 atoms, got ${r.num_atoms}`);
  assert(r.num_bonds === 8, `Expected 8 bonds, got ${r.num_bonds}`);
  console.log(`    parse CCO: ${r.num_atoms} atoms, ${r.num_bonds} bonds`);
});

test('Error handling', () => {
  const r = JSON.parse(wasm.embed('INVALID_XYZ', 42));
  assert(r.error !== null && r.error !== undefined, 'Should have error for invalid SMILES');
  console.log(`    invalid SMILES error: "${r.error}"`);
});

test('Coordinate sanity', () => {
  const r = JSON.parse(wasm.embed('CCO', 42));
  for (const [a, b, order] of r.bonds) {
    const dx = r.coords[a * 3] - r.coords[b * 3];
    const dy = r.coords[a * 3 + 1] - r.coords[b * 3 + 1];
    const dz = r.coords[a * 3 + 2] - r.coords[b * 3 + 2];
    const dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
    assert(dist > 0.5 && dist < 3.0, `Bond ${a}-${b} length ${dist.toFixed(2)} out of range`);
  }
  console.log(`    all bond lengths in [0.5, 3.0] Å`);
});

test('Data roundtrip JSON', () => {
  const r = JSON.parse(wasm.embed('CCO', 42));
  const json = JSON.stringify(r);
  const back = JSON.parse(json);
  assert(back.num_atoms === r.num_atoms, 'num_atoms mismatch after roundtrip');
  assert(JSON.stringify(back.coords) === JSON.stringify(r.coords), 'coords mismatch');
  console.log('    JSON roundtrip: OK');
});

// C-H4: a zero dielectric constant used to divide by zero and return a
// `NaN` energy; the binding must report it as a JSON error instead.
test('GB solvation rejects a zero dielectric constant', () => {
  const elements = JSON.stringify([8, 1, 1]);
  const coords = JSON.stringify([0, 0, 0.1173, 0, 0.7572, -0.4692, 0, -0.7572, -0.4692]);
  const charges = JSON.stringify([0.5, -0.25, -0.25]);
  const r = JSON.parse(
    wasm.compute_gb_solvation(elements, coords, charges, 0.0, 1.0, 1.4),
  );
  assert(r.error !== null && r.error !== undefined, 'Should have an error for epsilon = 0');
  assert(!String(r.error).includes('NaN'), `The error must not be a NaN: ${r.error}`);
  console.log(`    zero dielectric error: "${r.error}"`);
});

// Valid GB/SA water decomposition and Python/WASM numeric parity.
test('HOSE codes validate max_radius and preserve sphere structure', () => {
  const ethanol = JSON.parse(wasm.compute_hose_codes('CCO', 2));
  assert(!ethanol.error, `HOSE error: ${ethanol.error}`);
  assert(ethanol.length === 9, 'nine HOSE codes');
  assert(ethanol[0].atom_index === 0 && ethanol[0].element === 6, 'center metadata');
  assert(ethanol[0].spheres.join('|') === 'C|C,H,H,H|H,H,O', 'sphere split');
  assert(ethanol[0].full_code === 'C/C,H,H,H/H,H,O', 'full HOSE code');

  const benzene = JSON.parse(wasm.compute_hose_codes('c1ccccc1', 2));
  assert(benzene.length === 12, 'benzene HOSE codes');
  assert(benzene[0].full_code === 'C/*C,*C,H/*C,*C,H,H', 'benzene aromatic code');

  for (const maxRadius of [0, -1, 1.5, Number.NaN, Number.POSITIVE_INFINITY, 101]) {
    assert(
      JSON.parse(wasm.compute_hose_codes('CCO', maxRadius)).error !== undefined,
      `invalid max_radius ${maxRadius} must be an error`,
    );
  }
  for (const smiles of ['', '   ', 'Q']) {
    assert(
      JSON.parse(wasm.compute_hose_codes(smiles, 2)).error !== undefined,
      `invalid HOSE SMILES '${smiles}' must be an error`,
    );
  }
});

test('GB solvation reports the water energy decomposition', () => {
  const elements = JSON.stringify([8, 1, 1]);
  const coords = JSON.stringify([0, 0, 0.1173, 0, 0.7572, -0.4692, 0, -0.7572, -0.4692]);
  const charges = JSON.stringify([
    -0.5460852203904293,
    0.2730426101952145,
    0.2730426101952145,
  ]);
  const r = JSON.parse(wasm.compute_gb_solvation(elements, coords, charges, 78.5, 1.0, 1.4));
  assert(!r.error, `GB error: ${r.error}`);
  assert(Math.abs(r.electrostatic_energy_kcal_mol + 4.651071419856793) < 1e-12, 'GB electrostatic');
  assert(Math.abs(r.nonpolar_energy_kcal_mol + 8.461086387031385) < 1e-12, 'GB nonpolar');
  assert(Math.abs(r.total_energy_kcal_mol + 13.112157806888177) < 1e-12, 'GB total');
  assert(Math.abs(r.born_radii[0] - 1.4749070900158496) < 1e-12, 'GB Born radius');
  assert(r.solvent_dielectric === 78.5 && r.solute_dielectric === 1.0, 'GB dielectrics');
});

// C-M1: a charge vector shorter than the atom list used to index past its
// end inside the GB kernel.
test('GB solvation rejects a charge vector of the wrong length', () => {
  const elements = JSON.stringify([8, 1, 1]);
  const coords = JSON.stringify([0, 0, 0.1173, 0, 0.7572, -0.4692, 0, -0.7572, -0.4692]);
  const charges = JSON.stringify([0.5]);
  const r = JSON.parse(
    wasm.compute_gb_solvation(elements, coords, charges, 78.5, 1.0, 1.4),
  );
  assert(r.error !== null && r.error !== undefined, 'Should have an error for 1 charge / 3 atoms');
  console.log(`    charge length error: "${r.error}"`);
});

// C-H2: the capabilities that used to be Rust-only.
test('TPSA and the ensemble prediction', () => {
  const tpsa = JSON.parse(wasm.compute_tpsa('CCO'));
  assert(Math.abs(tpsa.tpsa - 20.23) < 0.01, `TPSA = ${tpsa.tpsa}`);
  assert(Math.abs(JSON.parse(wasm.compute_tpsa('CS')).tpsa - 38.8) < 0.01, 'sulfur TPSA');
  assert(Math.abs(JSON.parse(wasm.compute_tpsa('OP(=O)(O)O')).tpsa - 87.57) < 0.01, 'phosphorus TPSA');
  for (const smiles of ['', 'not_a_smiles']) {
    assert(JSON.parse(wasm.compute_tpsa(smiles)).error !== undefined, 'invalid TPSA SMILES');
  }
  const ensemble = JSON.parse(wasm.predict_ensemble('CCO'));
  assert(Math.abs(ensemble.logp - -0.5850213822006243) < 1e-12, 'ensemble logp');
  assert(Math.abs(ensemble.logp_std - 0.9045703967460684) < 1e-12, 'ensemble logp std');
  assert(Math.abs(ensemble.log_solubility - 0.3749356707863932) < 1e-12, 'ensemble solubility');
  assert(Math.abs(ensemble.tpsa - 20.23) < 1e-12, 'ensemble TPSA');
  assert(Math.abs(ensemble.pka_acidic - 13.371400000000001) < 1e-12, 'ensemble acidic pKa');
  assert(ensemble.pka_basic === null, 'no basic pKa for ethanol');
  assert(ensemble.bbb_permeable === true && Math.abs(ensemble.bbb_score - 0.8) < 1e-12, 'ensemble BBB');
  assert(Math.abs(ensemble.confidence - 0.6834003611388759) < 1e-12, 'ensemble confidence');
  for (const smiles of ['', '   ', 'Q', 'C1CC']) {
    assert(JSON.parse(wasm.predict_ensemble(smiles)).error !== undefined, `invalid ensemble SMILES '${smiles}'`);
  }
  console.log(`    TPSA = ${tpsa.tpsa} Å², logP = ${ensemble.logp.toFixed(3)}`);
});

test('Tree regressors validate counts and return training predictions', () => {
  const features = '[[0],[1],[2],[3]]';
  const targets = '[0,1,2,3]';
  const rf = JSON.parse(wasm.train_random_forest(features, targets, 100, 10, 5, 2, 1.0, 42n));
  assert(rf.model_type === 'random_forest' && rf.n_estimators === 100 && rf.n_samples === 4, 'RF metadata');
  assert(rf.predictions.every((value) => Math.abs(value - 1.505) < 1e-12), 'RF predictions');
  assert(Math.abs(rf.train_rmse - 1.118045169033881) < 1e-12, 'RF RMSE');

  const gb = JSON.parse(wasm.train_gradient_boosting(features, targets, 100, 0.1, 5, 5, 2, 0.8, 42n));
  assert(gb.model_type === 'gradient_boosting' && gb.n_estimators === 100 && gb.n_samples === 4, 'GB metadata');
  assert(
    gb.predictions.every((value) => Math.abs(value - 1.510925865628068) < 1e-12),
    'GB predictions',
  );
  assert(Math.abs(gb.train_rmse - 1.1180873733924923) < 1e-12, 'GB RMSE');

  for (const bad of [-1, 1.5, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.train_random_forest(features, targets, bad, 10, 5, 2, 1.0, 42n)).error !== undefined,
      `invalid RF n_trees ${bad}`,
    );
    assert(
      JSON.parse(wasm.train_gradient_boosting(features, targets, bad, 0.1, 5, 5, 2, 0.8, 42n)).error !== undefined,
      `invalid GB n_estimators ${bad}`,
    );
  }
});

test('Open-shell SCF and the analytical gradients', () => {
  const ch3 = JSON.stringify([6, 1, 1, 1]);
  const ch3Coords = JSON.stringify([
    0, 0, 0,
    1.09, 0, 0,
    -0.36, 1.03, 0,
    -0.36, -0.52, 0.89,
  ]);
  const uhf = JSON.parse(wasm.compute_uhf(ch3, ch3Coords, 0, 2));
  assert(!uhf.error, `UHF failed: ${uhf.error}`);
  assert(uhf.converged === true, 'the UHF SCF did not converge');
  assert(uhf.total_energy < 0, `UHF energy = ${uhf.total_energy}`);
  const rohf = JSON.parse(wasm.compute_rohf(ch3, ch3Coords, 0, 2));
  assert(!rohf.error, `ROHF failed: ${rohf.error}`);
  assert(Math.abs(rohf.total_energy + 39.06767794198453) < 1e-9, 'ROHF energy');
  assert(Math.abs(rohf.s2_expectation - 0.75) < 1e-12, 'ROHF S²');
  assert(Math.abs(rohf.spin_contamination) < 1e-12, 'ROHF spin contamination');
  assert(rohf.n_alpha === 5 && rohf.n_beta === 4 && rohf.n_basis === 8, 'ROHF occupations');
  assert(Math.abs(rohf.homo_energy + 0.0542714273642725) < 1e-12, 'ROHF HOMO/SOMO');
  assert(Math.abs(rohf.lumo_energy - 0.7230100531661796) < 1e-12, 'ROHF LUMO');
  assert(Math.abs(rohf.gap_ev - 21.150906588567533) < 1e-9, 'ROHF SOMO-LUMO gap');
  for (const multiplicity of [0, 1, 10, 20]) {
    assert(
      JSON.parse(wasm.compute_uhf(ch3, ch3Coords, 0, multiplicity)).error !== undefined,
      `UHF multiplicity ${multiplicity} must be an error`,
    );
    assert(
      JSON.parse(wasm.compute_rohf(ch3, ch3Coords, 0, multiplicity)).error !== undefined,
      `ROHF multiplicity ${multiplicity} must be an error`,
    );
  }
  assert(
    JSON.parse(wasm.compute_rohf(ch3, ch3Coords, 10, 2)).error !== undefined,
    'ROHF impossible charge must be an error',
  );
  assert(
    JSON.parse(wasm.compute_rohf('[]', '[]', 0, 2)).error !== undefined,
    'ROHF empty geometry must be an error',
  );
  const water = JSON.stringify([8, 1, 1]);
  const waterCoords = JSON.stringify([0, 0, 0.1173, 0, 0.7572, -0.4692, 0, -0.7572, -0.4692]);
  const xtbGrad = JSON.parse(wasm.compute_xtb_gradient(water, waterCoords));
  assert(!xtbGrad.error, `xTB gradient failed: ${xtbGrad.error}`);
  assert(Math.abs(xtbGrad.energy + 137.97181728423735) < 1e-10, `xTB gradient energy ${xtbGrad.energy}`);
  assert(xtbGrad.gradients.length === 3, 'one xTB gradient per atom');
  assert(xtbGrad.gradients.every((row) => row.every(Number.isFinite)), 'finite xTB gradient rows');
  for (let dimension = 0; dimension < 3; dimension += 1) {
    assert(
      Math.abs(xtbGrad.gradients.reduce((sum, row) => sum + row[dimension], 0)) < 1e-3,
      `xTB net gradient ${dimension}`,
    );
  }
  for (const badElements of ['[0,1,1]', '[119,1,1]', '[2,1,1]']) {
    assert(
      JSON.parse(wasm.compute_xtb_gradient(badElements, waterCoords)).error !== undefined,
      `invalid xTB gradient elements ${badElements}`,
    );
  }

  const grad = JSON.parse(wasm.compute_pm3_gradient(water, waterCoords));
  assert(!grad.error, `PM3 gradient failed: ${grad.error}`);
  assert(grad.gradients.length === 3, 'one gradient per atom');
  assert(Number.isFinite(grad.energy) && Number.isFinite(grad.heat_of_formation), 'finite PM3 gradient scalars');
  assert(grad.gradients.every((row) => row.every(Number.isFinite)), 'finite PM3 gradient rows');
  for (let dimension = 0; dimension < 3; dimension += 1) {
    assert(
      Math.abs(grad.gradients.reduce((sum, row) => sum + row[dimension], 0)) < 1e-3,
      `PM3 net gradient ${dimension}`,
    );
  }
  for (const badElements of ['[0,1,1]', '[119,1,1]']) {
    assert(
      JSON.parse(wasm.compute_pm3_gradient(badElements, waterCoords)).error !== undefined,
      `invalid PM3 gradient elements ${badElements}`,
    );
  }
  assert(
    JSON.parse(wasm.compute_pm3_gradient(water, '[0,0]')).error !== undefined,
    'PM3 gradient coordinate length mismatch',
  );
  console.log(`    UHF E = ${uhf.total_energy.toFixed(4)} Ha, ROHF E = ${rohf.total_energy.toFixed(4)} Ha`);
});

test('CIF import and export', () => {
  const cif = [
    'data_test',
    '_cell_length_a 5.0',
    '_cell_length_b 5.0',
    '_cell_length_c 5.0',
    '_cell_angle_alpha 90.0',
    '_cell_angle_beta 90.0',
    '_cell_angle_gamma 90.0',
    'loop_',
    '_atom_site_label',
    '_atom_site_type_symbol',
    '_atom_site_fract_x',
    '_atom_site_fract_y',
    '_atom_site_fract_z',
    '_atom_site_occupancy',
    'Na1 Na 0.0 0.0 0.0 1.0',
  ].join('\n');
  const structure = JSON.parse(wasm.parse_cif(cif));
  assert(!structure.error, `parse_cif failed: ${structure.error}`);
  assert(structure.data_block === 'test', `data block = ${structure.data_block}`);
  assert(structure.atom_sites.length === 1, 'one atom site');
  const symmetry = "loop_\n_symmetry_equiv_pos_as_xyz\n'x,y,z'\n'x+1/2,y+1/2,z+1/2'\n\nloop_";
  const full = JSON.parse(wasm.parse_cif(cif.replace('loop_', symmetry), true));
  assert(full.atom_sites.length === 2, 'the body-centred cell has two atoms');
  const back = wasm.write_cif(JSON.stringify(structure));
  assert(back.includes('data_test'), 'the written CIF must carry the data block');
  console.log(`    CIF roundtrip: ${structure.atom_sites[0].label}`);
});

// C-H3: the method names are parsed in the core, so every surface reports
// the same error and a typo is never a silent fallback.
test('An unknown method is an error that lists the supported ones', () => {
  const elements = JSON.stringify([8, 1, 1]);
  const coords = JSON.stringify([0, 0, 0.1173, 0, 0.7572, -0.4692, 0, -0.7572, -0.4692]);
  const mesh = JSON.parse(wasm.compute_orbital_mesh(elements, coords, 'dft', 0, 0.4, 3.0, 0.02));
  assert(mesh.error !== undefined, 'an unknown method must be an error');
  for (const method of ['eht', 'pm3', 'xtb', 'hf3c']) {
    assert(mesh.error.includes(method), `the error must list '${method}': ${mesh.error}`);
  }
});

test('Periodic KPM DOS and RandNLA adapters', () => {
  const zero = [[0.0, -1.0], [-1.0, 0.0]];
  const hop = [[-0.5, 0.0], [0.0, -0.5]];
  const overlap = [[0.1, 0.0], [0.0, 0.1]];
  const hBlocks = [
    { matrix: zero, translation: [0, 0, 0] },
    { matrix: hop, translation: [1, 0, 0] },
    { matrix: hop, translation: [-1, 0, 0] },
  ];
  const sBlocks = [
    { matrix: [[1.0, 0.0], [0.0, 1.0]], translation: [0, 0, 0] },
    { matrix: overlap, translation: [1, 0, 0] },
    { matrix: overlap, translation: [-1, 0, 0] },
  ];
  const grid = JSON.stringify([2, 1, 1]);
  const dosArgs = [JSON.stringify(hBlocks), grid, 'monkhorst-pack', 64, -3.0, 3.0, 128, undefined];
  const dos = JSON.parse(wasm.compute_periodic_dos(...dosArgs));
  assert(wasm.compute_periodic_dos_wasm(...dosArgs) === wasm.compute_periodic_dos(...dosArgs), 'DOS alias');
  assert(dos.n_kpoints === 2, `n_kpoints = ${dos.n_kpoints}`);
  assert(dos.total_dos.length === 128, `DOS points = ${dos.total_dos.length}`);
  assert(dos.total_dos.every(Number.isFinite), 'DOS must be finite');
  for (const args of [
    ['[0,2,2]', 64, -3, 3, 128],
    ['[-1,2,2]', 64, -3, 3, 128],
    ['[2,1,1]', 0, -3, 3, 128],
    ['[2,1,1]', 64, -3, 3, 1],
    ['[2,1,1]', 64, 3, -3, 128],
  ]) {
    assert(
      JSON.parse(
        wasm.compute_periodic_dos(
          JSON.stringify(hBlocks), args[0], 'monkhorst-pack', args[1], args[2], args[3], args[4], undefined,
        ),
      ).error !== undefined,
      'invalid periodic KPM config must be an error',
    );
  }

  const randnlaArgs = [JSON.stringify(hBlocks), JSON.stringify(sBlocks), 2, grid, 'monkhorst-pack', 1];
  const result = JSON.parse(wasm.solve_periodic_randnla(...randnlaArgs));
  assert(
    wasm.solve_periodic_randnla_wasm(...randnlaArgs) === wasm.solve_periodic_randnla(...randnlaArgs),
    'RandNLA alias',
  );
  assert(result.n_kpoints === 2, `n_kpoints = ${result.n_kpoints}`);
  assert(result.kpoint_results.length === 2, 'one result per k-point');
  assert(Number.isFinite(result.band_gap_ev), `gap = ${result.band_gap_ev}`);
  assert(Math.abs(result.band_gap_ev - 2.0) < 1e-12, 'periodic gap');
  assert(Math.abs(result.max_residual) < 1e-12 && result.used_fallback === false, 'periodic residual');
  const badOverlap = JSON.stringify(sBlocks.map((b) => ({ ...b, matrix: [[1]] })));
  assert(
    JSON.parse(
      wasm.solve_periodic_randnla(
        JSON.stringify(hBlocks), badOverlap, 2, '[2,1,1]', 'monkhorst-pack', 1,
      ),
    ).error !== undefined,
    'overlap/Hamiltonian dimension mismatch must be an error',
  );
  for (const [ne, g, sketch] of [[2, '[0,1,1]', 1], [2, '[-1,1,1]', 1], [2, '[2,1,1]', 0], [0, '[2,1,1]', 1], [99, '[2,1,1]', 1]]) {
    assert(
      JSON.parse(
        wasm.solve_periodic_randnla(
          JSON.stringify(hBlocks), JSON.stringify(sBlocks), ne, g, 'monkhorst-pack', sketch,
        ),
      ).error !== undefined,
      'invalid periodic RandNLA input must be an error',
    );
  }
});

test('Periodic assembly, Bloch phase, and electron capacity', () => {
  const chain = [
    { matrix: [[-1.0]], translation: [0, 0, 0] },
    { matrix: [[-0.5]], translation: [1, 0, 0] },
    { matrix: [[-0.5]], translation: [-1, 0, 0] },
  ];
  const phase = JSON.parse(wasm.bloch_phase(0.5, 0.0, 0.0, 1, 0, 0));
  assert(Math.abs(phase.cos + 1.0) < 1e-12, `cos = ${phase.cos}`);
  assert(
    wasm.bloch_phase_wasm(0.5, 0.0, 0.0, 1, 0, 0) === wasm.bloch_phase(0.5, 0.0, 0.0, 1, 0, 0),
    'Bloch phase alias',
  );

  const hk = JSON.parse(
    wasm.build_bloch_hamiltonian(JSON.stringify(chain), 0.25, 0.0, 0.0),
  );
  assert(
    wasm.build_bloch_hamiltonian_wasm(JSON.stringify(chain), 0.25, 0.0, 0.0) ===
      wasm.build_bloch_hamiltonian(JSON.stringify(chain), 0.25, 0.0, 0.0),
    'Bloch Hamiltonian alias',
  );
  assert(Math.abs(hk.matrix[0][0] + 1.0) < 1e-12, `H(k) = ${hk.matrix[0][0]}`);

  const assembled = JSON.parse(
    wasm.assemble_periodic_operators(
      JSON.stringify(chain), '[]', '[2,1,1]', 'monkhorst-pack',
    ),
  );
  assert(
    wasm.assemble_periodic_operators_wasm(
      JSON.stringify(chain), '[]', '[2,1,1]', 'monkhorst-pack',
    ) ===
      wasm.assemble_periodic_operators(
        JSON.stringify(chain), '[]', '[2,1,1]', 'monkhorst-pack',
      ),
    'periodic assembly alias',
  );
  assert(
    wasm.bz_integrate_scalar_wasm('[1,2]', '[0.5,0.5]') ===
      wasm.bz_integrate_scalar('[1,2]', '[0.5,0.5]'),
    'BZ scalar alias',
  );
  assert(
    wasm.bz_integrate_vector_wasm('[[1,2],[3,4]]', '[0.5,0.5]') ===
      wasm.bz_integrate_vector('[[1,2],[3,4]]', '[0.5,0.5]'),
    'BZ vector alias',
  );
  assert(assembled.n_kpoints === 2, `n_kpoints = ${assembled.n_kpoints}`);
  assert(
    JSON.stringify(assembled.overlaps) === JSON.stringify([[[1.0]], [[1.0]]]),
    `overlaps = ${JSON.stringify(assembled.overlaps)}`,
  );

  const capacity = (n, bands, kpoints) =>
    JSON.parse(wasm.validate_electron_count(n, bands, kpoints)).valid;
  assert(capacity(64, 4, 8), '64 electrons fit in 2*4*8 states');
  assert(!capacity(65, 4, 8), '65 electrons do not fit');
  assert(!capacity(0, 0, 8), 'zero bands is not a calculation');
  assert(capacity(1e9, 1e9, 1e9), 'huge capacity must saturate, not wrap');
  assert(
    wasm.validate_electron_count_wasm(64, 4, 8) === wasm.validate_electron_count(64, 4, 8),
    'validate_electron_count alias parity',
  );
  for (const args of [
    [-1, 4, 8],
    [64, 4.5, 8],
    [64, 4, 8.5],
    [Number.NaN, 4, 8],
    [64, Number.POSITIVE_INFINITY, 8],
  ]) {
    assert(
      JSON.parse(wasm.validate_electron_count(...args)).error !== undefined,
      `invalid capacity arguments ${args} must be errors`,
    );
  }

  const ragged = [
    { matrix: [[1.0]], translation: [0, 0, 0] },
    { matrix: [[1.0, 2.0], [3.0, 4.0]], translation: [1, 0, 0] },
  ];
  const bad = JSON.parse(
    wasm.build_bloch_hamiltonian(JSON.stringify(ragged), 0.0, 0.0, 0.0),
  );
  assert(bad.error !== undefined, 'ragged blocks must be an error');
  for (const k of [Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.bloch_phase(k, 0, 0, 1, 0, 0)).error !== undefined,
      'non-finite k-point must be an error',
    );
    assert(
      JSON.parse(wasm.build_bloch_hamiltonian(JSON.stringify(chain), k, 0, 0)).error !== undefined,
      'non-finite k-point must be an error in H(k)',
    );
  }
  assert(
    JSON.parse(wasm.bz_integrate_scalar('[1,null]', '[0.5,0.5]')).error !== undefined,
    'non-finite BZ value must be an error',
  );
  assert(
    JSON.parse(wasm.bz_integrate_scalar('[1,2]', '[-0.5,1.5]')).error !== undefined,
    'negative BZ weight must be an error',
  );
  assert(
    JSON.parse(wasm.bz_integrate_vector('[[1,2],[3]]', '[0.5,0.5]')).error !== undefined,
    'ragged BZ vectors must be an error',
  );
  assert(
    JSON.parse(wasm.validate_kmesh_weights('[-0.5,1.5]', 1e-12)).valid === false,
    'negative weights must not validate',
  );
  assert(
    wasm.validate_kmesh_weights_wasm('[0.5,0.5]', 1e-12) ===
      wasm.validate_kmesh_weights('[0.5,0.5]', 1e-12),
    'validate_kmesh_weights alias parity',
  );
});

test('EDL profiles are potential-based for every model', () => {
  const helmholtz = JSON.parse(wasm.compute_helmholtz_profile(0.1, 0.1));
  assert(
    Math.abs(helmholtz.total_interfacial_drop_v - 0.1) < 1e-9,
    `Helmholtz drop = ${helmholtz.total_interfacial_drop_v}`,
  );
  assert(
    Math.abs(helmholtz.capacitance_total_f_per_m2 - 0.177083756256) < 1e-12,
    `Helmholtz C = ${helmholtz.capacitance_total_f_per_m2}`,
  );

  const gouy = JSON.parse(wasm.compute_gouy_chapman_profile(0.2, 0.1));
  assert(gouy.model_name === 'Gouy-Chapman', 'GC model');
  assert(Math.abs(gouy.total_interfacial_drop_v - 0.2) < 1e-12, 'GC total drop');
  assert(Math.abs(gouy.capacitance_total_f_per_m2 - 17.71542571824761) < 1e-12, 'GC capacitance');
  assert(gouy.field_strength_v_per_m.length === gouy.distance_axis_angstrom.length, 'GC field length');
  assert(
    [...gouy.distance_axis_angstrom, ...gouy.electrostatic_potential_v, ...gouy.field_strength_v_per_m, ...gouy.charge_density_c_per_m3].every(Number.isFinite),
    'GC series finite',
  );
  const gouyWarm = JSON.parse(wasm.compute_gouy_chapman_profile(0.2, 0.1, 320));
  assert(
    Math.abs(gouyWarm.capacitance_total_f_per_m2 - 13.112984235198795) < 1e-12,
    'GC temperature',
  );
  const helmholtzWarm = JSON.parse(wasm.compute_helmholtz_profile(0.2, 0.1, 320));
  assert(
    Math.abs(helmholtzWarm.total_interfacial_drop_v - 0.2) < 1e-12,
    'Helmholtz optional temperature',
  );
  const gcsWarm = JSON.parse(wasm.compute_gcs_profile(0.2, 0.1, 3, 320));
  assert(
    Math.abs(gcsWarm.total_interfacial_drop_v - 0.2) < 1e-8,
    'GCS optional temperature',
  );

  const gcs = JSON.parse(wasm.compute_gcs_profile(0.1, 0.1, 3.0));
  assert(
    Math.abs(gcs.total_interfacial_drop_v - 0.1) < 1e-8,
    `GCS drop = ${gcs.total_interfacial_drop_v}`,
  );
  assert(
    Math.abs(gcs.compact_layer_drop_v + gcs.diffuse_layer_drop_v - 0.1) < 1e-8,
    'GCS compact + diffuse must equal the applied potential',
  );
  assert(gcs.field_strength_v_per_m.length === gcs.distance_axis_angstrom.length, 'GCS field length');
  assert(
    [...gcs.distance_axis_angstrom, ...gcs.electrostatic_potential_v, ...gcs.field_strength_v_per_m, ...gcs.charge_density_c_per_m3].every(Number.isFinite),
    'GCS series finite',
  );

  const scan = JSON.parse(
    wasm.compute_edl_capacitance_scan(-0.1, 0.1, 5, 0.1, 'gcs'),
  );
  assert(scan.length === 5, `scan points = ${scan.length}`);
  assert(Math.abs(scan[0][0] + 0.1) < 1e-12, `first = ${scan[0][0]}`);
  assert(Math.abs(scan[4][0] - 0.1) < 1e-12, `last = ${scan[4][0]}`);
  assert(Math.abs(scan[0][1] - scan[4][1]) < 1e-9, 'C(-V) = C(V)');

  for (const args of [
    [0.1, 'gcs', 0.1, 298.15, 1, 8],
    [0.1, 'gcs', 0.1, 298.15, 128, 0],
    [Number.NaN, 'gcs', 0.1, 298.15, 128, 8],
  ]) {
    assert(
      JSON.parse(wasm.compute_edl_profile(...args)).error !== undefined,
      'invalid EDL profile must be an error',
    );
  }
  for (const args of [
    [-0.1, 0.1, 1, 0.1, 'gcs'],
    [-0.1, 0.1, 5, 0, 'gcs'],
    [Number.NaN, 0.1, 5, 0.1, 'gcs'],
  ]) {
    assert(
      JSON.parse(wasm.compute_edl_capacitance_scan(...args)).error !== undefined,
      'invalid EDL scan must be an error',
    );
  }
  for (const stern of [0, 1e-300]) {
    const bad = JSON.parse(wasm.compute_gcs_profile(0.1, 0.1, stern));
    assert(bad.error !== undefined, `Stern thickness ${stern} must be an error`);
  }
  for (const [fn, args] of [
    ['compute_gouy_chapman_profile', [Number.NaN, 0.1]],
    ['compute_gouy_chapman_profile', [0.2, 0]],
    ['compute_gouy_chapman_profile', [0.2, 0.1, 0]],
    ['compute_gouy_chapman_profile', [1e308, 0.1]],
    ['compute_gouy_chapman_profile', [0.2, 1e300]],
    ['compute_gouy_chapman_profile', [0.2, 0.1, 1e-300]],
    ['compute_helmholtz_profile', [Number.NaN, 0.1]],
    ['compute_helmholtz_profile', [0.2, 0]],
    ['compute_helmholtz_profile', [0.2, 0.1, 0]],
    ['compute_helmholtz_profile', [1e308, 0.1]],
  ]) {
    assert(
      JSON.parse(wasm[fn](...args)).error !== undefined,
      `invalid ${fn} input ${args}`,
    );
  }
});

test('Periodic molecules validate elements, cells and tolerance sentinel', () => {
  const one = JSON.parse(wasm.build_periodic_molecule('[6]', '[[0.5,0.5,0.5]]', '[10,10,10,90,90,90]', 0.3));
  assert(one.n_atoms === 1 && JSON.stringify(one.cart_coords[0]) === '[5,5,5]', 'periodic cart coords');

  const near = JSON.parse(
    wasm.build_periodic_molecule('[6,6]', '[[0,0,0],[0.32,0,0]]', '[5,5,5,90,90,90]', 0.3),
  );
  assert(near.bonds.length === 1 && Math.abs(near.bonds[0].distance - 1.6) < 1e-12, 'periodic bond');
  assert(near.bonds[0].order === 'SINGLE', 'long C–C is single');
  const zeroTol = JSON.parse(
    wasm.build_periodic_molecule('[6,6]', '[[0,0,0],[0.32,0,0]]', '[5,5,5,90,90,90]', 0.0),
  );
  assert(zeroTol.bonds.length === 0, 'zero tolerance means no extra tolerance');
  for (const [fraction, order] of [[0.20, 'TRIPLE'], [0.24, 'DOUBLE']]) {
    const short = JSON.parse(
      wasm.build_periodic_molecule('[6,6]', `[[0,0,0],[${fraction},0,0]]`, '[5,5,5,90,90,90]', 0.3),
    );
    assert(short.bonds.length === 1 && short.bonds[0].order === order, `bond order ${fraction}`);
    assert(Math.abs(short.bonds[0].distance - 5 * fraction) < 1e-12, 'bond distance');
  }

  for (const [elements, frac, cell, tol] of [
    ['[0]', '[[0,0,0]]', '[5,5,5,90,90,90]', 0.3],
    ['[119]', '[[0,0,0]]', '[5,5,5,90,90,90]', 0.3],
    ['[6]', '[[0,0]]', '[5,5,5,90,90,90]', 0.3],
    ['[6,6]', '[[0,0,0]]', '[5,5,5,90,90,90]', 0.3],
    ['[6]', '[[0,0,0]]', '[0,5,5,90,90,90]', 0.3],
    ['[6]', '[[0,0,0]]', '[5,5,5,90,90,90]', -0.1],
    ['[6]', '[[0,0,0]]', '[5,5,5,90,90,90]', Number.NaN],
  ]) {
    assert(
      JSON.parse(wasm.build_periodic_molecule(elements, frac, cell, tol)).error !== undefined,
      `invalid periodic molecule ${elements}/${frac}/${cell}/${tol}`,
    );
  }
});

test('Space-group lookups cover all 230 ITC groups', () => {
  const first = JSON.parse(wasm.space_group_by_number(1));
  assert(first.number === 1 && first.symbol === 'P 1', 'group 1');
  const cubic = JSON.parse(wasm.space_group_by_number(225));
  assert(cubic.number === 225 && cubic.symbol === 'F m -3 m', 'group 225');
  assert(JSON.parse(wasm.space_group_by_number(230)).symbol === 'I a -3 d', 'group 230');
  assert(JSON.parse(wasm.space_group_by_symbol('P 21/c')).number === 14, 'symbol lookup');
  assert(JSON.parse(wasm.space_group_by_symbol('P21/c')).number === 14, 'spaceless symbol lookup');

  for (const missing of [0, 231, -1]) {
    assert(JSON.parse(wasm.space_group_by_number(missing)) === null, `missing group ${missing}`);
  }
  for (const bad of [14.5, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.space_group_by_number(bad)).error !== undefined,
      `invalid space-group number ${bad}`,
    );
  }
  for (const badSymbol of ['', 'nope', 'p 21/c']) {
    assert(JSON.parse(wasm.space_group_by_symbol(badSymbol)) === null, `missing symbol '${badSymbol}'`);
  }

  const groups = JSON.parse(wasm.all_space_groups());
  assert(groups.length === 230, `space groups = ${groups.length}`);
  assert(JSON.stringify(groups[0]) === '[1,"P 1"]', 'first group');
  assert(JSON.stringify(groups[229]) === '[230,"I a -3 d"]', 'last group');
  assert(new Set(groups.map((entry) => entry[0])).size === 230, 'unique numbers');
  assert(new Set(groups.map((entry) => entry[1])).size === 230, 'unique symbols');
  assert(
    groups.every(([number, symbol]) => JSON.parse(wasm.space_group_by_symbol(symbol)).number === number),
    'symbol round-trip',
  );
});

test('Framework assembly validates metal, cell and supercell limits', () => {
  const base = JSON.parse(wasm.assemble_framework('pcu', 30, 'octahedral', 10, 1));
  assert(base.atoms && base.atoms.length > 0, 'base atoms');
  assert(base.atoms.every((atom) => atom.element >= 1 && atom.element <= 118), 'valid elements');
  assert(
    base.atoms.every((atom) => atom.frac_coords.every(Number.isFinite)),
    'finite fractional coordinates',
  );
  const doubled = JSON.parse(wasm.assemble_framework('pcu', 30, 'octahedral', 10, 2));
  assert(doubled.atoms.length === base.atoms.length * 8, 'supercell atom scaling');

  for (const args of [
    ['pcu', 0, 'octahedral', 10, 1],
    ['pcu', 119, 'octahedral', 10, 1],
    ['pcu', 30, 'bogus', 10, 1],
    ['bogus', 30, 'octahedral', 10, 1],
    ['pcu', 30, 'octahedral', 0, 1],
    ['pcu', 30, 'octahedral', -10, 1],
    ['pcu', 30, 'octahedral', Number.NaN, 1],
    ['pcu', 30, 'octahedral', 10, 0],
    ['pcu', 30, 'octahedral', 10, -1],
    ['pcu', 30, 'octahedral', 10, 1.5],
    ['pcu', 30, 'octahedral', 10, 1000],
  ]) {
    assert(
      JSON.parse(wasm.assemble_framework(...args)).error !== undefined,
      `invalid framework args ${args} must be an error`,
    );
  }
});

test('Chart builders validate inputs and return real series', () => {
  const edl = JSON.parse(wasm.compute_edl_chart(-0.1, 0.1));
  assert(edl.title === 'EDL profile (Gouy-Chapman)', `title = ${edl.title}`);
  assert(edl.series.length === 2, `series = ${edl.series.length}`);
  assert(edl.series[0].y[0] < 0.0, 'negative potential must give a negative profile');

  assert(edl.series.every((series) => series.x.length === series.y.length), 'EDL series lengths');
  assert(
    edl.series.every((series) => series.x.every(Number.isFinite) && series.y.every(Number.isFinite)),
    'EDL series finite',
  );
  assert(
    edl.series[0].series_id === 'potential' && edl.series[0].x_unit === 'A' && edl.series[0].y_unit === 'V',
    'EDL potential units',
  );
  assert(
    edl.series[1].series_id === 'charge_density' && edl.series[1].y_unit === 'C/m^3',
    'EDL charge units',
  );
  for (const args of [
    [Number.NaN, 0.1],
    [0.2, 0],
    [0.2, -1],
    [0.2, Number.NaN],
    [1.0e6, 0.1],
    [0.2, 1.0e300],
  ]) {
    assert(
      JSON.parse(wasm.compute_edl_chart(...args)).error !== undefined,
      'invalid EDL chart input must be an error',
    );
  }
  const cap = JSON.parse(wasm.compute_capacitance_chart(-0.1, 0.1, 5, 0.1, 'gcs'));
  const charges = cap.series[0].y;
  assert(Math.abs(charges[0] + 0.014287717523357864) < 1e-12, `Q(-0.1) = ${charges[0]}`);
  assert(Math.abs(charges[2]) < 1e-12, `Q(0) = ${charges[2]}`);

  const arrhenius = JSON.parse(
    wasm.compute_arrhenius_chart('[300,400,500]', '[0.001,0.1,5]'),
  );
  assert(arrhenius.title === 'Arrhenius Plot' && arrhenius.series[0].series_id === 'arrhenius', 'Arrhenius metadata');
  assert(arrhenius.series[0].x[0] === 1000 / 300, 'x = 1000/T');
  assert(
    JSON.stringify(arrhenius.series[0].y) === JSON.stringify([Math.log(0.001), Math.log(0.1), Math.log(5)]),
    'y = ln(k)',
  );
  assert(arrhenius.series[0].x_unit === '1000/K' && arrhenius.series[0].y_unit === 'ln(s⁻¹)', 'Arrhenius units');
  for (const [temps, rates] of [
    ['[0,400]', '[1,2]'],
    ['[300]', '[0]'],
    ['[300,400]', '[1]'],
    ['[]', '[]'],
    ['[null]', '[1]'],
    ['[300]', '[null]'],
    ['[5e-324]', '[1]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_arrhenius_chart(temps, rates)).error !== undefined,
      `invalid Arrhenius input ${temps}/${rates} must be an error`,
    );
  }

  const portrait = JSON.parse(wasm.compute_phase_portrait_chart('', 3));
  assert(portrait.series[0].x.length === 3, `frames = ${portrait.series[0].x.length}`);
  assert(
    JSON.parse(wasm.compute_phase_portrait_chart('', 1)).error !== undefined,
    'n_steps < 2 must be an error',
  );
  const duplicateNetwork = JSON.stringify({
    species: ['A', 'A'],
    steps: [{ step_id: 'A->A', activation_free_energy_ev: 0.5, reaction_free_energy_ev: 0, prefactor_s_inv: null }],
    stoichiometry: [[[0, -1], [1, 1]]],
    initial_populations: [1, 0],
    total_time_s: 0.001,
    n_frames: 5,
    state: { temperature_k: 298.15, pressure_bar: 1 },
  });
  assert(
    JSON.parse(wasm.compute_phase_portrait_chart(duplicateNetwork, 5)).error !== undefined,
    'duplicate species names must be rejected',
  );

  const band = JSON.parse(
    wasm.compute_band_structure_chart('[6]', '[0,0,0]', '[3,0,0,0,3,0,0,0,3]', 3),
  );
  assert(band.title === 'Band Structure', `band title = ${band.title}`);
  assert(band.series.length === 4, `bands = ${band.series.length}`);
  assert(
    JSON.parse(
      wasm.compute_band_structure_chart('[6]', '[0,0]', '[3,0,0,0,3,0,0,0,3]', 3),
    ).error !== undefined,
    'ragged coords must be an error',
  );
  for (const [ec, cc, lat] of [
    ['[0]', '[0,0,0]', '[3,0,0,0,3,0,0,0,3]'],
    ['[6]', '[NaN,0,0]', '[3,0,0,0,3,0,0,0,3]'],
    ['[6]', '[0,0,0]', '[3,0,0,0,0,0,0,0,3]'],
    ['[6]', '[0,0,0]', '[NaN,0,0,0,3,0,0,0,3]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_band_structure_chart(ec, cc, lat, 3)).error !== undefined,
      'invalid band-structure input must be an error',
    );
  }

  const chain = [
    { matrix: [[-1]], translation: [0, 0, 0] },
    { matrix: [[-0.5]], translation: [1, 0, 0] },
    { matrix: [[-0.5]], translation: [-1, 0, 0] },
  ];
  const fermi = JSON.parse(
    wasm.compute_fermi_surface_chart(JSON.stringify(chain), -1.0, 4, 4),
  );
  assert(!fermi.error, `Fermi error: ${fermi.error}`);
  assert(fermi.series[0].x.length === 12, `Fermi contour = ${fermi.series[0].x.length}`);
  assert(fermi.series[0].x.every(Number.isFinite), 'finite Fermi contour');
  for (const blocks of [
    [{ matrix: [[1, 2], [3, 4]], translation: [0, 0, 0] }],
    [{ matrix: [[1]], translation: [1099511627776, 0, 0] }],
  ]) {
    assert(
      JSON.parse(wasm.compute_fermi_surface_chart(JSON.stringify(blocks), -1, 4, 4)).error !== undefined,
      'invalid operator block must be an error',
    );
    assert(
      JSON.parse(wasm.compute_periodic_dos(JSON.stringify(blocks), '[2,2,2]', 'monkhorst-pack', 32, -3, 3, 64, undefined)).error !== undefined,
      'invalid operator block must be rejected by periodic DOS',
    );
  }

  const dos = JSON.parse(wasm.compute_dos_chart('[-1,0,1]', '[0.1,0.5,0.1]'));
  assert(dos.series[0].x.length === 3, 'DOS x length');
  assert(
    JSON.parse(wasm.compute_dos_chart('[0,1]', '[1]')).error !== undefined,
    'mismatched DOS arrays must be an error',
  );
  assert(
    JSON.parse(wasm.compute_dos_chart('[1,0]', '[1,1]')).error !== undefined,
    'unsorted energies must be an error',
  );
  assert(
    JSON.parse(wasm.compute_dos_chart('[0,1]', '[-1,1]')).error !== undefined,
    'negative DOS must be an error',
  );
  assert(
    JSON.parse(wasm.compute_dos_chart('[0,null]', '[1,1]')).error !== undefined,
    'non-finite energy must be an error',
  );
  assert(
    JSON.parse(wasm.compute_dos_chart('[0,1]', '[1,null]')).error !== undefined,
    'non-finite DOS must be an error',
  );

  const path = JSON.parse(wasm.compute_kpoint_path_chart(5));
  assert(path.series[0].x.length === 16, `k-path points = ${path.series[0].x.length}`);
  assert(
    JSON.parse(wasm.compute_kpoint_path_chart(0)).error !== undefined,
    'zero points per segment must be an error',
  );
});

test('Chart JSON round-trip and schema validation', () => {
  const chart = {
    title: 't',
    series: [{
      series_id: 's', label: 'S', x: [0, 1], y: [0, 1], x_unit: 'V', y_unit: 'A',
    }],
  };
  const chartJson = JSON.stringify(chart);
  assert(wasm.chart_to_json_wasm(chartJson) === wasm.chart_to_json(chartJson), 'chart_to_json alias');
  assert(
    wasm.chart_from_json_wasm(chartJson) === wasm.chart_from_json(chartJson),
    'chart_from_json alias',
  );
  assert(
    wasm.validate_chart_schema_wasm(chartJson) === wasm.validate_chart_schema(chartJson),
    'validate_chart_schema alias',
  );
  assert(
    wasm.pack_chart_payload_wasm(chartJson) === wasm.pack_chart_payload(chartJson),
    'pack_chart_payload alias',
  );
  const wrapped = JSON.parse(wasm.chart_to_json(JSON.stringify(chart)));
  assert(wrapped.format === 'json' && wrapped.version === '1.0', 'wrapper metadata');
  assert(JSON.parse(wasm.chart_from_json(JSON.stringify(wrapped))).title === 't');
  assert(wasm.validate_chart_schema(JSON.stringify(chart)) === true);

  const mismatch = {
    title: 't',
    series: [{ ...chart.series[0], y: [0] }],
  };
  const duplicate = { title: 't', series: [chart.series[0], chart.series[0]] };
  const emptyId = { title: 't', series: [{ ...chart.series[0], series_id: '' }] };
  for (const payload of [mismatch, duplicate, emptyId]) {
    assert(wasm.validate_chart_schema(JSON.stringify(payload)) === false, 'invalid schema');
    assert(
      JSON.parse(wasm.chart_from_json(JSON.stringify(payload))).error !== undefined,
      'invalid chart_from_json must return an error',
    );
    assert(
      JSON.parse(wasm.chart_to_json(JSON.stringify(payload))).error !== undefined,
      'invalid chart_to_json must return an error',
    );
  }
  const packed = JSON.parse(wasm.pack_chart_payload(JSON.stringify(chart)));
  assert(!packed.error, `pack error: ${packed.error}`);
  assert(packed.n_columns === 2 && packed.column_names.join(',') === 's_x,s_y', 'packed columns');
  assert(packed.column_lengths.join(',') === '2,2' && packed.round_trip_ok === true, 'packed round-trip');
  const ragged = {
    title: 'ragged',
    series: [
      chart.series[0],
      { ...chart.series[0], series_id: 't', x: [0, 1, 2], y: [1, 2, 3] },
    ],
  };
  assert(wasm.validate_chart_schema(JSON.stringify(ragged)) === true, 'ragged chart schema is valid');
  assert(
    JSON.parse(wasm.pack_chart_payload(JSON.stringify(ragged))).error !== undefined,
    'ragged series cannot form a record batch',
  );
});

test('UFF aromatic heuristic reports raw, correction and corrected energy', () => {
  const benzene = JSON.parse(wasm.embed('c1ccccc1', 42));
  assert(!benzene.error, `benzene embed error: ${benzene.error}`);
  const coords = JSON.stringify(benzene.coords);
  const raw = JSON.parse(wasm.compute_uff_energy('c1ccccc1', coords));
  const result = JSON.parse(
    wasm.compute_uff_energy_with_aromatic_heuristics('c1ccccc1', coords),
  );
  assert(!result.error, `UFF aromatic error: ${result.error}`);
  assert(Math.abs(result.raw_energy_kcal_mol - 13.816634907943163) < 1e-9, 'raw UFF');
  assert(Math.abs(result.aromatic_stabilization_kcal_mol + 0.48) < 1e-12, 'correction');
  assert(Math.abs(result.corrected_energy_kcal_mol - 13.336634907943163) < 1e-9, 'corrected');
  assert(result.aromatic_bond_count === 6, 'six aromatic bonds');
  assert(Math.abs(raw.energy - result.raw_energy_kcal_mol) < 1e-6, 'raw helper parity');

  for (const fn of [
    'compute_uff_energy',
    'compute_uff_energy_breakdown',
    'compute_uff_energy_with_aromatic_heuristics',
  ]) {
    assert(
      JSON.parse(wasm[fn]('c1ccccc1', '[0,0,0]')).error !== undefined,
      `${fn} must reject a coordinate length mismatch`,
    );
    assert(
      JSON.parse(wasm[fn]('', '[]')).error !== undefined,
      `${fn} must reject an empty molecule`,
    );
  }
  assert(
    JSON.parse(wasm.compute_uff_energy_with_aromatic_heuristics('c1ccccc1', '[0,0,0,1e999]')).error !==
      undefined,
    'non-finite coordinate JSON must be an error',
  );
});

test('MMFF94 total and breakdown share the geometry contract', () => {
  const ethanol = JSON.parse(wasm.embed('CCO', 42));
  assert(!ethanol.error, `ethanol embed error: ${ethanol.error}`);
  const coords = JSON.stringify(ethanol.coords);
  const total = JSON.parse(wasm.compute_mmff94_energy('CCO', coords));
  assert(!total.error, `MMFF94 error: ${total.error}`);
  assert(Math.abs(total.energy - 2.3253890756250906) < 1e-6, 'MMFF94 total');

  const breakdown = JSON.parse(wasm.compute_mmff94_energy_breakdown('CCO', coords));
  assert(!breakdown.error, `MMFF94 breakdown error: ${breakdown.error}`);
  assert(breakdown.terms.length === 5, 'five MMFF94 terms');
  const sum = breakdown.terms.reduce((acc, term) => acc + term.energy, 0);
  assert(Math.abs(sum - total.energy) < 1e-6, 'MMFF94 terms sum to total');

  for (const fn of ['compute_mmff94_energy', 'compute_mmff94_energy_breakdown']) {
    assert(
      JSON.parse(wasm[fn]('CCO', '[0,0,0]')).error !== undefined,
      `${fn} must reject a coordinate length mismatch`,
    );
    assert(
      JSON.parse(wasm[fn]('', '[]')).error !== undefined,
      `${fn} must reject an empty molecule`,
    );
    assert(
      JSON.parse(wasm[fn]('CCO', '[0,0,0,1e999]')).error !== undefined,
      `${fn} must reject non-finite coordinate JSON`,
    );
  }
});

test('GETAWAY uses the checked path and validates max_lag', () => {
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const g = JSON.parse(wasm.compute_getaway('[8,1,1]', water, '', 8));
  assert(!g.error, `GETAWAY error: ${g.error}`);
  assert(g.leverages.length === 3, 'three leverages');
  assert(Math.abs(g.hat_total - 1.0) < 1e-12, 'GETAWAY HAT total');
  assert(Math.abs(g.r_total - 0.9161664450645297) < 1e-12, 'GETAWAY R total');
  assert(Math.abs(g.h_information - 1.0986122886681096) < 1e-12, 'GETAWAY information');
  assert(g.max_lag === 8, 'GETAWAY max_lag echo');

  for (const maxLag of [0, -1, 1.5, Number.NaN, Number.POSITIVE_INFINITY, 10001]) {
    assert(
      JSON.parse(wasm.compute_getaway('[8,1,1]', water, '', maxLag)).error !== undefined,
      `invalid max_lag ${maxLag} must be an error`,
    );
  }
  for (const bonds of ['[[0,0]]', '[[0,5]]']) {
    assert(
      JSON.parse(wasm.compute_getaway('[8,1,1]', water, bonds, 8)).error !== undefined,
      `invalid GETAWAY bonds ${bonds} must be an error`,
    );
  }
  for (const [elements, coords] of [
    ['[]', '[]'],
    ['[8,1,1]', '[0,0,0]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_getaway(elements, coords, '', 8)).error !== undefined,
      `invalid GETAWAY geometry ${elements} ${coords} must be an error`,
    );
  }
});

test('Stereo analysis validates its coordinate slice', () => {
  const smiles = 'C[C@H](F)Cl';
  const conf = JSON.parse(wasm.embed(smiles, 42));
  assert(!conf.error, `stereo embed error: ${conf.error}`);
  const stereo = JSON.parse(wasm.analyze_stereo(smiles, JSON.stringify(conf.coords)));
  assert(!stereo.error, `stereo analysis error: ${stereo.error}`);
  assert(stereo.n_stereocenters === 1, 'one stereocentre');
  // Seen from the methyl, H, F and Cl turn anticlockwise (@): with H at the back,
  // Cl > F > CH3 turn clockwise, so this is R. The mirror image is S.
  assert(stereo.stereocenters[0].configuration === 'R', 'R configuration');
  const mirror = 'C[C@@H](F)Cl';
  const mirrorConf = JSON.parse(wasm.embed(mirror, 42));
  const mirrorStereo = JSON.parse(wasm.analyze_stereo(mirror, JSON.stringify(mirrorConf.coords)));
  assert(mirrorStereo.stereocenters[0].configuration === 'S', 'S configuration of the mirror image');

  const topology = JSON.parse(wasm.analyze_stereo(smiles, '[]'));
  assert(!topology.error && topology.stereocenters[0].configuration === null, 'topology-only config');

  assert(
    JSON.parse(wasm.analyze_stereo(smiles, JSON.stringify(conf.coords.slice(0, -1)))).error !== undefined,
    'truncated coords must be an error',
  );
  assert(
    JSON.parse(wasm.analyze_stereo(smiles, JSON.stringify([...conf.coords, 0]))).error !== undefined,
    'extra coords must be an error',
  );
  const nanCoords = conf.coords.slice();
  nanCoords[0] = null;
  assert(
    JSON.parse(wasm.analyze_stereo(smiles, JSON.stringify(nanCoords))).error !== undefined,
    'non-finite coords must be an error',
  );
  assert(
    JSON.parse(wasm.analyze_stereo('', '[]')).error !== undefined,
    'empty SMILES must be an error',
  );
});

test('EHT/UFF fallback reports flattened EHT fields and support', () => {
  const methane = JSON.parse(wasm.embed('C', 42));
  const elements = JSON.stringify(Array.from(methane.elements));
  const coords = JSON.stringify(methane.coords);
  const eht = JSON.parse(wasm.compute_eht_or_uff_fallback('C', elements, coords, true));
  assert(!eht.error, `EHT fallback error: ${eht.error}`);
  assert(eht.mode === 'eht' && eht.support_level === 'supported', 'EHT mode/support');
  assert(Math.abs(eht.gap - 18.660708237493097) < 1e-12, 'EHT fallback gap');
  assert(Array.isArray(eht.energies) && eht.n_electrons > 0, 'flattened EHT fields');

  const fallback = JSON.parse(wasm.compute_eht_or_uff_fallback('[Fe]', '[26]', '[0,0,0]', false));
  assert(fallback.mode === 'uff_fallback', `fallback mode ${fallback.mode}`);
  assert(fallback.support_level === 'experimental', 'fallback support level');
  assert(fallback.energy_kcal_mol === 0, 'fallback energy');
  const iron = JSON.parse(wasm.compute_eht_or_uff_fallback('[Fe]', '[26]', '[0,0,0]', true));
  assert(iron.mode === 'eht' && iron.support_level === 'experimental', 'experimental EHT mode');

  assert(
    JSON.parse(wasm.compute_eht_or_uff_fallback('[Fe]', '[]', '[]', true)).error !== undefined,
    'empty geometry must be an error',
  );
  assert(
    JSON.parse(wasm.compute_eht_or_uff_fallback('[Fe]', '[26]', '[NaN,0,0]', true)).error !== undefined,
    'non-finite geometry must be an error',
  );
});

test('compare_methods reports per-row results and rejects invalid geometry', () => {
  const methane = JSON.parse(wasm.embed('C', 42));
  const elements = JSON.stringify(Array.from(methane.elements));
  const coords = JSON.stringify(methane.coords);
  const result = JSON.parse(wasm.compare_methods('C', elements, coords, true));
  assert(!result.error, `compare_methods error: ${result.error}`);
  const rows = Object.fromEntries(result.comparisons.map((row) => [row.method, row]));
  assert(rows.uff.status === 'success', `UFF row: ${rows.uff.status}`);
  assert(Math.abs(rows.uff.energy_kcal_mol - 0.5300345157442865) < 1e-12, 'UFF energy');
  assert(rows.eht.status === 'success', `EHT row: ${rows.eht.status}`);
  assert(Math.abs(rows.eht.gap - 18.660708237493097) < 1e-12, 'EHT gap');

  assert(
    JSON.parse(wasm.compare_methods('C', '[]', '[]', true)).error !== undefined,
    'empty geometry must be a global error',
  );
  assert(
    JSON.parse(wasm.compare_methods('C', elements, '[NaN,0,0]', true)).error !== undefined,
    'non-finite coordinates must be a global error',
  );
});

test('Graph features use CIP trees and reject empty SMILES', () => {
  const benzene = JSON.parse(wasm.analyze_graph_features('c1ccccc1'));
  assert(!benzene.error, `graph features error: ${benzene.error}`);
  assert(benzene.aromaticity.aromatic_atoms.filter(Boolean).length === 6, 'benzene aromatic atoms');
  assert(benzene.aromaticity.aromatic_bonds.length === 6, 'benzene aromatic bonds');

  const duplicate = JSON.parse(wasm.analyze_graph_features('C(F)(Cl)(Cl)Br'));
  assert(
    duplicate.stereocenters.inferred_tetrahedral_centers.length === 0,
    'two identical Cl substituents are not a stereocentre',
  );
  const distinct = JSON.parse(wasm.analyze_graph_features('C(F)(Cl)(Br)I'));
  assert(
    distinct.stereocenters.inferred_tetrahedral_centers.length === 1 &&
      distinct.stereocenters.inferred_tetrahedral_centers[0] === 0,
    'four distinct substituents are a stereocentre',
  );
  const tagged = JSON.parse(wasm.analyze_graph_features('C[C@H](O)F'));
  assert(
    tagged.stereocenters.tagged_tetrahedral_centers[0] === 1 &&
      tagged.stereocenters.inferred_tetrahedral_centers[0] === 1,
    'tagged and inferred center agree',
  );

  for (const smiles of ['', '   ', 'Q']) {
    assert(
      JSON.parse(wasm.analyze_graph_features(smiles)).error !== undefined,
      `invalid graph-feature SMILES '${smiles}' must be an error`,
    );
  }
});

test('ML descriptors use aromatic flags and charges consistently', () => {
  const ethanol = JSON.parse(wasm.compute_ml_descriptors('CCO'));
  assert(!ethanol.error, `ML descriptor error: ${ethanol.error}`);
  assert(Math.abs(ethanol.molecular_weight - 46.06900000000002) < 1e-12, 'ethanol MW');
  assert(ethanol.n_aromatic === 0 && ethanol.n_rings === 0, 'ethanol topology');
  assert(Math.abs(ethanol.total_abs_charge - 0.8770485170010166) < 1e-12, 'ethanol charge sum');
  assert(Math.abs(ethanol.balaban_j - 4.1447263667447585) < 1e-12, 'ethanol Balaban');

  const benzene = JSON.parse(wasm.compute_ml_descriptors('c1ccccc1'));
  assert(benzene.n_aromatic === 6, `benzene aromatic atoms = ${benzene.n_aromatic}`);
  assert(benzene.n_rings === 1, 'benzene has one ring');
  assert(Math.abs(benzene.total_abs_charge - 0.7473192980309791) < 1e-12, 'benzene charge sum');
  assert(Math.abs(benzene.balaban_j - 3.6035674514745475) < 1e-12, 'benzene Balaban');

  const prediction = JSON.parse(wasm.predict_ml_properties('c1ccccc1'));
  assert(!prediction.error, `ML prediction error: ${prediction.error}`);
  assert(Math.abs(prediction.logp - 1.24057) < 1e-9, 'benzene logP');
  assert(Math.abs(prediction.molar_refractivity - 42.929232) < 1e-9, 'benzene MR');
  assert(Math.abs(prediction.log_solubility + 1.8458658999999997) < 1e-9, 'benzene solubility');
  assert(prediction.lipinski_violations === 0 && prediction.lipinski_passes === true, 'benzene Lipinski');

  const iron = JSON.parse(wasm.compute_ml_descriptors('[Fe]'));
  assert(!iron.error && iron.n_heavy_atoms === 1, 'iron topology survives the charge fallback');
  assert(iron.total_abs_charge === 0, 'unsupported Gasteiger element falls back to zero charge');

  for (const smiles of ['', '   ', 'Q']) {
    assert(
      JSON.parse(wasm.compute_ml_descriptors(smiles)).error !== undefined,
      `invalid descriptors SMILES '${smiles}' must be an error`,
    );
    assert(
      JSON.parse(wasm.predict_ml_properties(smiles)).error !== undefined,
      `invalid prediction SMILES '${smiles}' must be an error`,
    );
  }
});

test('CISD water spectrum and n_states validation', () => {
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const cisd = JSON.parse(wasm.compute_cisd('[8,1,1]', water, 2));
  assert(!cisd.error, `CISD error: ${cisd.error}`);
  assert(cisd.approximation === 'full', 'full CISD path');
  assert(cisd.n_csfs === 141, `CISD determinants = ${cisd.n_csfs}`);
  assert(Math.abs(cisd.correlation_energy + 0.04885002271124961) < 1e-9, 'CISD correlation');
  assert(cisd.excitations.length === 2, 'two excited states');
  const first = cisd.excitations[0];
  assert(Math.abs(first.energy - 0.4191404324575245) < 1e-9, 'first excitation energy');
  assert(Math.abs(first.energy_ev - 11.405392104191437) < 1e-9, 'first excitation eV');
  assert(Math.abs(first.wavelength_nm - 108.70664670479528) < 1e-9, 'first wavelength');
  assert(Math.abs(first.oscillator_strength - 1.9991114563340457e-27) < 1e-9, 'first oscillator');
  assert(first.dominant_transition.length === 1 && first.dominant_transition[0][0] === 4, 'transition');
  assert(first.character === 'singles' && Math.abs(first.singles_weight - 0.9643154491140016) < 1e-9, 'character');

  const many = JSON.parse(wasm.compute_cisd('[1,1]', '[0,0,0,0,0,0.74]', 999));
  assert(many.n_csfs === 4 && many.excitations.length === 3, 'n_states larger than the space returns the available states');

  for (const n of [0, -1, 1.5, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.compute_cisd('[8,1,1]', water, n)).error !== undefined,
      `invalid n_states ${n} must be an error`,
    );
  }
  assert(
    JSON.parse(wasm.compute_cisd('[2]', '[0,0,0]', 1)).error !== undefined,
    'unsupported element must be an error',
  );
  assert(
    JSON.parse(wasm.compute_cisd('[8,1,1]', '[0,0,0]', 1)).error !== undefined,
    'coordinate length mismatch must be an error',
  );
  assert(
    JSON.parse(wasm.compute_cisd('[]', '[]', 1)).error !== undefined,
    'empty geometry must be an error',
  );
});

test('Typed-array and deprecated-name aliases match canonical outputs', () => {
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const eht = JSON.parse(wasm.solve_eht('[8,1,1]', water, 1.75));
  const grid = wasm.eht_orbital_grid_typed('[8,1,1]', water, 0, 0.5);
  const fromCoefficients = wasm.eht_orbital_grid_from_coefficients_typed(
    '[8,1,1]', water, JSON.stringify(eht.coefficients), 0, 0.5,
  );
  assert(grid.length > 0 && grid.length === fromCoefficients.length, 'typed grid length');
  assert([...grid].every((value, index) => value === fromCoefficients[index]), 'typed grid parity');
  assert(wasm.eht_orbital_grid_typed('[8,1,1]', water, 0, 0).length === 0, 'invalid spacing');
  assert(
    wasm.eht_orbital_grid_typed('[8,1,1]', water, 99, 0.5).length === 0,
    'invalid MO index',
  );
  assert(
    wasm.eht_orbital_grid_from_coefficients_typed('[8,1,1]', water, '[]', 0, 0.5).length === 0,
    'empty coefficients',
  );

  assert(wasm.compute_ml_properties('CCO') === wasm.predict_ml_properties('CCO'), 'ML property alias');
  assert(
    wasm.compute_molecular_descriptors('CCO') === wasm.compute_ml_descriptors('CCO'),
    'ML descriptor alias',
  );
});

test('EHT gradient agrees with the Python surface and is translation invariant', () => {
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const g = JSON.parse(wasm.compute_eht_gradient('[8,1,1]', water));
  assert(!g.error, `EHT gradient error: ${g.error}`);
  assert(Math.abs(g.energy + 174.53896064216153) < 1e-6, 'EHT surface energy');
  assert(Math.abs(g.rms_gradient - 0.3131940435949464) < 1e-6, 'EHT RMS gradient');
  assert(Math.abs(g.max_gradient - 0.6634382205837168) < 1e-6, 'EHT max gradient');
  assert(g.gradients.length === 3, 'one gradient per atom');
  const net = [0, 1, 2].map((axis) =>
    g.gradients.reduce((sum, vector) => sum + vector[axis], 0),
  );
  for (const component of net) {
    assert(Math.abs(component) < 1e-6, `net gradient ${component}`);
  }

  for (const [elements, coords] of [
    ['[]', '[]'],
    ['[8,1]', '[0,0]'],
    ['[119]', '[0,0,0]'],
    ['[8,1,1]', '[0,0,0]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_eht_gradient(elements, coords)).error !== undefined,
      `invalid EHT gradient input ${elements} ${coords} must be an error`,
    );
  }
});

test('Geometry optimizers validate counts and reject non-finite input', () => {
  const ethanol = JSON.parse(wasm.embed('CCO', 42));
  const coords = JSON.stringify(ethanol.coords);
  const fw = JSON.parse(wasm.optimize_framework('CCO', coords, 'bfgs', 3, 0.05, 1e-6, 0.2, '', ''));
  assert(!fw.error, `framework optimizer error: ${fw.error}`);
  assert(Math.abs(fw.energy - 0.13283561584490322) < 1e-9, 'framework energy');
  assert(fw.n_iterations === 3 && fw.converged === false, 'framework iterations');
  assert(fw.positions.length === 9 && fw.forces.length === 9, 'framework atom counts');
  for (const bad of [-1, 1.5, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.optimize_framework('CCO', coords, 'bfgs', bad, 0.05, 1e-6, 0.2, '', '')).error !== undefined,
      `invalid max_iter ${bad}`,
    );
  }
  for (const [method, forceTol, fixedAtoms] of [
    ['nope', 0.05, ''],
    ['bfgs', 0, ''],
    ['bfgs', 0.05, '[-1]'],
    ['bfgs', 0.05, '[99]'],
  ]) {
    assert(
      JSON.parse(wasm.optimize_framework('CCO', coords, method, 2, forceTol, 1e-6, 0.2, fixedAtoms, '')).error !== undefined,
      `invalid framework input ${method}/${forceTol}/${fixedAtoms}`,
    );
  }

  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const eht = JSON.parse(wasm.optimize_geometry_eht('[8,1,1]', water, 3, 0.01, 1e-6, 0.05));
  assert(!eht.error, `EHT optimizer error: ${eht.error}`);
  assert(Math.abs(eht.energy + 174.56557856043523) < 1e-6, 'EHT optimized energy');
  assert(eht.n_steps === 3 && eht.converged === false, 'EHT iterations');
  assert(eht.positions.length === 3 && eht.energies.length === 4, 'EHT trajectory');
  for (const bad of [-1, 1.5, Number.NaN]) {
    assert(
      JSON.parse(wasm.optimize_geometry_eht('[8,1,1]', water, bad, 0.01, 1e-6, 0.05)).error !== undefined,
      `invalid max_steps ${bad}`,
    );
  }
  for (const [elements, coords, step] of [
    ['[0,1,1]', water, 0.05],
    ['[-1,1,1]', water, 0.05],
    ['[300,1,1]', water, 0.05],
    ['[8,1,1]', '[0,0,0]', 0.05],
    ['[8,1,1]', water, 0],
  ]) {
    assert(
      JSON.parse(wasm.optimize_geometry_eht(elements, coords, 2, 0.01, 1e-6, step)).error !== undefined,
      `invalid EHT optimizer input ${elements}/${coords}/${step}`,
    );
  }
});

test('Population analysis reports Mulliken/Löwdin and odd-electron frontier', () => {
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const pop = JSON.parse(wasm.compute_population('[8,1,1]', water));
  assert(!pop.error, `population error: ${pop.error}`);
  assert(pop.num_atoms === 3, 'three atoms');
  assert(Math.abs(pop.mulliken_charges[0] + 0.8804282055563801) < 1e-9, 'Mulliken O');
  assert(Math.abs(pop.mulliken_charges[1] - 0.4402141027781873) < 1e-9, 'Mulliken H');
  assert(Math.abs(pop.lowdin_charges[0] + 0.6935431965276626) < 1e-9, 'Löwdin O');
  assert(Math.abs(pop.lowdin_charges[1] - 0.34677159826382586) < 1e-9, 'Löwdin H');
  assert(Math.abs(pop.total_charge_mulliken) < 1e-9, 'Mulliken charge conservation');
  assert(Math.abs(pop.total_charge_lowdin) < 1e-9, 'Löwdin charge conservation');
  assert(pop.charge_conservation_error < 1e-9, 'charge error');
  assert(Math.abs(pop.homo_energy + 14.800000000000024) < 1e-9, 'HOMO');
  assert(Math.abs(pop.lumo_energy + 0.2611896622853143) < 1e-9, 'LUMO');
  assert(Math.abs(pop.gap - 14.538810337714697) < 1e-9, 'gap');

  const eht = JSON.parse(wasm.solve_eht('[5]', '[0,0,0]', 1.75));
  const boron = JSON.parse(wasm.compute_population('[5]', '[0,0,0]'));
  assert(eht.n_electrons === 3, 'boron has three valence electrons');
  assert(Math.abs(boron.homo_energy - eht.homo_energy) < 1e-12, 'odd-electron HOMO');
  assert(Math.abs(boron.lumo_energy - eht.lumo_energy) < 1e-12, 'odd-electron LUMO');
  assert(Math.abs(boron.gap - eht.gap) < 1e-12, 'odd-electron gap');

  for (const [elements, coords] of [
    ['[8,1]', '[0,0]'],
    ['[]', '[]'],
    ['[2]', '[0,0,0]'],
    ['[8,1,1]', '[0,0,0]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_population(elements, coords)).error !== undefined,
      `invalid population input ${elements} ${coords} must be an error`,
    );
  }
});

test('EEQ charges and energy validate total charge and geometry', () => {
  if (typeof wasm.compute_eeq_charges !== 'function') {
    console.log('    EEQ feature not built; skipping');
    return;
  }
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const charges = JSON.parse(wasm.compute_eeq_charges('[8,1,1]', water, 0));
  assert(!charges.error, `EEQ error: ${charges.error}`);
  assert(Math.abs(charges.charges[0] + 0.5460852203904293) < 1e-12, 'EEQ O charge');
  assert(Math.abs(charges.charges[1] - 0.2730426101952145) < 1e-12, 'EEQ H charge');
  assert(Math.abs(charges.total_charge) < 1e-12, 'EEQ neutrality');
  const energy = JSON.parse(wasm.compute_eeq_energy('[8,1,1]', water, 0));
  assert(!energy.error, `EEQ energy error: ${energy.error}`);
  assert(Math.abs(energy.electrostatic_energy + 3.259414245503457) < 1e-9, 'EEQ energy');
  for (const q of [1.0, -1.0]) {
    const charged = JSON.parse(wasm.compute_eeq_charges('[8,1,1]', water, q));
    const sum = charged.charges.reduce((a, b) => a + b, 0);
    assert(Math.abs(sum - q) < 1e-12, `EEQ total charge ${q}`);
  }
  for (const q of [Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.compute_eeq_charges('[8,1,1]', water, q)).error !== undefined,
      `invalid EEQ total charge ${q} must be an error`,
    );
    assert(
      JSON.parse(wasm.compute_eeq_energy('[8,1,1]', water, q)).error !== undefined,
      `invalid EEQ energy total charge ${q} must be an error`,
    );
  }
  for (const [elements, coords] of [
    ['[]', '[]'],
    ['[8,1,1]', '[0,0,0]'],
    ['[0]', '[0,0,0]'],
    ['[87]', '[0,0,0]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_eeq_charges(elements, coords, 0)).error !== undefined,
      `invalid EEQ charges geometry ${elements} ${coords} must be an error`,
    );
    assert(
      JSON.parse(wasm.compute_eeq_energy(elements, coords, 0)).error !== undefined,
      `invalid EEQ energy geometry ${elements} ${coords} must be an error`,
    );
  }
});

test('D4 dispersion validates config and reports water terms', () => {
  if (typeof wasm.compute_d4_energy !== 'function') {
    console.log('    D4 feature not built; skipping');
    return;
  }
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const d4 = JSON.parse(wasm.compute_d4_energy('[8,1,1]', water, 1.0, 0.95, 0.45, 4.0, false));
  assert(!d4.error, `D4 error: ${d4.error}`);
  assert(Math.abs(d4.e2_body + 0.00035654274698183484) < 1e-15, 'D4 two-body');
  assert(d4.e3_body === 0.0, 'D4 three-body off');
  assert(Math.abs(d4.total_kcal_mol + 0.22373395163958412) < 1e-12, 'D4 kcal');
  assert(d4.coordination_numbers.length === 3, 'three coordination numbers');

  const atm = JSON.parse(wasm.compute_d4_energy('[8,1,1]', water, 1.0, 0.95, 0.45, 4.0, true));
  assert(Math.abs(atm.e3_body - 1.5051867516949722e-10) < 1e-18, 'D4 ATM');
  assert(Math.abs(atm.total_kcal_mol + 0.22373385718768943) < 1e-12, 'D4 ATM kcal');

  for (const [s6, s8, a1, a2] of [
    [Number.NaN, 0.95, 0.45, 4.0],
    [-1, 0.95, 0.45, 4.0],
    [1, Number.POSITIVE_INFINITY, 0.45, 4.0],
    [1, 0.95, Number.NaN, 4.0],
    [1, 0.95, 0.45, -1],
  ]) {
    assert(
      JSON.parse(wasm.compute_d4_energy('[8,1,1]', water, s6, s8, a1, a2, false)).error !== undefined,
      `invalid D4 config ${s6},${s8},${a1},${a2} must be an error`,
    );
  }
  for (const [elements, coords] of [
    ['[]', '[]'],
    ['[8,1,1]', '[0,0,0]'],
    ['[0]', '[0,0,0]'],
    ['[119]', '[0,0,0]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_d4_energy(elements, coords, 1, 0.95, 0.45, 4, false)).error !==
        undefined,
      `invalid D4 geometry ${elements} ${coords} must be an error`,
    );
  }
});

test('Empirical pKa sites distinguish pyrrole, pyridinium and false positives', () => {
  const acetic = JSON.parse(wasm.compute_empirical_pka('CC(=O)O'));
  assert(!acetic.error, `empirical pKa error: ${acetic.error}`);
  assert(acetic.acidic_sites.length === 1, 'one carboxylic acid site');
  assert(acetic.acidic_sites[0].environment === 'carboxylic_acid_oxygen', 'carboxylic environment');
  assert(Math.abs(acetic.acidic_sites[0].estimated_pka - 5.463) < 1e-3, 'acetic pKa');
  assert(acetic.basic_sites.length === 0, 'no basic site in acetic acid');

  const pyrrole = JSON.parse(wasm.compute_empirical_pka('c1cc[nH]c1'));
  assert(
    pyrrole.acidic_sites.length === 1 &&
      pyrrole.acidic_sites[0].environment === 'pyrrole_like_nitrogen',
    'pyrrole N-H is acidic',
  );
  assert(pyrrole.basic_sites.length === 0, 'pyrrole N-H is not basic');
  assert(Math.abs(pyrrole.acidic_sites[0].estimated_pka - 16.441) < 1e-3, 'pyrrole pKa');

  const imidazole = JSON.parse(wasm.compute_empirical_pka('c1cnc[nH]1'));
  assert(
    imidazole.acidic_sites.length === 1 && imidazole.basic_sites.length === 1,
    'imidazole has one acid and one base',
  );
  assert(imidazole.basic_sites[0].environment === 'aromatic_nitrogen', 'imidazole basic N');

  const aniline = JSON.parse(wasm.compute_empirical_pka('Nc1ccccc1'));
  assert(
    aniline.acidic_sites.length === 0 &&
      aniline.basic_sites.length === 1 &&
      aniline.basic_sites[0].environment === 'aniline_like',
    'aniline is a weak base',
  );

  const pyridinium = JSON.parse(wasm.compute_empirical_pka('c1cc[nH+]cc1'));
  assert(
    pyridinium.acidic_sites.length === 1 &&
      pyridinium.acidic_sites[0].environment === 'pyridinium_like',
    'pyridinium is an acid',
  );
  assert(pyridinium.basic_sites.length === 0, 'pyridinium is not a base');

  for (const smiles of [
    'C[N+](C)(C)C',
    'O=[N+]([O-])c1ccccc1',
    'CC(=O)N',
    'CC(=O)Nc1ccccc1',
    'C',
  ]) {
    const result = JSON.parse(wasm.compute_empirical_pka(smiles));
    assert(result.acidic_sites.length === 0, `${smiles} has a false acidic site`);
    assert(result.basic_sites.length === 0, `${smiles} has a false basic site`);
  }

  for (const smiles of ['Q', '', '   ', 'C1CC']) {
    assert(
      JSON.parse(wasm.compute_empirical_pka(smiles)).error !== undefined,
      `invalid SMILES '${smiles}' must be an error`,
    );
  }
});

test('pKa and redox bindings expose relative and absolute cycles', () => {
  const acid = 'CC(=O)O';
  const base = 'CC(=O)[O-]';
  const absolute = JSON.parse(wasm.compute_pka(acid, base, 'uhf'));
  assert(Number.isFinite(absolute.pka), `absolute pKa = ${absolute.pka}`);
  assert(Math.abs(absolute.pka - 98.11074539953285) < 1e-6, 'absolute pKa value');
  assert(Math.abs(absolute.delta_g_kcal_mol - 133.8472913147125) < 1e-6, 'absolute pKa delta G');
  assert(absolute.relative === false, 'absolute cycle');
  const relative = JSON.parse(
    wasm.compute_pka_relative(acid, base, acid, base, 4.76, 'uhf'),
  );
  assert(Math.abs(relative.pka - 4.76) < 1e-12, `relative pKa = ${relative.pka}`);
  assert(relative.relative === true, 'relative flag');
  assert(relative.reference && relative.reference.pka === 4.76, 'reference summary');
  assert(Number.isFinite(relative.reference.delta_g_kcal_mol), 'reference delta G');

  const shifted = JSON.parse(
    wasm.compute_pka_relative(acid, base, acid, base, 9.76, 'uhf'),
  );
  assert(Math.abs(shifted.pka - 9.76) < 1e-12, `shifted reference pKa = ${shifted.pka}`);

  const tfa = JSON.parse(
    wasm.compute_pka_relative(
      'FC(F)(F)C(=O)O',
      'FC(F)(F)C(=O)[O-]',
      acid,
      base,
      4.76,
      'uhf',
    ),
  );
  assert(
    Math.abs(tfa.pka - 1.2867648810432772) < 1e-9,
    `TFA relative pKa = ${tfa.pka}`,
  );
  assert(tfa.reference.pka === 4.76 && Number.isFinite(tfa.reference.delta_g_kcal_mol), 'TFA reference');

  for (const [badAcid, badBase] of [
    ['', base],
    [acid, '   '],
  ]) {
    assert(
      JSON.parse(wasm.compute_pka_relative(badAcid, badBase, acid, base, 4.76, 'uhf')).error !== undefined,
      'empty target SMILES must be an error',
    );
  }
  assert(
    JSON.parse(wasm.compute_pka_relative(acid, base, '', base, 4.76, 'uhf')).error !== undefined,
    'empty reference acid must be an error',
  );
  assert(
    JSON.parse(wasm.compute_pka_relative(acid, base, acid, base, Number.POSITIVE_INFINITY, 'uhf')).error !== undefined,
    'non-finite reference pKa must be an error',
  );

  const redox = JSON.parse(wasm.compute_redox_potential(acid, base, 1, 'uhf'));
  assert(Math.abs(redox.absolute_potential_v + 17.524640749156482) < 1e-6, 'absolute redox potential');
  assert(Math.abs(redox.potential_vs_reference_v + 21.964640749156484) < 1e-6, 'SHE-relative redox potential');
  assert(
    Math.abs(redox.absolute_potential_v - redox.potential_vs_reference_v - 4.44) < 1e-12,
    'absolute potential differs from the SHE-relative one by exactly 4.44 V',
  );
  const relativeRedox = JSON.parse(
    wasm.compute_redox_potential_relative(acid, base, 1, acid, base, 0.0, 'uhf'),
  );
  assert(Math.abs(relativeRedox.potential_vs_reference_v) < 1e-12, 'self reference');
  assert(relativeRedox.reference && relativeRedox.reference.potential_v === 0, 'redox reference summary');
  assert(Number.isFinite(relativeRedox.reference.delta_g_kcal_mol), 'redox reference delta G');

  const shiftedRedox = JSON.parse(
    wasm.compute_redox_potential_relative(acid, base, 1, acid, base, 0.5, 'uhf'),
  );
  assert(Math.abs(shiftedRedox.potential_vs_reference_v - 0.5) < 1e-12, 'shifted reference potential');
  assert(shiftedRedox.reference.potential_v === 0.5, 'shifted reference summary');

  for (const n of [-1, 0, 5, 1.5, Number.NaN]) {
    assert(
      JSON.parse(wasm.compute_redox_potential(acid, base, n, 'uhf')).error !== undefined,
      `absolute n_electrons ${n} must be an error`,
    );
    assert(
      JSON.parse(
        wasm.compute_redox_potential_relative(acid, base, n, acid, base, 0.0, 'uhf'),
      ).error !== undefined,
      `relative n_electrons ${n} must be an error`,
    );
  }
  assert(
    JSON.parse(
      wasm.compute_redox_potential_relative(acid, base, 1, '', base, 0.0, 'uhf'),
    ).error !== undefined,
    'empty reference oxidised SMILES must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_redox_potential_relative(acid, base, 1, acid, base, Number.POSITIVE_INFINITY, 'uhf'),
    ).error !== undefined,
    'non-finite reference potential must be an error',
  );
  assert(
    JSON.parse(wasm.compute_pka(acid, base, 'foo')).error !== undefined,
    'unknown method must be an error',
  );
  assert(
    JSON.parse(wasm.compute_redox_potential(acid, base, 0, 'uhf')).error !== undefined,
    'zero electrons must be an error',
  );
  assert(
    JSON.parse(wasm.compute_pka_relative(acid, base, acid, base, Number.NaN, 'uhf')).error !== undefined,
    'non-finite reference pKa must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_redox_potential_relative(acid, base, 1, acid, base, Number.NaN, 'uhf'),
    ).error !== undefined,
    'non-finite reference potential must be an error',
  );
  assert(
    JSON.parse(wasm.compute_pka('Q', base, 'uhf')).error !== undefined,
    'invalid SMILES must be an error',
  );
  assert(
    Number.isFinite(JSON.parse(wasm.compute_pka(acid, base, 'xtb')).pka),
    'xTB must accept the charged conjugate base',
  );
  const calibrated = JSON.parse(wasm.compute_calibrated_pka(acid, base));
  assert(calibrated.acid_class === 'carboxylic_acid', 'calibration class');
  assert(Math.abs(calibrated.pka - 4.76) < 1, `calibrated acetic acid: ${calibrated.pka}`);
  assert(
    JSON.parse(wasm.compute_calibrated_pka('CCO', 'CC[O-]')).error !== undefined,
    'a class without calibration must be an error',
  );
});

test('EPR, MP2 and XPS bindings report the expected scales', () => {
  const epr = JSON.parse(wasm.compute_epr_hyperfine('[1]', '[0,0,0]', 1, 0, 2));
  assert(Math.abs(epr.entries[0].a_iso_mhz - 1420.405751) < 1e-6, 'H hyperfine');
  assert(
    JSON.parse(wasm.compute_epr_hyperfine('[1]', '[0,0,0]', 6, 0, 2)).error !== undefined,
    'unknown nucleus must be an error',
  );
  for (const args of [
    ['[1]', '[0,0,0]', 256, 0, 2],
    ['[1]', '[0,0,0]', 999, 0, 2],
    ['[1]', '[0,0,0]', 1, 1, 2],
    ['[1]', '[0,0,0]', 1, 0, 0],
    ['[1]', '[0,0,0]', 1, 0, 1],
    ['[1]', '[0,0,0,1]', 1, 0, 2],
    ['[1]', '[NaN,0,0]', 1, 0, 2],
  ]) {
    assert(JSON.parse(wasm.compute_epr_hyperfine(...args)).error !== undefined, 'invalid EPR input');
  }

  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const mp2 = JSON.parse(wasm.compute_mp2_energy('[8,1,1]', water));
  assert(Math.abs(mp2.hf_energy_hartree + 74.96297768393549) < 1e-9, 'HF energy');
  assert(
    Math.abs(mp2.correlation_energy_hartree + 0.03552066349518875) < 1e-9,
    'MP2 correlation',
  );
  assert(Math.abs(mp2.correlation_energy_kcal_mol + 22.28955286823825) < 1e-9, 'MP2 kcal');
  assert(Math.abs(mp2.total_energy_hartree + 74.99849834743068) < 1e-9, 'MP2 total');
  assert(mp2.n_basis === 7 && mp2.n_occupied === 5 && mp2.n_virtual === 2, 'MP2 dimensions');
  for (const [elements, coords] of [
    ['[2]', '[0,0,0]'],
    ['[]', '[]'],
    ['[8,1,1]', '[0,0]'],
    ['[8,1,1]', '[NaN,0,0,0.9572,0,0,-0.239987,0.927297,0]'],
    ['[6,1,1,1]', '[0,0,0,1.09,0,0,-0.36,1.03,0,-0.36,-0.52,0.89]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_mp2_energy(elements, coords)).error !== undefined,
      `invalid MP2 input ${elements} ${coords} must be an error`,
    );
  }

  const methane = '[0,0,0,0.629,0.629,0.629,0.629,-0.629,-0.629,-0.629,0.629,-0.629,-0.629,-0.629,0.629]';
  const xps = JSON.parse(
    wasm.compute_xps_binding_energies('[6,1,1,1,1]', methane, '[6]', 0, 1),
  );
  assert(xps.bindings.length === 1, `XPS bindings = ${xps.bindings.length}`);
  assert(
    xps.bindings[0].binding_energy_ev > 200 && xps.bindings[0].binding_energy_ev < 400,
    `C 1s = ${xps.bindings[0].binding_energy_ev}`,
  );
  assert(
    JSON.parse(
      wasm.compute_xps_binding_energies('[6,1,1,1,1]', methane, '[92]', 0, 1),
    ).error !== undefined,
    'empty selection must be an error',
  );
  for (const args of [
    ['[6,1,1,1,1]', methane, '[]', 0, 1],
    ['[6,1,1,1,1]', methane, '[6]', 0, 0],
    ['[6,1,1,1,1]', methane, '[6]', 1, 1],
    ['[]', '[]', '', 0, 1],
    ['[6,1,1,1,1]', methane.slice(0, -2), '[6]', 0, 1],
    ['[6,1,1,1,1]', methane.replace('0,0,0', 'NaN,0,0'), '[6]', 0, 1],
  ]) {
    assert(
      JSON.parse(wasm.compute_xps_binding_energies(...args)).error !== undefined,
      'invalid XPS input must be an error',
    );
  }
});

test('GCMC empty box matches the ideal gas', () => {
  const framework = JSON.stringify({
    cell: { lattice: [[10, 0, 0], [0, 10, 0], [0, 0, 10]] },
    atoms: [],
  });
  const guest = JSON.stringify({ epsilon_kcal_mol: 0, sigma_angstrom: 3, charge: 0 });
  const config = JSON.stringify({
    temperature_k: 300,
    pressures_bar: [1],
    equilibration_steps: 50000,
    production_steps: 200000,
    sample_interval: 20,
  });
  const result = JSON.parse(wasm.compute_gcmc_isotherm(framework, guest, config));
  const ideal = 1e5 * 1e-27 / (1.380649e-23 * 300);
  const loading = result.points[0].mean_loading;
  assert(Math.abs(loading - ideal) / ideal < 0.15, `loading = ${loading}, ideal = ${ideal}`);
  assert(result.points[0].n_samples === 10000, 'sample count');
  assert(
    JSON.parse(wasm.compute_gcmc_isotherm('notjson', guest, config)).error !== undefined,
    'invalid framework must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_gcmc_isotherm(
        framework,
        JSON.stringify({ epsilon_kcal_mol: 0, sigma_angstrom: 0, charge: 0 }),
        config,
      ),
    ).error !== undefined,
    'zero sigma must be an error',
  );
  for (const bad of [
    { pressures_bar: [] },
    { temperature_k: 0 },
    { equilibration_steps: 0 },
    { production_steps: 0 },
    { translation_probability: 1.5 },
    { cutoff_angstrom: 0 },
    { max_guests: 0 },
    { sample_interval: 0 },
  ]) {
    assert(
      JSON.parse(
        wasm.compute_gcmc_isotherm(
          framework,
          guest,
          JSON.stringify({ ...JSON.parse(config), ...bad }),
        ),
      ).error !== undefined,
      'invalid GCMC config must be an error',
    );
  }
});

test('Reaction-network discovery validates deserialized rules', () => {
  const config = {
    initial_species: ['C'],
    rules: [{
      name: 'C1', reactants: ['C'], products: ['CC'],
      barrier_ev: 0.05, prefactor_s_inv: 1e12,
    }],
    max_depth: 2,
    max_species: 10,
  };
  const network = JSON.parse(wasm.discover_reaction_network(JSON.stringify(config)));
  assert(network.species.length === 2, `species = ${network.species.length}`);
  assert(
    JSON.stringify(JSON.parse(wasm.discover_template_network(JSON.stringify(config)))) ===
      JSON.stringify(network),
    'discover_template_network alias',
  );
  assert(network.edges[0].barrier_ev === 0.05, 'barrier');
  for (const rule of [
    { ...config.rules[0], barrier_ev: -1 },
    { ...config.rules[0], reactants: [] },
    { ...config.rules[0], products: [] },
    { ...config.rules[0], prefactor_s_inv: 0 },
    { ...config.rules[0], reactants: [''] },
    { ...config.rules[0], products: ['   '] },
  ]) {
    const result = JSON.parse(
      wasm.discover_reaction_network(JSON.stringify({ ...config, rules: [rule] })),
    );
    assert(result.error !== undefined, 'invalid rule must be an error');
  }
  for (const trouble of [
    { initial_species: [] },
    { rules: [] },
    { max_depth: 0 },
    { max_species: 0 },
    { initial_species: [''] },
    { rules: [config.rules[0], config.rules[0]] },
    { max_depth: 65 },
    { max_species: 100001 },
  ]) {
    assert(
      JSON.parse(
        wasm.discover_reaction_network(JSON.stringify({ ...config, ...trouble })),
      ).error !== undefined,
      'invalid network config must be an error',
    );
  }
  for (const badRule of [
    { reactants: ['Q'] },
    { products: ['Q'] },
  ]) {
    assert(
      JSON.parse(
        wasm.discover_reaction_network(
          JSON.stringify({
            ...config,
            rules: [{ ...config.rules[0], ...badRule }],
          }),
        ),
      ).error !== undefined,
      'invalid SMILES in a rule must be an error',
    );
  }
  for (const fn of ['discover_reaction_network', 'discover_template_network']) {
    assert(
      JSON.parse(wasm[fn]('notjson')).error !== undefined,
      `${fn} invalid JSON must be an error`,
    );
  }
});

test('Raman, VCD and ROA report finite modes', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const raman = JSON.parse(
    wasm.compute_raman_spectrum('O', '[8,1,1]', water, 0.01),
  );
  assert(raman.modes.length === 3, `Raman modes = ${raman.modes.length}`);
  assert(
    Math.abs(raman.modes[0].frequency_cm1 - 1539.5722) < 0.05,
    'Raman frequency',
  );
  assert(
    Math.abs(raman.modes[0].activity - 8.8933) < 0.01,
    'Raman activity',
  );
  assert(
    JSON.parse(wasm.compute_raman_spectrum('O', '[8,1,1]', water, 0)).error !== undefined,
    'zero step must be an error',
  );
  for (const step of [-0.01, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.compute_raman_spectrum('O', '[8,1,1]', water, step)).error !== undefined,
      'invalid Raman step must be an error',
    );
  }
  assert(
    JSON.parse(wasm.compute_raman_spectrum('not_a_smiles', '[8,1,1]', water, 0.01)).error !== undefined,
    'invalid Raman SMILES must be an error',
  );

  const vcd = JSON.parse(wasm.compute_vcd_spectrum('O', '[8,1,1]', water, 1.0));
  assert(vcd.modes.length === 3, `VCD modes = ${vcd.modes.length}`);
  assert(vcd.modes.every((m) => Number.isFinite(m.rotational_strength)), 'VCD finite');
  const roa = JSON.parse(wasm.compute_roa_spectrum('O', '[8,1,1]', water, 1.0));
  assert(roa.modes.length === 3, `ROA modes = ${roa.modes.length}`);
  assert(roa.modes.every((m) => Number.isFinite(m.circular_intensity)), 'ROA finite');
  assert(
    JSON.parse(wasm.compute_vcd_spectrum('O', '[8,1,1]', water, -1)).error !== undefined,
    'negative minimum frequency must be an error',
  );
  for (const frequency of [-1, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.compute_vcd_spectrum('O', '[8,1,1]', water, frequency)).error !== undefined,
      'invalid VCD frequency must be an error',
    );
    assert(
      JSON.parse(wasm.compute_roa_spectrum('O', '[8,1,1]', water, frequency)).error !== undefined,
      'invalid ROA frequency must be an error',
    );
  }
  assert(
    JSON.parse(wasm.compute_vcd_spectrum('not_a_smiles', '[8,1,1]', water, 1)).error !== undefined,
    'invalid VCD SMILES must be an error',
  );
  assert(
    JSON.parse(wasm.compute_roa_spectrum('not_a_smiles', '[8,1,1]', water, 1)).error !== undefined,
    'invalid ROA SMILES must be an error',
  );
});

test('QM/MM mechanical embedding reports its decomposition', () => {
  const system = JSON.stringify({
    qm_elements: [8, 1, 1],
    qm_positions: [[0, 0, 0], [0.9572, 0, 0], [-0.239987, 0.927297, 0]],
    mm_elements: [8],
    mm_positions: [[0, 0, 5]],
    mm_charges: [-0.5],
  });
  const result = JSON.parse(wasm.compute_qmmm_energy(system, '{}'));
  assert(
    Math.abs(result.qm_energy_kcal_mol + 47039.97870065027) < 1e-9,
    `QM energy = ${result.qm_energy_kcal_mol}`,
  );
  assert(
    Math.abs(result.qm_mm_energy_kcal_mol - 0.21693176554652638) < 1e-9,
    `QM-MM = ${result.qm_mm_energy_kcal_mol}`,
  );
  const total =
    result.qm_energy_kcal_mol + result.qm_mm_energy_kcal_mol + result.mm_mm_energy_kcal_mol;
  assert(Math.abs(result.total_energy_kcal_mol - total) < 1e-9, 'total decomposition');
  const coincident = JSON.stringify({
    qm_elements: [8, 1, 1],
    qm_positions: [[0, 0, 0], [0.9572, 0, 0], [-0.239987, 0.927297, 0]],
    mm_elements: [8],
    mm_positions: [[0, 0, 0]],
    mm_charges: [-0.5],
  });
  assert(
    JSON.parse(wasm.compute_qmmm_energy(coincident, '{}')).error !== undefined,
    'coincident charges must be an error',
  );
  assert(
    JSON.parse(wasm.compute_qmmm_energy('notjson', '{}')).error !== undefined,
    'invalid system JSON must be an error',
  );
});

test('Free-energy estimators recover a constant offset', () => {
  const samples = JSON.stringify([
    { origin_state: 0, reduced_potentials: [0, 1.5] },
    { origin_state: 1, reduced_potentials: [0, 1.5] },
  ]);
  for (const estimator of ['fep', 'bar', 'mbar']) {
    const result = JSON.parse(wasm.estimate_free_energy(samples, estimator, '{}'));
    assert(result.estimator === estimator, `estimator = ${result.estimator}`);
    assert(
      Math.abs(result.delta_f_kbt[1] - 1.5) < 1e-12,
      `delta_f = ${result.delta_f_kbt[1]}`,
    );
    assert(
      Math.abs(result.delta_g_kcal_mol[1] - 0.888727424570645) < 1e-12,
      'delta_g conversion',
    );
  }
  assert(
    JSON.parse(wasm.estimate_free_energy('[]', 'mbar', '{}')).error !== undefined,
    'empty samples must be an error',
  );
  assert(
    JSON.parse(wasm.estimate_free_energy(samples, 'foo', '{}')).error !== undefined,
    'unknown estimator must be an error',
  );
  assert(
    JSON.parse(wasm.estimate_free_energy(samples, 'mbar', '{"n_states":3}')).error !== undefined,
    'wrong state count must be an error',
  );
  for (const config of [
    { tolerance: 0 },
    { max_iterations: 0 },
    { n_states: 1 },
    { temperature_k: 0 },
  ]) {
    assert(
      JSON.parse(wasm.estimate_free_energy(samples, 'mbar', JSON.stringify(config))).error !== undefined,
      'invalid free-energy config must be an error',
    );
  }
  for (const bad of [
    '[]',
    '[{"origin_state":0,"reduced_potentials":[0,1.5]}]',
    '[{"origin_state":0,"reduced_potentials":[0,null]}]',
    '[{"origin_state":2,"reduced_potentials":[0,1.5]}]',
    '[{"origin_state":0,"reduced_potentials":[0]}]',
  ]) {
    assert(
      JSON.parse(wasm.estimate_free_energy(bad, 'mbar', '{}')).error !== undefined,
      'invalid samples must be an error',
    );
  }
});

test('Metadynamics and OPES run the requested steps', () => {
  const coords = JSON.stringify(JSON.parse(wasm.embed('CCO', 42)).coords);
  const meta = JSON.parse(
    wasm.run_uff_metadynamics('CCO', coords, JSON.stringify({ max_steps: 200, seed: 42 })),
  );
  assert(meta.steps === 200, `meta steps = ${meta.steps}`);
  assert(meta.cv_trace.length === 201, `meta trace = ${meta.cv_trace.length}`);
  assert(meta.gaussians.length === 3, `meta gaussians = ${meta.gaussians.length}`);
  assert(meta.final_coords.length === 27, 'meta final coords');
  assert(meta.free_energy.values.every(Number.isFinite), 'meta finite');

  const opes = JSON.parse(
    wasm.run_uff_opes('CCO', coords, JSON.stringify({ max_steps: 200, seed: 42 })),
  );
  assert(opes.steps === 200, `opes steps = ${opes.steps}`);
  assert(opes.cv_trace.length === 201, `opes trace = ${opes.cv_trace.length}`);
  assert(opes.kernels.length === 2, `opes kernels = ${opes.kernels.length}`);
  assert(opes.free_energy.values.every(Number.isFinite), 'opes finite');

  assert(
    JSON.parse(
      wasm.run_uff_metadynamics('CCO', coords, JSON.stringify({ max_steps: 0 })),
    ).error !== undefined,
    'zero steps must be an error',
  );
  assert(
    JSON.parse(
      wasm.run_uff_metadynamics('CCO', coords, JSON.stringify({ sigma: 0 })),
    ).error !== undefined,
    'zero sigma must be an error',
  );
  assert(
    JSON.parse(
      wasm.run_uff_metadynamics('CCO', coords, JSON.stringify({ bias_factor: 1 })),
    ).error !== undefined,
    'bias_factor 1 must be an error',
  );
  for (const patch of [
    { temperature_k: 0 },
    { grid_bins: 1 },
    { trace_stride: 0 },
    { cv: { kind: 'distance', i: 0, j: 99 } },
  ]) {
    assert(
      JSON.parse(wasm.run_uff_metadynamics('CCO', coords, JSON.stringify(patch))).error !== undefined,
      'invalid metadynamics config must be an error',
    );
    assert(
      JSON.parse(wasm.run_uff_opes('CCO', coords, JSON.stringify(patch))).error !== undefined,
      'invalid OPES config must be an error',
    );
  }
  assert(
    JSON.parse(wasm.run_uff_metadynamics('CCO', coords.slice(0, -2), '{}')).error !== undefined,
    'invalid coordinate count must be an error',
  );
});

test('HF-3c custom configuration validates and returns finite terms', () => {
  const water = JSON.parse(wasm.embed('O', 42));
  const elements = JSON.stringify(water.elements);
  const coords = JSON.stringify(water.coords);

  const custom = JSON.parse(wasm.compute_hf3c_custom(elements, coords, 300, 0, true));
  assert(custom.converged === true, 'water converges');
  assert(custom.scf_iterations === 10, `SCF iterations = ${custom.scf_iterations}`);
  assert(custom.n_basis === 7 && custom.n_electrons === 10, 'basis/electrons');
  assert(Math.abs(custom.energy - -74.96969139078661) < 1e-10, 'total energy');
  assert(Math.abs(custom.hf_energy - -74.96293224449488) < 1e-10, 'HF energy');
  assert(
    Math.abs(
      custom.energy -
        (custom.hf_energy + custom.d3_energy + custom.gcp_energy + custom.srb_energy),
    ) < 1e-12,
    'correction decomposition',
  );
  assert(custom.cis === null, 'n_cis_states=0 skips CIS');
  assert(custom.orbital_energies.length === 7, 'orbital count');
  assert(custom.orbital_energies.every(Number.isFinite), 'finite orbitals');
  assert(custom.mulliken_charges.length === 3, 'Mulliken count');

  const defaultResult = JSON.parse(wasm.compute_hf3c(elements, coords));
  assert(defaultResult.energy === custom.energy, 'default corrections agree');
  assert(defaultResult.cis && defaultResult.cis.excitations.length >= 1, 'default CIS');

  for (const [maxScf, nCis] of [
    [0, 0],
    [-1, 0],
    [1.5, 0],
    [Number.NaN, 0],
    [300, -1],
    [300, 1.5],
    [300, Number.NaN],
  ]) {
    assert(
      JSON.parse(wasm.compute_hf3c_custom(elements, coords, maxScf, nCis, true)).error !== undefined,
      `invalid HF-3c config ${maxScf}/${nCis}`,
    );
  }

  const radical = JSON.stringify([0, 0, 0, 1, 0, 0, -0.5, 0.8, 0, -0.5, -0.8, 0]);
  assert(
    JSON.parse(wasm.compute_hf3c_custom('[6,1,1,1]', radical, 300, 0, true)).error !== undefined,
    'odd electron count is rejected',
  );
  for (const badElements of ['[0]', '[119]', '[2]']) {
    assert(
      JSON.parse(wasm.compute_hf3c_custom(badElements, '[0,0,0]', 300, 0, true)).error !== undefined,
      `unsupported/invalid element ${badElements}`,
    );
  }
  assert(
    JSON.parse(wasm.compute_hf3c_custom(elements, '[0,0]', 300, 0, true)).error !== undefined,
    'coordinate length mismatch',
  );
});

test('Correlated reweighting reports block errors and validates input', () => {
  const trace = [
    { step: 0, cv: 0.0, potential_kcal_mol: 0.0, bias_kcal_mol: 0.0 },
    { step: 1, cv: 0.5, potential_kcal_mol: 0.0, bias_kcal_mol: 0.0 },
    { step: 2, cv: 1.0, potential_kcal_mol: 0.0, bias_kcal_mol: 0.0 },
  ];
  const config = {
    grid_min: 0.0,
    grid_max: 1.0,
    grid_bins: 3,
    temperature_k: 300.0,
    block_size: 2,
  };
  const traceJson = JSON.stringify(trace);
  const configJson = JSON.stringify(config);
  const result = JSON.parse(wasm.reweight_free_energy_correlated(traceJson, configJson));
  assert(result.n_blocks === 2 && result.block_size === 2, 'block metadata');
  assert(JSON.stringify(result.surface.values) === '[0,0,0]', 'flat surface');
  assert(result.standard_error.length === 3, 'per-bin errors');
  assert(
    result.standard_error.every((error) => Math.abs(error - 0.596161277592249) < 1e-12),
    'block standard error',
  );
  const surface = JSON.parse(wasm.reweight_free_energy(traceJson, configJson));
  assert(JSON.stringify(result.surface) === JSON.stringify(surface), 'same surface');

  for (const bad of [
    { ...config, grid_bins: 1 },
    { ...config, temperature_k: 0 },
    { ...config, block_size: 0 },
    { ...config, grid_min: 1, grid_max: 0 },
  ]) {
    const badJson = JSON.stringify(bad);
    assert(
      JSON.parse(wasm.reweight_free_energy(traceJson, badJson)).error !== undefined,
      'invalid reweight config',
    );
    assert(
      JSON.parse(wasm.reweight_free_energy_correlated(traceJson, badJson)).error !== undefined,
      'invalid correlated config',
    );
  }
  for (const block_size of [3, 4, 100]) {
    assert(
      JSON.parse(
        wasm.reweight_free_energy_correlated(traceJson, JSON.stringify({ ...config, block_size })),
      ).error !== undefined,
      `block_size ${block_size} must not fake a zero error`,
    );
  }
  for (const bias of [1.0e6, -1.0e6]) {
    const overflow = JSON.stringify([
      { step: 0, cv: 0.0, potential_kcal_mol: 0.0, bias_kcal_mol: bias },
    ]);
    assert(
      JSON.parse(
        wasm.reweight_free_energy_correlated(overflow, JSON.stringify({ ...config, block_size: 1 })),
      ).error !== undefined,
      `bias ${bias} must not produce a non-finite surface`,
    );
  }
  assert(
    JSON.parse(wasm.reweight_free_energy_correlated('[]', configJson)).error !== undefined,
    'empty trace',
  );
  assert(
    JSON.parse(wasm.reweight_free_energy_correlated('notjson', configJson)).error !== undefined,
    'invalid trace JSON',
  );
  assert(
    JSON.parse(wasm.reweight_free_energy_correlated(traceJson, 'notjson')).error !== undefined,
    'invalid config JSON',
  );
});

test('Conformal calibration reports the residual quantile', () => {
  const result = JSON.parse(wasm.conformal_calibrate('[1,2,3]', '[1.1,2.1,3.1]', 0.9));
  assert(Math.abs(result.radius - 0.1) < 1e-12, `radius = ${result.radius}`);
  assert(result.coverage === 0.9 && result.n_calibration === 3, 'metadata');
  assert(
    JSON.parse(wasm.conformal_calibrate('[1,2]', '[1]', 0.9)).error !== undefined,
    'length mismatch must be an error',
  );
  assert(
    JSON.parse(wasm.conformal_calibrate('[]', '[]', 0.9)).error !== undefined,
    'empty calibration must be an error',
  );
  for (const args of [
    ['[1,2]', '[1,2]', 0],
    ['[1,2]', '[1,2]', 1],
    ['[1,2]', '[1,2]', Number.NaN],
    ['[1,null]', '[1,2]', 0.9],
  ]) {
    assert(JSON.parse(wasm.conformal_calibrate(...args)).error !== undefined, 'invalid calibration');
  }
  assert(
    JSON.parse(wasm.conformal_calibrate('[1,2]', '[1,2]', 1.0)).error !== undefined,
    'coverage 1 must be an error',
  );
});

test('3D-RISM ideal-gas limit and validation', () => {
  const betaU = JSON.stringify(new Array(8).fill(0));
  const chi = JSON.stringify(new Array(8).fill(0.03));
  const config = JSON.stringify({
    nx: 2, ny: 2, nz: 2, box_length_angstrom: 8, temperature_k: 300,
    bulk_density_angstrom3: 0.03, max_iterations: 20, mixing: 0.5, tolerance: 1e-6,
  });
  const result = JSON.parse(wasm.solve_3d_rism(betaU, chi, config));
  assert(result.converged === true, 'RISM converged');
  assert(Math.abs(result.mean_g - 1) < 1e-8, `mean_g = ${result.mean_g}`);
  assert(Math.abs(result.max_g - 1) < 1e-8, `max_g = ${result.max_g}`);
  assert(result.shape.join(',') === '2,2,2', 'shape');
  assert(
    JSON.parse(wasm.solve_3d_rism(betaU, chi, JSON.stringify({ ...JSON.parse(config), nx: 1 }))).error !== undefined,
    'nx < 2 must be an error',
  );
  assert(
    JSON.parse(wasm.solve_3d_rism('[]', '[]', config)).error !== undefined,
    'wrong array length must be an error',
  );
  assert(
    JSON.parse(wasm.solve_3d_rism(betaU, chi, 'notjson')).error !== undefined,
    'invalid config must be an error',
  );
  for (const patch of [
    { nx: 1 },
    { mixing: 0 },
    { mixing: 1.5 },
    { tolerance: 0 },
    { max_iterations: 0 },
    { box_length_angstrom: 0 },
    { temperature_k: 0 },
    { bulk_density_angstrom3: -1 },
  ]) {
    assert(
      JSON.parse(
        wasm.solve_3d_rism(
          betaU,
          chi,
          JSON.stringify({ ...JSON.parse(config), ...patch }),
        ),
      ).error !== undefined,
      'invalid RISM config must be an error',
    );
  }
  for (const [potential, response] of [
    ['[]', '[]'],
    ['[0,0,0,0,0,0,0]', JSON.stringify(new Array(8).fill(0.03))],
    [JSON.stringify(new Array(8).fill(0)), '[0.03,0.03,0.03,0.03,0.03,0.03,0.03]'],
    ['[0,0,0,0,0,0,0,null]', JSON.stringify(new Array(8).fill(0.03))],
  ]) {
    assert(
      JSON.parse(wasm.solve_3d_rism(potential, response, config)).error !== undefined,
      'invalid RISM arrays must be an error',
    );
  }
});

test('kMC conserves mass and is deterministic', () => {
  const config = JSON.stringify({
    species: [{ id: 'A', initial_count: 10 }, { id: 'B', initial_count: 0 }],
    steps: [{
      step: {
        step_id: 'A-to-B', activation_free_energy_ev: 0.05,
        reaction_free_energy_ev: -0.1, prefactor_s_inv: 1e12,
      },
      reactants: [[0, 1]], products: [[1, 1]],
    }],
    state: { temperature_k: 300, pressure_bar: 1 },
    max_events: 20,
    max_time_s: 1.0,
    seed: 7,
    frame_stride: 5,
  });
  const result = JSON.parse(wasm.run_kinetic_monte_carlo(config));
  assert(result.final_counts.join(',') === '0,10', `final = ${result.final_counts}`);
  assert(result.stopped_on_limit === false, 'stop reason');
  assert(result.frames.length === 3, `frames = ${result.frames.length}`);
  for (const event of result.events) {
    assert(event.counts[0] + event.counts[1] === 10, 'mass conservation');
  }
  const replay = JSON.parse(wasm.run_kinetic_monte_carlo(config));
  assert(JSON.stringify(replay) === JSON.stringify(result), 'same seed is deterministic');
  assert(
    JSON.parse(wasm.run_kinetic_monte_carlo(JSON.stringify({ ...JSON.parse(config), max_events: 0 }))).error !== undefined,
    'zero max_events must be an error',
  );
  for (const patch of [
    { max_events: 0 },
    { frame_stride: 0 },
    { max_time_s: 0 },
    { species: [] },
    { steps: [] },
    { state: { temperature_k: 0, pressure_bar: 1 } },
    { state: { temperature_k: 300, pressure_bar: 0 } },
  ]) {
    assert(
      JSON.parse(wasm.run_kinetic_monte_carlo(JSON.stringify({ ...JSON.parse(config), ...patch }))).error !== undefined,
      'invalid kMC config must be an error',
    );
  }
  assert(
    JSON.parse(wasm.run_kinetic_monte_carlo('notjson')).error !== undefined,
    'invalid config must be an error',
  );
});

test('PBE0 water converges', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const result = JSON.parse(wasm.compute_pbe0_energy('[8,1,1]', water, 50));
  assert(result.converged === true, 'PBE0 converged');
  assert(result.method === 'Pbe0', `method = ${result.method}`);
  assert(result.n_electrons === 10 && result.n_basis === 7, 'electron/basis count');
  assert(
    Math.abs(result.total_energy + 75.24554704189438) < 1e-9,
    `energy = ${result.total_energy}`,
  );
  for (const maxIterations of [0, -1, 1.5, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.compute_pbe0_energy('[8,1,1]', water, maxIterations)).error !== undefined,
      `invalid max_iterations ${maxIterations} must be an error`,
    );
  }
  assert(
    JSON.parse(wasm.compute_pbe0_energy('[8,1,1]', water, 1)).error !== undefined,
    'a non-converged SCF must be an error',
  );
  assert(
    JSON.parse(wasm.compute_pbe0_energy('[8,1,1]', '[0,0,0]', 50)).error !== undefined,
    'coordinate length mismatch must be an error',
  );
  assert(
    JSON.parse(wasm.compute_pbe0_energy('[]', '[]', 50)).error !== undefined,
    'empty geometry must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_pbe0_energy(
        '[6,1,1,1]',
        '[0,0,0,1.09,0,0,-0.36,1.03,0,-0.36,-0.52,0.89]',
        50,
      ),
    ).error !== undefined,
    'open-shell PBE0 must be an error',
  );
});

test('All-nuclide NMR registry and driver', () => {
  const carbon = JSON.parse(wasm.active_nmr_isotopes(6));
  assert(carbon.length === 1 && carbon[0].label === '13C', 'carbon isotope');
  assert(JSON.parse(wasm.active_nmr_isotopes(0)).length === 0, 'no isotopes for Z=0');
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const result = JSON.parse(wasm.compute_all_nmr('[8,1,1]', water, '{}'));
  assert(
    result.nuclei.map((n) => n.nucleus).join(',') === '1H,17O',
    `nuclei = ${result.nuclei.map((n) => n.nucleus)}`,
  );
  assert(result.failures.length === 0, 'no failures for water');
  assert(result.nuclei.every((n) => n.scf_converged), 'SCF convergence');
  assert(
    JSON.parse(wasm.compute_all_nmr('[8,1,1]', water, '{"max_scf_iterations":0}')).error !== undefined,
    'zero SCF iterations must be an error',
  );
  assert(
    JSON.parse(wasm.compute_all_nmr('[8,1,1]', water, '{"multiplicity":0}')).error !== undefined,
    'zero multiplicity must be an error',
  );
  assert(
    JSON.parse(wasm.compute_all_nmr('[8,1,1]', '[0,0,0,NaN,0,0,-0.24,0.93,0]', '{}')).error !== undefined,
    'non-finite coordinate must be an error',
  );
  assert(
    JSON.parse(wasm.compute_all_nmr('[8,1,1]', water, '{"multiplicity":0}')).error !== undefined,
    'multiplicity zero must be an error',
  );
});

test('Active-learning proposal validates its request', () => {
  const request = {
    model: { trees: [], n_trees: 0, oob_score: null },
    labeled: [
      { features: [0], target: 0 },
      { features: [1], target: 0 },
    ],
    candidates: [[0], [0.25], [0.5], [0.75], [1]],
    acquisition: { kind: 'distance' },
    n: 1,
  };
  assert(
    JSON.stringify(JSON.parse(wasm.active_learning_propose(JSON.stringify(request)))) === '[2]',
    'farthest candidate',
  );
  const deepModel = {
    trees: [{
      Split: {
        feature: 1,
        threshold: 0.5,
        left: { Leaf: { value: 0 } },
        right: { Leaf: { value: 1 } },
      },
    }],
    n_trees: 1,
    oob_score: null,
  };
  const deepBase = {
    ...request,
    model: deepModel,
    labeled: [{ features: [0, 0], target: 0 }],
  };
  assert(
    JSON.parse(wasm.active_learning_propose(JSON.stringify({
      ...deepBase,
      candidates: [[0], [1]],
    }))).error !== undefined,
    'short feature vectors must be rejected',
  );
  assert(
    JSON.stringify(JSON.parse(wasm.active_learning_propose(JSON.stringify({
      ...deepBase,
      candidates: [[0, 0], [1, 1]],
    })))) === '[1]',
    'deep model proposal',
  );
  for (const update of [
    { n: 0 },
    { candidates: [] },
    { labeled: [] },
    { candidates: [[1, 2]] },
    { acquisition: { kind: 'hybrid', uncertainty_weight: 1.5 } },
    { acquisition: { kind: 'foo' } },
  ]) {
    const result = JSON.parse(
      wasm.active_learning_propose(JSON.stringify({ ...request, ...update })),
    );
    assert(result.error !== undefined, `invalid request: ${JSON.stringify(update)}`);
  }
});

test('MD trajectory and UFF conformer search', () => {
  const embedded = JSON.parse(wasm.embed('CCO', 42));
  const coords = JSON.stringify(embedded.coords);
  const nve = JSON.parse(wasm.compute_md_trajectory('CCO', coords, 10, 0.25, 7));
  assert(nve.frames.length === 11, `NVE frames = ${nve.frames.length}`);
  assert(nve.frames[10].step === 10, 'last step');
  assert(Math.abs(nve.frames[10].time_fs - 2.5) < 1e-12, 'last time');
  assert(Number.isFinite(nve.energy_drift_percent), 'NVE drift');
  const nvt = JSON.parse(
    wasm.compute_md_trajectory_nvt('CCO', coords, 100, 0.25, 17, 300, 10),
  );
  assert(nvt.frames.length === 101, `NVT frames = ${nvt.frames.length}`);
  assert(nvt.energy_drift_percent === null, 'NVT drift is null');
  assert(nvt.frames.every((f) => Number.isFinite(f.temperature_k)), 'NVT temperatures');
  const rigid = JSON.parse(
    wasm.compute_md_trajectory_nvt('CCO', coords, 200, 2, 17, 300, 100, true),
  );
  const oh = (x) => Math.hypot(...[0, 1, 2].map((k) => x[24 + k] - x[6 + k]));
  assert(
    Math.abs(oh(rigid.frames[200].coords) - oh(embedded.coords)) < 1e-8,
    'rigid O-H bond',
  );
  assert(
    JSON.parse(wasm.compute_md_trajectory('CCO', coords, 5, 0, 7)).error !== undefined,
    'zero dt must be an error',
  );
  assert(
    JSON.parse(wasm.compute_md_trajectory_nvt('CCO', coords, 5, 0.25, 7, 0, 10)).error !== undefined,
    'zero target temperature must be an error',
  );

  const search = JSON.parse(wasm.search_conformers_with_uff('CCCC', 5, 42, 0.5));
  assert(search.generated >= 1 && search.unique >= 1, 'search counts');
  assert(search.unique === search.conformers.length, 'representatives');
  assert(search.unique === search.clusters.length, 'clusters');
  assert(search.rotatable_bonds >= 1, 'rotatable bonds');
  for (let i = 1; i < search.conformers.length; i++) {
    assert(
      search.conformers[i - 1].energy_kcal_mol <= search.conformers[i].energy_kcal_mol,
      'ranked by UFF energy',
    );
  }
  assert(
    JSON.parse(wasm.search_conformers_with_uff('CCCC', 2, 42, Number.NaN)).error !== undefined,
    'NaN threshold must be an error',
  );
});

test('Bond orders and metal coordination topology', () => {
  const h2 = JSON.parse(
    wasm.compute_bond_orders('[1,1]', '[0,0,0,0.74,0,0]'),
  );
  assert(h2.bonds.length === 1, `H2 pairs = ${h2.bonds.length}`);
  assert(h2.bonds[0].atom_i === 0 && h2.bonds[0].atom_j === 1, 'H2 indices');
  assert(Math.abs(h2.bonds[0].distance - 0.74) < 1e-12, 'H2 distance');
  assert(Math.abs(h2.bonds[0].wiberg - 1) < 1e-6, `Wiberg = ${h2.bonds[0].wiberg}`);
  assert(Math.abs(h2.bonds[0].mayer - 1) < 1e-6, `Mayer = ${h2.bonds[0].mayer}`);
  assert(
    JSON.parse(wasm.compute_bond_orders('[1,1]', '[0,0,0]')).error !== undefined,
    'bond-order length mismatch must be an error',
  );
  for (const z of [0, 119, 104]) {
    assert(
      JSON.parse(wasm.compute_bond_orders(`[${z}]`, '[0,0,0]')).error !== undefined,
      `invalid bond-order element Z=${z} must be an error`,
    );
  }

  const cisplatin = '[78,17,17,7,7,1,1,1,1,1,1]';
  const positions = '[0,0,0,2.32,0,0,-2.32,0,0,0,2.05,0,0,-2.05,0,0.90,2.65,0,-0.90,2.65,0,0,2.05,0.95,0.90,-2.65,0,-0.90,-2.65,0,0,-2.05,-0.95]';
  const topology = JSON.parse(wasm.compute_topology(cisplatin, positions));
  assert(topology.metal_centers.length === 1, 'one Pt centre');
  assert(topology.metal_centers[0].coordination_number === 4, 'Pt CN=4');
  assert(topology.metal_centers[0].geometry === 'square_planar', `geometry = ${topology.metal_centers[0].geometry}`);
  assert(
    JSON.parse(wasm.compute_topology('[78]', '[0,0,0,1,0,0]')).error !== undefined,
    'topology length mismatch must be an error',
  );
  assert(
    JSON.parse(wasm.compute_topology('[78]', '[NaN,0,0]')).error !== undefined,
    'NaN topology coordinate must be an error',
  );
  for (const z of [0, 119]) {
    assert(
      JSON.parse(wasm.compute_topology(`[${z}]`, '[0,0,0]')).error !== undefined,
      `invalid topology Z=${z} must be an error`,
    );
  }
});

test('ECFP batch preserves order and validates bit width', () => {
  const batch = JSON.parse(wasm.compute_ecfp_batch('["CCO","c1ccccc1"]', 2, 1024));
  const single = JSON.parse(wasm.compute_ecfp('CCO', 2, 1024));
  assert(batch.length === 2, `batch length = ${batch.length}`);
  assert(batch[0].n_bits === 1024 && batch[1].n_bits === 1024, 'bit width');
  assert(
    JSON.stringify(batch[0].on_bits) === JSON.stringify(single.on_bits),
    'batch matches single fingerprint',
  );
  assert(
    JSON.stringify(batch[0].raw_features) === JSON.stringify(single.raw_features),
    'raw features match',
  );
  const replay = JSON.parse(wasm.compute_ecfp_batch('["CCO","c1ccccc1"]', 2, 1024));
  assert(
    JSON.stringify(replay[0].on_bits) === JSON.stringify(batch[0].on_bits) &&
      JSON.stringify(replay[1].on_bits) === JSON.stringify(batch[1].on_bits),
    'deterministic replay',
  );
  assert(
    JSON.parse(wasm.compute_ecfp_batch('[]', 2, 1024)).length === 0,
    'empty batch',
  );
  assert(
    JSON.parse(wasm.compute_ecfp_batch('["CCO"]', 2, 63)).error !== undefined,
    'n_bits < 64 must be an error',
  );
  assert(
    JSON.parse(wasm.compute_ecfp_batch('["not_a_smiles"]', 2, 1024)).error !== undefined,
    'invalid SMILES must be an error',
  );
  assert(
    JSON.parse(wasm.compute_ecfp_batch('[""]', 2, 1024)).error !== undefined,
    'empty SMILES must be an error',
  );

  for (const [radius, bits] of [[-1, 1024], [1.5, 1024], [2, 63], [2, -1], [101, 1024]]) {
    assert(
      JSON.parse(wasm.compute_ecfp('CCO', radius, bits)).error !== undefined,
      `invalid ECFP params ${radius}/${bits} must be an error`,
    );
  }
  assert(JSON.parse(wasm.compute_ecfp('', 2, 1024)).error !== undefined, 'empty ECFP SMILES');
  assert(
    JSON.parse(wasm.compute_tanimoto(JSON.stringify(single), JSON.stringify(single))).tanimoto === 1,
    'self Tanimoto',
  );
  const wide = JSON.parse(wasm.compute_ecfp('CCO', 2, 2048));
  assert(
    JSON.parse(wasm.compute_tanimoto(JSON.stringify(single), JSON.stringify(wide))).error !== undefined,
    'different n_bits must not be compared',
  );
  const deeper = JSON.parse(wasm.compute_ecfp('CCO', 3, 1024));
  assert(
    JSON.parse(wasm.compute_tanimoto(JSON.stringify(single), JSON.stringify(deeper))).error !== undefined,
    'different radii must not be compared',
  );
});

test('RMSD and SSSR validate coordinate and SMILES inputs', () => {
  const identical = JSON.parse(wasm.compute_rmsd('[0,0,0,1,0,0]', '[0,0,0,1,0,0]'));
  assert(!identical.error && identical.rmsd === 0, 'identical RMSD');
  const stretched = JSON.parse(wasm.compute_rmsd('[0,0,0,1,0,0]', '[0,0,0,2,0,0]'));
  assert(!stretched.error && stretched.rmsd === 0.5, 'stretched RMSD');

  for (const [coords, reference] of [
    ['[0,0,0]', '[0,0,0,1,0,0]'],
    ['[0,0,0,1]', '[0,0,0,1]'],
    ['[0,0,0,1,0,0]', '[]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_rmsd(coords, reference)).error !== undefined,
      `invalid RMSD input ${coords}/${reference} must be an error`,
    );
  }

  const benzene = JSON.parse(wasm.compute_sssr('c1ccccc1'));
  assert(!benzene.error && benzene.rings.length === 1 && benzene.rings[0].size === 6, 'benzene SSSR');
  const naphthalene = JSON.parse(wasm.compute_sssr('c1ccc2ccccc2c1'));
  assert(naphthalene.rings.length === 2 && naphthalene.rings.every((ring) => ring.size === 6), 'naphthalene SSSR');
  assert(JSON.parse(wasm.compute_sssr('CCO')).rings.length === 0, 'acyclic SSSR');
  for (const smiles of ['', 'not_a_smiles']) {
    assert(JSON.parse(wasm.compute_sssr(smiles)).error !== undefined, 'invalid SSSR SMILES');
  }
});

test('RMSD matrix, Butina clustering and diversity validate their inputs', () => {
  const a = '[0,0,0,1,0,0,0,1,0]';
  const b = '[0,0,0,1.1,0,0,0,1,0]';
  const distinct = '[0,0,0,2,0,0,0,2,0]';
  const matrix = JSON.parse(wasm.compute_rmsd_matrix(`[${a},${b}]`));
  assert(!matrix.error, `RMSD matrix error: ${matrix.error}`);
  assert(matrix.length === 2 && matrix[0].length === 2, 'matrix shape');
  assert(matrix[0][0] === 0 && matrix[1][1] === 0, 'zero diagonal');
  assert(Math.abs(matrix[0][1] - 0.04424601044161834) < 1e-12, 'RMSD value');
  assert(matrix[0][1] === matrix[1][0], 'symmetry');
  assert(JSON.parse(wasm.compute_rmsd_matrix('[]')).length === 0, 'empty ensemble');

  const diverse = JSON.parse(wasm.embed_diverse('CCO', 3, 1.0, BigInt(42)));
  assert(Array.isArray(diverse) && diverse.length >= 1, 'valid diverse ensemble');
  assert(diverse.every((conformer) => !conformer.error), 'diverse conformers succeeded');

  const near = JSON.parse(wasm.butina_cluster(`[${a},${distinct}]`, 1.0));
  assert(!near.error, `Butina error: ${near.error}`);
  assert(near.n_clusters === 1 && near.assignments.join(',') === '0,0', 'one cluster');
  assert(near.centroid_indices.join(',') === '1' && near.cluster_sizes.join(',') === '2', 'centroid');
  const far = JSON.parse(wasm.butina_cluster(`[${a},${distinct}]`, 0.5));
  assert(far.n_clusters === 2 && far.assignments.join(',') === '1,0', 'two clusters');
  assert(JSON.parse(wasm.filter_diverse(`[${a},${distinct}]`, 1.0)).join(',') === '1', 'filtered centroid');
  assert(JSON.parse(wasm.filter_diverse(`[${a},${distinct}]`, 0.5)).join(',') === '1,0', 'two centroids');

  for (const broken of [
    `[${a},[0,0,0,1,0,0,0,1]]`,
    `[${a},[]]`,
    '[[0,0,0,1,0,0,0,NaN,0]]',
  ]) {
    assert(JSON.parse(wasm.compute_rmsd_matrix(broken)).error !== undefined, 'ragged matrix');
    assert(JSON.parse(wasm.butina_cluster(broken, 1.0)).error !== undefined, 'ragged cluster');
    assert(JSON.parse(wasm.filter_diverse(broken, 1.0)).error !== undefined, 'ragged filter');
  }
  for (const cutoff of [0, -1, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(JSON.parse(wasm.butina_cluster(`[${a},${distinct}]`, cutoff)).error !== undefined, 'bad cutoff');
    assert(JSON.parse(wasm.filter_diverse(`[${a},${distinct}]`, cutoff)).error !== undefined, 'bad filter cutoff');
    assert(JSON.parse(wasm.embed_diverse('CCO', 3, cutoff, BigInt(42))).error !== undefined, 'bad embed cutoff');
  }
});

test('Dipole reports finite Debye components and validates coordinates', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const dipole = JSON.parse(wasm.compute_dipole('[8,1,1]', water));
  assert(!dipole.error, `dipole error: ${dipole.error}`);
  assert(dipole.unit === 'Debye', 'unit');
  assert(Math.abs(dipole.magnitude - 2.478565997753838) < 1e-12, 'magnitude');
  assert(Math.abs(dipole.vector[0] - 1.5166208649128694) < 1e-12, 'x component');
  assert(Math.abs(dipole.vector[1] - 1.9603955104346722) < 1e-12, 'y component');
  assert(Math.abs(dipole.nuclear_dipole[0] - 3.4449246537300007) < 1e-12, 'nuclear');
  assert(Math.abs(dipole.electronic_dipole[0] + 1.9283037888171304) < 1e-12, 'electronic');
  assert(
    Math.abs(
      dipole.nuclear_dipole[0] + dipole.electronic_dipole[0] - dipole.vector[0],
    ) < 1e-12,
    'decomposition sums to the total',
  );
  for (const coords of [
    '[0,0,0,0.9572,0,0,-0.239987,0.927297]',
    '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]',
    '[0,0,0,NaN,0,0,-0.24,0.93,0]',
  ]) {
    assert(
      JSON.parse(wasm.compute_dipole('[8,1,1]', coords)).error !== undefined,
      'invalid dipole coordinates must be an error',
    );
  }
  for (const z of [0, 119, 104]) {
    assert(
      JSON.parse(wasm.compute_dipole(`[${z},1,1]`, water)).error !== undefined,
      `invalid dipole element Z=${z} must be an error`,
    );
  }
});

test('Reactivity and ML descriptors agree and validate geometry', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const frontier = JSON.parse(wasm.compute_frontier_descriptors('[8,1,1]', water));
  assert(!frontier.error, `frontier error: ${frontier.error}`);
  assert(Math.abs(frontier.homo_energy + 14.800000000000008) < 1e-12, 'frontier HOMO');
  assert(Math.abs(frontier.lumo_energy + 0.24947397393836696) < 1e-12, 'frontier LUMO');
  assert(frontier.num_atoms === 3 && Math.abs(frontier.homo_atom_contributions[0] - 1) < 1e-12, 'frontier contributions');

  const fukui = JSON.parse(wasm.compute_fukui_descriptors('[8,1,1]', water));
  assert(!fukui.error, `fukui error: ${fukui.error}`);
  assert(fukui.num_atoms === 3, 'fukui atom count');
  assert(Math.abs(fukui.f_plus[0] - 0.34052989078920237) < 1e-12, 'fukui f+');

  const ranking = JSON.parse(wasm.compute_reactivity_ranking('[8,1,1]', water));
  assert(!ranking.error, `ranking error: ${ranking.error}`);
  assert(ranking.nucleophilic_attack_sites.length === 3, 'ranking sites');
  assert(ranking.nucleophilic_attack_sites.map((site) => site.atom_index).join(',') === '2,1,0', 'ranking order');

  const whim = JSON.parse(wasm.compute_whim('[8,1,1]', water, 'mass'));
  assert(!whim.error, `WHIM error: ${whim.error}`);
  assert(Math.abs(whim.total_spread - 0.09829944658414025) < 1e-12, 'WHIM spread');

  const rdf = JSON.parse(wasm.compute_rdf('[8,1,1]', water, '', 100, 12, 128));
  assert(!rdf.error, `RDF error: ${rdf.error}`);
  assert(rdf.radii.length === 128 && rdf.n_pairs === 3, 'RDF grid');
  assert(Math.abs(rdf.radii[0] - 0.046875) < 1e-12, 'RDF first radius');
  assert(Math.abs(rdf.rdf_unweighted[0] - 1.9343065328287554e-36) < 1e-45, 'RDF first value');

  const ring = Array.from({ length: 10 }, (_, index) => `${(index + 1) * 1.2},0,0`).join(',');
  const hapticity = JSON.parse(wasm.detect_hapticity('[26,6,6,6,6,6,6,6,6,6,6]', `[0,0,0,${ring}]`, ''));
  assert(!hapticity.error, `hapticity error: ${hapticity.error}`);
  assert(hapticity.n_interactions >= 0 && hapticity.is_metallocene === false, 'hapticity result');

  for (const coords of ['[0,0,0,0.9572,0,0,-0.239987,0.927297]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]', '[0,0,0,NaN,0,0,-0.24,0.93,0]']) {
    for (const call of [
      () => wasm.compute_frontier_descriptors('[8,1,1]', coords),
      () => wasm.compute_fukui_descriptors('[8,1,1]', coords),
      () => wasm.compute_reactivity_ranking('[8,1,1]', coords),
      () => wasm.compute_whim('[8,1,1]', coords, 'mass'),
      () => wasm.compute_rdf('[8,1,1]', coords, '', 100, 12, 128),
    ]) {
      assert(JSON.parse(call()).error !== undefined, 'invalid geometry must be an error');
    }
  }
  for (const z of [0, 119, 104]) {
    for (const call of [
      () => wasm.compute_frontier_descriptors(`[${z}]`, '[0,0,0]'),
      () => wasm.compute_fukui_descriptors(`[${z}]`, '[0,0,0]'),
      () => wasm.compute_reactivity_ranking(`[${z}]`, '[0,0,0]'),
    ]) {
      assert(JSON.parse(call()).error !== undefined, `invalid reactivity Z=${z} must be an error`);
    }
  }
  for (const args of [
    ['[8,1,1]', water, '', 0, 12, 128],
    ['[8,1,1]', water, '', 100, 0, 128],
    ['[8,1,1]', water, '', 100, 12, 1],
    ['[8,1,1]', water, '[1]', 100, 12, 128],
  ]) {
    assert(JSON.parse(wasm.compute_rdf(...args)).error !== undefined, 'invalid RDF config');
  }
});

test('EHT validates the Wolfsberg-Helmholtz constant and coordinates', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const result = JSON.parse(wasm.eht_calculate('[8,1,1]', water, 1.75));
  assert(!result.error, `EHT error: ${result.error}`);
  assert(result.n_electrons === 8, 'electrons');
  assert(Math.abs(result.homo_energy + 14.800000000000008) < 1e-12, 'HOMO');
  assert(Math.abs(result.lumo_energy + 0.24947397393836696) < 1e-12, 'LUMO');
  assert(Math.abs(result.gap - 14.550526026061634) < 1e-12, 'gap');
  assert(result.homo_index === 3 && result.lumo_index === 4, 'indices');

  const defaultK = JSON.parse(wasm.eht_calculate('[8,1,1]', water, 0));
  assert(!defaultK.error && Math.abs(defaultK.gap - result.gap) < 1e-12, '0 selects default');
  const alias = JSON.parse(wasm.solve_eht('[8,1,1]', water, 1.75));
  assert(!alias.error && Math.abs(alias.gap - result.gap) < 1e-12, 'solve_eht alias');

  for (const k of [-1, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(
      JSON.parse(wasm.eht_calculate('[8,1,1]', water, k)).error !== undefined,
      `invalid k ${k} must be an error`,
    );
  }
  for (const coords of [
    '[0,0,0,0.9572,0,0,-0.239987,0.927297]',
    '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]',
    '[0,0,0,NaN,0,0,-0.24,0.93,0]',
  ]) {
    assert(
      JSON.parse(wasm.eht_calculate('[8,1,1]', coords, 1.75)).error !== undefined,
      'invalid EHT coordinates must be an error',
    );
  }
});

test('Gasteiger charges validate SMILES and configuration', () => {
  const charges = JSON.parse(wasm.compute_charges('CCO'));
  assert(!charges.error, `charges error: ${charges.error}`);
  assert(charges.charges.length === 9 && charges.iterations === 30 && charges.converged === true, 'canonical charges');
  assert(Math.abs(charges.charges[0] + 0.04183875391825285) < 1e-12, 'first charge');

  const configured = JSON.parse(wasm.compute_charges_configured('CCO', 6, 0.5, 1e-10));
  assert(!configured.error, `configured charges error: ${configured.error}`);
  assert(configured.iterations === 6 && configured.converged === false, 'configured iterations');
  assert(Math.abs(configured.charges[0] + 0.04182525705714308) < 1e-12, 'configured first charge');

  for (const smiles of ['', '   ', 'Q', 'C(', 'C1CC']) {
    assert(JSON.parse(wasm.compute_charges(smiles)).error !== undefined, `bad SMILES ${smiles}`);
    assert(JSON.parse(wasm.compute_charges_configured(smiles, 6, 0.5, 1e-10)).error !== undefined, `bad configured SMILES ${smiles}`);
  }
  for (const args of [[-1, 0.5, 1e-10], [1.5, 0.5, 1e-10], [Number.NaN, 0.5, 1e-10], [0, 0.5, 1e-10], [6, 0, 1e-10], [6, 1.5, 1e-10], [6, Number.NaN, 1e-10], [6, 0.5, -1], [6, 0.5, Number.NaN]]) {
    assert(JSON.parse(wasm.compute_charges_configured('CCO', ...args)).error !== undefined, 'invalid Gasteiger config');
  }
});

test('ANI-TM AEVs validate elements, geometry and length', () => {
  const water = '[0,0,0.117,0,0.757,-0.469,0,-0.757,-0.469]';
  const result = JSON.parse(wasm.compute_aevs_tm('[8,1,1]', water));
  assert(!result.error, `ANI-TM error: ${result.error}`);
  assert(result.n_atoms === 3 && result.aev_length === 176256, 'ANI-TM metadata');
  assert(result.aevs.length === 3, 'ANI-TM rows');
  assert(result.aevs.every((row) => row.length === 176256), 'ANI-TM row length');
  assert(Number.isFinite(result.aevs[0][0]) && Number.isFinite(result.aevs[2][176255]), 'ANI-TM finite endpoints');

  for (const [elements, coords] of [
    ['[0]', '[0,0,0]'],
    ['[119]', '[0,0,0]'],
    ['[2]', '[0,0,0]'],
    ['[104]', '[0,0,0]'],
    ['[]', '[]'],
    ['[8,1,1]', '[0,0,0,NaN,0,0,-0.24,0.93,0]'],
    ['[8,1,1]', '[0,0,0,0.757,0,0]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_aevs_tm(elements, coords)).error !== undefined,
      `invalid ANI-TM input ${elements}/${coords} must be an error`,
    );
  }
});

test('GSM barrier refinement validates geometry, method and config', () => {
  const config = JSON.stringify({ max_nodes: 3, max_iter: 2, step_size: 0.1 });
  const reactants = '[0,0,0,0.74,0,0]';
  const products = '[0,0,0,1.2,0,0]';
  const result = JSON.parse(wasm.refine_barrier_with_gsm('[H][H]', reactants, products, 'uff', config));
  assert(!result.error, `GSM refinement error: ${result.error}`);
  assert(Math.abs(result.barrier_ev - 4.9578828050863635) < 1e-12, 'GSM barrier eV');
  assert(Math.abs(result.barrier_kcal_mol - 114.33149870355312) < 1e-12, 'GSM barrier kcal');
  assert(result.n_nodes === 3 && result.energy_evaluations === 312, 'GSM path metadata');

  for (const [smiles, reactant, product, method, cfg] of [
    ['[H][H]', reactants, products, 'nope', config],
    ['', reactants, products, 'uff', config],
    ['[H][H]', '[0,0,0,0.74,0]', products, 'uff', config],
    ['[H][H]', '[0,0,0,NaN,0,0]', products, 'uff', config],
    ['[H][H]', reactants, products, 'uff', JSON.stringify({ max_nodes: 2 })],
  ]) {
    assert(
      JSON.parse(wasm.refine_barrier_with_gsm(smiles, reactant, product, method, cfg)).error !== undefined,
      'invalid GSM refinement input must be an error',
    );
  }
});

test('SMIRKS parses maps and applies real products', () => {
  const transform = JSON.parse(wasm.parse_smirks('[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]'));
  assert(JSON.stringify(transform.atom_map) === '{"1":1,"2":2}', 'atom map');
  assert(Array.isArray(transform.bond_changes) && transform.bond_changes.length === 0, 'no bond change');

  const applied = JSON.parse(wasm.apply_smirks('[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]', 'CC(=O)O'));
  assert(applied.success === true, 'deprotonation succeeds');
  assert(JSON.stringify(applied.products) === '["CC([O-])=O"]', 'applied product');
  assert(JSON.stringify(applied.atom_mapping) === '{"1":1,"2":3}', 'result mapping');

  const chlorination = JSON.parse(wasm.apply_smirks('[c:1][H:2]>>[c:1][Cl:2]', 'c1ccccc1'));
  assert(JSON.stringify(chlorination.products) === '["Clc1ccccc1"]', 'chlorination product');

  const oxidation = JSON.parse(
    wasm.parse_smirks('[C:1][C:2]([OH:3])[H:4]>>[C:1][C:2](=[O:3])'),
  );
  const change = oxidation.bond_changes.find((bond) => bond.atom1_map === 2 && bond.atom2_map === 3);
  assert(change && change.old_order === 'SINGLE' && change.new_order === 'DOUBLE', 'bond change');

  const multi = JSON.parse(
    wasm.apply_smirks(
      '[C:1](=[O:2])[OH:3].[C:4][OH:5]>>[C:1](=[O:2])[O:5][C:4]',
      'CC(=O)O.CO',
    ),
  );
  assert(multi.success === true && multi.products[0] === 'COC(C)=O', 'multi-component product');

  const noMatch = JSON.parse(wasm.apply_smirks('[N:1]>>[N:1]', 'CCO'));
  assert(noMatch.success === false && noMatch.products.length === 0, 'no match');

  for (const [smirks, smiles] of [
    ['', 'CCO'],
    ['CC>>CC', 'CCO'],
    ['[C:1]>>[C:1]', ''],
    ['[C:1]>>[C:1]', 'CCO.O'],
  ]) {
    assert(JSON.parse(wasm.apply_smirks(smirks, smiles)).error !== undefined, `invalid ${smirks} / ${smiles}`);
  }
});

test('Conformer batches report molecule rows and validate shapes', () => {
  const first = JSON.parse(wasm.embed('CCO', 42));
  const second = JSON.parse(wasm.embed('C', 42));
  const batch = JSON.parse(wasm.pack_conformers(JSON.stringify([first, second])));
  assert(batch.num_rows === 2, 'one row per conformer');
  assert(batch.schema.length === 5, 'five columns');
  assert(
    JSON.stringify(batch.schema.map((column) => column.name)) ===
      JSON.stringify(['success', 'num_atoms', 'time_ms', 'coords', 'elements']),
    'column order',
  );
  assert(
    JSON.stringify(batch.int_columns[1].values) === '[9,5]',
    'atom counts',
  );
  assert(batch.float_columns[1].values.length === 3 * (9 + 5), 'flat coords');
  assert(
    JSON.stringify(batch.float_columns[1].shape) === '[14,3]',
    'coords shape',
  );
  assert(batch.uint8_columns[0].values.length === 14, 'flat elements');
  assert(
    JSON.stringify(JSON.parse(wasm.pack_batch_arrow(JSON.stringify([first])))) ===
      JSON.stringify(JSON.parse(wasm.pack_conformers(JSON.stringify([first])))),
    'pack_batch_arrow alias',
  );

  const failed = JSON.parse(wasm.embed_batch('CCO\nnot_a_smiles', 42));
  const failedBatch = JSON.parse(wasm.pack_conformers(JSON.stringify(failed)));
  assert(failedBatch.num_rows === 2, 'failed conformers keep their row');
  assert(JSON.stringify(failedBatch.int_columns[0].values) === '[1,0]', 'success flags');
  assert(JSON.stringify(failedBatch.int_columns[1].values) === '[9,0]', 'failed atom count');

  const empty = JSON.parse(wasm.pack_conformers('[]'));
  assert(empty.num_rows === 0 && empty.schema.length === 5, 'empty batch');

  const malformed = JSON.parse(JSON.stringify(first));
  malformed.coords = malformed.coords.slice(0, 3);
  assert(
    JSON.parse(wasm.pack_conformers(JSON.stringify([malformed]))).error !== undefined,
    'ragged coords are an error',
  );
  malformed.coords = first.coords;
  malformed.elements = first.elements.slice(0, 2);
  assert(
    JSON.parse(wasm.pack_conformers(JSON.stringify([malformed]))).error !== undefined,
    'ragged elements are an error',
  );
  assert(
    JSON.parse(wasm.pack_conformers('not json')).error !== undefined,
    'invalid JSON is an error',
  );
});

test('Worker splitting handles empty batches and validates counts', () => {
  const empty = JSON.parse(wasm.split_worker_tasks('[]', 4, 42));
  assert(Array.isArray(empty) && empty.length === 0, 'empty worker batch');
  const tasks = JSON.parse(wasm.split_worker_tasks('["CCO","CCC"]', 2, 42));
  assert(tasks.length === 2 && tasks[0].smiles.length === 1, 'worker tasks');
  assert(tasks.every((task) => Array.isArray(task.smiles) && task.kind === 'EmbedBatch'), 'worker payload');

  for (const n of [0, -1, 1.5, Number.NaN]) {
    assert(
      JSON.parse(wasm.split_worker_tasks('["CCO"]', n, 42)).error !== undefined,
      `invalid worker count ${n} must be an error`,
    );
    assert(
      JSON.parse(wasm.split_worker_tasks_seed64('["CCO"]', n, BigInt(42))).error !== undefined,
      `invalid 64-bit worker count ${n} must be an error`,
    );
  }
  assert(wasm.estimate_workers(100, 8) >= 1, 'worker estimate');
  assert(wasm.estimate_workers(-1, 8) === 0, 'negative worker estimate');
});

test('EHT support metadata and alias agree', () => {
  const organic = JSON.parse(wasm.eht_support('[6,1,1,1,1]'));
  assert(organic.level === 'supported' && organic.has_transition_metals === false, 'organic support');
  assert(JSON.stringify(organic.supported_elements) === '[1,6]', 'supported elements');
  assert(JSON.stringify(organic.unsupported_elements) === '[]', 'no unsupported');

  const iron = JSON.parse(wasm.eht_support('[26,17,17]'));
  assert(iron.level === 'experimental' && iron.has_transition_metals === true, 'iron support');
  assert(JSON.stringify(iron.provisional_elements) === '[26]', 'provisional iron');

  const lanthanum = JSON.parse(wasm.eht_support('[57]'));
  assert(lanthanum.level === 'experimental' && lanthanum.has_transition_metals === false, 'lanthanide support');
  assert(JSON.stringify(lanthanum.provisional_elements) === '[57]', 'provisional lanthanum');

  const unsupported = JSON.parse(wasm.eht_support('[118]'));
  assert(unsupported.level === 'unsupported', 'unsupported element level');
  assert(JSON.stringify(unsupported.unsupported_elements) === '[118]', 'unsupported list');
  assert(
    JSON.stringify(JSON.parse(wasm.get_eht_support('[26,17,17]'))) === JSON.stringify(iron),
    'get_eht_support alias',
  );
  for (const input of ['[]', '[0]', '[118]', 'notjson']) {
    assert(
      wasm.get_eht_support(input) === wasm.eht_support(input),
      `get_eht_support parity for ${input}`,
    );
  }
});

test('System capabilities handle empty and invalid element sets', () => {
  const organic = JSON.parse(wasm.system_capabilities('[6,1,1,1,1]'));
  assert(organic.embed.available && organic.uff.available && organic.eht.available, 'organic capabilities');
  assert(organic.uff.unsupported_elements.length === 0, 'no UFF unsupported elements');

  const empty = JSON.parse(wasm.system_capabilities('[]'));
  for (const key of ['embed', 'uff', 'eht', 'population', 'orbital_grid']) {
    assert(empty[key].available === false, `empty ${key} must be unavailable`);
  }
  const emptyPlan = JSON.parse(wasm.system_method_plan('[]'));
  assert(emptyPlan.geometry.recommended === null, 'empty geometry recommendation');
  assert(emptyPlan.force_field_energy.recommended === null, 'empty UFF recommendation');
  assert(emptyPlan.orbitals.recommended === null, 'empty orbital recommendation');

  const invalid = JSON.parse(wasm.system_capabilities('[0]'));
  assert(invalid.embed.available === false && invalid.uff.available === false && invalid.eht.available === false, 'invalid element capabilities');
  assert(JSON.stringify(invalid.uff.unsupported_elements) === '[0]', 'invalid UFF elements');
  assert(JSON.stringify(invalid.eht.unsupported_elements) === '[0]', 'invalid EHT elements');
  assert(
    JSON.stringify(JSON.parse(wasm.get_system_capabilities('[6,1,1,1,1]'))) === JSON.stringify(organic),
    'get_system_capabilities alias',
  );
  assert(
    JSON.stringify(JSON.parse(wasm.get_system_method_plan('[6,1,1,1,1]'))) ===
      JSON.stringify(JSON.parse(wasm.system_method_plan('[6,1,1,1,1]'))),
    'get_system_method_plan alias',
  );
  for (const input of ['[]', '[0]', '[119]', 'notjson']) {
    assert(
      wasm.get_system_capabilities(input) === wasm.system_capabilities(input),
      `get_system_capabilities parity for ${input}`,
    );
    assert(
      wasm.get_system_method_plan(input) === wasm.system_method_plan(input),
      `get_system_method_plan parity for ${input}`,
    );
  }
});

test('ANI validates geometry and element coverage', () => {
  const water = '[0,0,0.117,0,0.757,-0.469,0,-0.757,-0.469]';
  const toyPath = path.join(__dirname, '..', 'fixtures', 'ani_toy.safetensors');
  const toy = wasm.AniModel.fromBytes(new Uint8Array(fs.readFileSync(toyPath)));
  assert(toy.verified === false && toy.modelId === 'toy-untrained', 'toy model is unverified');
  const ani = JSON.parse(toy.compute('[8,1,1]', water));
  assert(!ani.error, `ANI error: ${ani.error}`);
  assert(Number.isFinite(ani.energy), 'ANI energy');
  assert(ani.forces.length === 3 && ani.atomic_energies.length === 3, 'ANI payload');
  assert(ani.model.includes('not an official'), 'unverified provenance');

  for (const [elements, coords] of [
    ['[0]', '[0,0,0]'],
    ['[119]', '[0,0,0]'],
    ['[2]', '[0,0,0]'],
    ['[104]', '[0,0,0]'],
    ['[]', '[]'],
    ['[8,1,1]', '[0,0,0,NaN,0,0,-0.24,0.93,0]'],
    ['[8,1,1]', '[0,0,0,0.757,0,0]'],
  ]) {
    assert(
      JSON.parse(toy.compute(elements, coords)).error !== undefined,
      `invalid ANI input ${elements}/${coords} must be an error`,
    );
  }

  let threw = false;
  try {
    wasm.AniModel.fromBytes(new Uint8Array([1, 2, 3]));
  } catch (error) {
    threw = true;
  }
  assert(threw, 'AniModel.fromBytes rejects a corrupt file');

  const weights = process.env.SCI_FORM_ANI2X_WEIGHTS;
  if (weights) {
    const fixture = JSON.parse(
      fs.readFileSync(path.join(__dirname, '..', 'fixtures', 'ani2x_parity.json'), 'utf8'),
    );
    const ref = fixture.molecules.find((m) => m.name === 'water');
    const model = wasm.AniModel.fromBytes(new Uint8Array(fs.readFileSync(weights)));
    assert(model.verified && model.modelId === 'ani2x-8x', 'official model verified');
    const got = JSON.parse(
      model.compute(JSON.stringify(ref.elements), JSON.stringify(ref.positions.flat())),
    );
    assert(Math.abs(got.energy - ref.energy) < 1e-7, `ANI-2x water ${got.energy} vs ${ref.energy}`);
  }
});

test('NMR spectrum validates triplets, window and nucleus', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const spectrum = JSON.parse(
    wasm.compute_nmr_spectrum_with_coords('O', water, '1H', 0.02, 0, 12, 1000),
  );
  assert(!spectrum.error, `NMR error: ${spectrum.error}`);
  assert(spectrum.ppm_axis.length === 1000, 'NMR grid');
  assert(spectrum.ppm_axis[0] === 12 && spectrum.ppm_axis[999] === 0, 'NMR window');
  assert(spectrum.peaks.length === 1, 'NMR peaks');
  assert(Math.abs(spectrum.peaks[0].shift_ppm - 1.6) < 1e-12, 'NMR shift'); // measured in CDCl3: 1.56
  assert(spectrum.peaks[0].environment === 'water_O-H', 'NMR environment');

  const graph = JSON.parse(wasm.compute_nmr_spectrum('O', '1H', 0.02, 0, 12, 1000));
  assert(!graph.error && graph.peaks.length === 1, 'graph-only NMR');
  const couplings = JSON.parse(wasm.predict_nmr_couplings('O', water));
  assert(!couplings.error && couplings.length === 1, 'NMR couplings');

  const topology = JSON.parse(wasm.predict_nmr_couplings('CCO', '[]'));
  assert(topology.length === 15 && Math.abs(topology[0].j_hz - 12) < 1e-12, 'topology couplings');
  assert(Math.abs(topology[2].j_hz - 7) < 1e-12 && topology[2].n_bonds === 3, 'topology 3J');
  const ethanolCoords = JSON.stringify(JSON.parse(wasm.embed('CCO', 42)).coords);
  const geometry = JSON.parse(wasm.predict_nmr_couplings('CCO', ethanolCoords));
  assert(geometry.length === 15, '3D couplings');
  assert(Math.abs(geometry[2].j_hz - 2.9339573205068037) < 1e-9, '3D first vicinal');
  assert(Math.abs(geometry[3].j_hz - 11.923813860432517) < 1e-9, '3D second vicinal');
  for (const [smiles, coords] of [
    ['', '[]'],
    ['not_a_smiles', '[]'],
    ['CCO', '[0,0,0]'],
    ['CCO', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]'],
  ]) {
    assert(
      JSON.parse(wasm.predict_nmr_couplings(smiles, coords)).error !== undefined,
      `invalid coupling input ${smiles}/${coords} must be an error`,
    );
  }

  for (const coords of [
    '[0,0,0,0.9572,0,0,-0.239987,0.927297]',
    '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]',
    '[0,0,0,NaN,0,0,-0.24,0.93,0]',
  ]) {
    assert(
      JSON.parse(wasm.compute_nmr_spectrum_with_coords('O', coords, '1H', 0.02, 0, 12, 1000)).error !== undefined,
      'invalid NMR triplets must be an error',
    );
    assert(
      JSON.parse(wasm.predict_nmr_couplings('O', coords)).error !== undefined,
      'invalid coupling triplets must be an error',
    );
  }
  for (const args of [
    ['O', water, '1H', -0.01, 0, 12, 1000],
    ['O', water, '1H', Number.NaN, 0, 12, 1000],
    ['O', water, '1H', 0.02, 10, 0, 1000],
    ['O', water, '1H', 0.02, 0, 12, 1],
    ['O', water, '1H', 0.02, 0, 12, -1],
    ['O', water, '1H', 0.02, 0, 12, 1.5],
    ['O', water, '1H', 0.02, 0, 12, Number.NaN],
    ['O', water, 'foo', 0.02, 0, 12, 1000],
    ['', '[]', '1H', 0.02, 0, 12, 1000],
  ]) {
    assert(
      JSON.parse(wasm.compute_nmr_spectrum_with_coords(...args)).error !== undefined,
      'invalid NMR parameters must be an error',
    );
  }
  for (const n of [-1, 1.5, Number.NaN]) {
    assert(
      JSON.parse(wasm.compute_nmr_spectrum('CCO', '1H', 0.02, 0, 12, n)).error !== undefined,
      `invalid NMR n_points ${n} must be an error`,
    );
  }
  assert(
    JSON.parse(wasm.compute_nmr_spectrum('', '1H', 0.02, 0, 12, 1000)).error !== undefined,
    'empty NMR SMILES must be an error',
  );
});

test('NMR shifts validate SMILES and report ethanol values', () => {
  const result = JSON.parse(wasm.predict_nmr_shifts('CCO'));
  assert(result.h_shifts.length === 6 && result.c_shifts.length === 2, 'ethanol shift counts');
  assert(Math.abs(result.h_shifts[0].shift_ppm - 1.11) < 1e-9 && result.h_shifts[0].environment === 'sp3_methyl', 'methyl H');
  assert(Math.abs(result.h_shifts[3].shift_ppm - 3.57) < 1e-9, 'methylene H');
  assert(result.h_shifts[5].shift_ppm === 2.5, 'OH H');
  assert(Math.abs(result.c_shifts[0].shift_ppm - 16.9) < 1e-9, 'methyl C');
  assert(Math.abs(result.c_shifts[1].shift_ppm - 55.8) < 1e-9, 'methylene C');
  assert(
    result.h_shifts.concat(result.c_shifts).every(
      (shift) => Number.isFinite(shift.shift_ppm) && shift.confidence >= 0 && shift.confidence <= 1,
    ),
    'finite shift payload',
  );
  for (const smiles of ['', '   ', 'Q', 'C1CC']) {
    assert(JSON.parse(wasm.predict_nmr_shifts(smiles)).error !== undefined, `invalid shift SMILES '${smiles}'`);
  }
});

test('a SMILES with ignored fragments carries a warning', () => {
  const parsed = JSON.parse(wasm.parse_smiles('CCO.O'));
  assert(parsed.num_atoms === 9 && parsed.warning.includes('3 of 12 atoms'), 'parse warning');
  assert(JSON.parse(wasm.embed('CCO.O', 42)).warning !== undefined, 'embed warning');
  assert(JSON.parse(wasm.compute_tpsa('CCO.O')).warning !== undefined, 'tpsa warning');
  assert(JSON.parse(wasm.parse_smiles('CCO')).warning === undefined, 'no warning for one fragment');
  for (const batch of [
    JSON.parse(wasm.embed_batch('CCO\nCCO.O', 42)),
    JSON.parse(wasm.compute_ecfp_batch('["CCO","CCO.O"]', 2, 1024)),
  ]) {
    assert(batch.length === 2 && batch[0].warning === undefined, 'batch entry without warning');
    assert(batch[1].warning.includes('3 of 12 atoms'), 'batch entry warning');
  }
  assert(
    JSON.parse(wasm.compute_nmr_spectrum('CCO.O', '1H', 0.01, 0, 10, 100)).warning !== undefined,
    'spectrum warning',
  );
  const message = wasm.fragment_warning('CCO.O');
  assert(message.includes('3 of 12 atoms'), 'fragment_warning text');
  assert(wasm.fragment_warning('CCO') === undefined, 'no fragment_warning for one fragment');
  // Arrays have no field for it, so it goes to the console.
  const original = console.warn;
  const printed = [];
  console.warn = (text) => printed.push(text);
  try {
    wasm.embed_coords_typed('CCO.O', 42);
    wasm.embed_typed('CCO.O', 42n);
    wasm.predict_nmr_shifts_for_nucleus('CCO.O', '1H');
    wasm.predict_nmr_couplings('CCO.O', '[]');
    wasm.compute_hose_codes('CCO.O', 2);
    wasm.predict_nmr_shifts_for_nucleus('CCO', '1H');
  } finally {
    console.warn = original;
  }
  assert(printed.length === 5 && printed.every((text) => text === message), 'console warnings');
});

test('NMR shifts follow solvent, pH and geometry', () => {
  const run = (smiles, conditions) =>
    JSON.parse(wasm.predict_nmr_shifts_with_conditions(smiles, JSON.stringify(conditions)));
  const plain = JSON.parse(wasm.predict_nmr_shifts('CCO'));
  assert(JSON.stringify(run('CCO', {})) === JSON.stringify(plain), 'default conditions');
  assert(run('CCO', { solvent: 'DMSO-d6' }).h_shifts[5].shift_ppm > 3.5, 'O-H in DMSO');
  const carboxyl = (ph) => run('CC(=O)O', { ph }).c_shifts[1].shift_ppm;
  assert(carboxyl(9) > carboxyl(2) + 3, 'carboxylate');
  assert(run('CC(=O)O', { ph: 4.8, pka: [[3, 1]] }).c_shifts[1].shift_ppm > carboxyl(4.8), 'given pKa');
  const flat = JSON.parse(wasm.embed('C1CCCCC1', 42)).coords;
  const positions = [];
  for (let i = 0; i < flat.length; i += 3) positions.push(flat.slice(i, i + 3));
  const ring = run('C1CCCCC1', { positions }).h_shifts.map((s) => s.shift_ppm);
  assert(Math.max(...ring) - Math.min(...ring) > 0.2, 'axial and equatorial protons');
  for (const bad of [{ solvent: 'mercury' }, { pH: 7 }, { positions: [[0, 0, 0]] }, { pka: [[99, 1]] }]) {
    assert(run('CCO', bad).error !== undefined, `invalid conditions ${JSON.stringify(bad)}`);
  }
  assert(JSON.parse(wasm.predict_nmr_shifts_with_conditions('CCO', '')).error !== undefined, 'empty JSON');
});

test('descriptors include the hydrogen-suppressed counts', () => {
  const d = JSON.parse(wasm.compute_ml_descriptors('CC(=O)Oc1ccccc1C(=O)O'));
  assert(d.n_rotatable_bonds === 5 && d.n_rotatable_bonds_heavy === 3, 'aspirin rotatable bonds');
  assert(JSON.parse(wasm.compute_ml_descriptors('CCCC')).wiener_index_heavy === 10, 'butane Wiener index');
});

test('coincident atoms are an error in every quantum method', () => {
  for (const f of [wasm.compute_pm3, wasm.compute_xtb]) {
    const r = JSON.parse(f('[8,1,1]', '[0,0,0,0,0.76,0.59,0,0,0]'));
    assert(r.error !== undefined && r.error.includes('coincide'), 'coincident atoms');
  }
});

test('NMR shifts for one nucleus validate labels and SMILES', () => {
  const h = JSON.parse(wasm.predict_nmr_shifts_for_nucleus('CCO', '1H'));
  assert(Array.isArray(h) && h.length === 6, 'H shifts');
  assert(Math.abs(h[0].shift_ppm - 1.11) < 1e-9 && h[0].environment === 'sp3_methyl', 'H shift payload');

  const carbon = JSON.parse(wasm.predict_nmr_shifts_for_nucleus('CCO', '13C'));
  assert(carbon.length === 2 && Math.abs(carbon[0].shift_ppm - 16.9) < 1e-9, 'C shifts');

  const deuterium = JSON.parse(wasm.predict_nmr_shifts_for_nucleus('CCO', '2H'));
  assert(deuterium.length === 6 && Math.abs(deuterium[0].shift_ppm - 1.11) < 1e-9, 'D shifts');
  assert(deuterium[0].environment.endsWith('_relative'), 'D environment');

  const chlorine = JSON.parse(wasm.predict_nmr_shifts_for_nucleus('[Cl]', '35Cl'));
  assert(chlorine.length === 1 && Math.abs(chlorine[0].shift_ppm + 25.5) < 1e-12, 'Cl shifts');
  assert(JSON.parse(wasm.predict_nmr_shifts_for_nucleus('CCO', '35Cl')).length === 0, 'absent nucleus');

  for (const [smiles, nucleus] of [['', '1H'], ['not_a_smiles', '1H'], ['CCO', 'nope'], ['CCO', '']]) {
    assert(
      JSON.parse(wasm.predict_nmr_shifts_for_nucleus(smiles, nucleus)).error !== undefined,
      `invalid nucleus lookup ${smiles}/${nucleus} must be an error`,
    );
  }
});

test('CPM surface and GIAO NMR validate controls', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const surface = JSON.parse(wasm.compute_cpm_surface('[8,1,1]', water, 3.5, 5.5, 10, 78.5));
  assert(!surface.error, `CPM surface error: ${surface.error}`);
  assert(surface.mu_values.length === 10 && surface.all_converged === true, 'CPM grid');
  assert(Math.abs(surface.mu_values[0] - 3.5) < 1e-12, 'CPM first mu');
  assert(Math.abs(surface.total_charge[0] + 0.886844087496441) < 1e-12, 'CPM first charge');
  assert(Math.abs(surface.capacitance[0] - 0.23328554692789338) < 1e-12, 'CPM capacitance');
  const molecule = JSON.parse(wasm.compute_cpm_charges('[8,1,1]', water, 4.44, 78.5, true));
  assert(Math.abs(molecule.total_charge) < 1e-9, 'a molecule is neutral inside its gap');
  const window = JSON.parse(wasm.compute_cpm_surface('[8,1,1]', water, 3.5, 15.5, 25, 78.5, true));
  assert(Math.abs(window.total_charge[0]) < 1e-9 && window.total_charge[24] > 0.1, 'molecular scan');
  const [oldSign, newSign] = [-4.44, 4.44].map((mu) => JSON.parse(wasm.compute_cpm_charges('[8,1,1]', water, mu, 78.5)));
  assert(!oldSign.error && oldSign.total_charge === newSign.total_charge, 'the sign of 3.4.0 is accepted');
  for (const args of [
    ['[8,1,1]', water, 5.5, 3.5, 10, 78.5],
    ['[8,1,1]', water, 4.44, 4.44, 10, 78.5],
    ['[8,1,1]', water, Number.NaN, 5.5, 10, 78.5],
    ['[8,1,1]', water, 3.5, 5.5, 1, 78.5],
    ['[8,1,1]', water, 3.5, 5.5, 10, 0.5],
    ['[]', '[]', 3.5, 5.5, 10, 78.5],
  ]) {
    assert(JSON.parse(wasm.compute_cpm_surface(...args)).error !== undefined, 'invalid CPM surface');
  }

  const giao = JSON.parse(wasm.compute_giao_nmr('[8,1,1]', water, '1H', 0, 1, 100, false, false));
  assert(!giao.error, `GIAO error: ${giao.error}`);
  assert(giao.nucleus === '1H' && giao.method === 'RHF/GIAO' && giao.basis_set === 'STO-3G', 'GIAO method');
  assert(giao.scf_converged === true && giao.scf_iterations === 8, 'GIAO SCF');
  assert(giao.n_target_atoms === 2 && giao.chemical_shifts.length === 2, 'GIAO targets');
  assert(Math.abs(giao.chemical_shifts[0] - 20.571745539049964) < 1e-12, 'GIAO shift');
  for (const coords of [
    '[0,0,0,0.9572,0,0,-0.239987,0.927297]',
    '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]',
    '[0,0,0,NaN,0,0,-0.24,0.93,0]',
  ]) {
    assert(
      JSON.parse(wasm.compute_giao_nmr('[8,1,1]', coords, '1H', 0, 1, 100, false, false)).error !== undefined,
      'invalid GIAO coordinates',
    );
  }
  const anion = JSON.parse(
    wasm.compute_giao_nmr('[8]', '[0,0,0]', '17O', -2, 1, 50, false, false),
  );
  assert(!anion.error, `GIAO anion error: ${anion.error}`);
  assert(anion.charge === -2 && anion.multiplicity === 1, 'GIAO anion charge');
  assert(Math.abs(anion.total_energy_hartree + 72.31180548524047) < 1e-9, 'GIAO anion energy');
  for (const [charge, mult, iter] of [[10, 1, 50], [0, 0, 50], [0, 1, 0], [0, 1, -1], [0, 1, 1.5]]) {
    assert(
      JSON.parse(
        wasm.compute_giao_nmr('[8]', '[0,0,0]', '17O', charge, mult, iter, false, false),
      ).error !== undefined,
      `invalid GIAO config ${charge}/${mult}/${iter} must be an error`,
    );
  }
});

test('DOS reports the full-precision energy grid', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const dos = JSON.parse(wasm.compute_dos('[8,1,1]', water, 0.3, -30, 5, 500));
  assert(!dos.error, `DOS error: ${dos.error}`);
  assert(dos.energies.length === 500 && dos.total_dos.length === 500, 'DOS grid');
  assert(dos.energies[0] === -30 && dos.energies[499] === 5, 'DOS window');
  assert(Math.abs(dos.energies[1] + 29.929859719438877) < 1e-12, 'DOS grid precision');
  assert(Math.abs(dos.total_dos[0] - 4.235099171023379e-26) < 1e-30, 'DOS first value');
  assert(Math.abs(Math.max(...dos.total_dos) - 1.486306473294003) < 1e-12, 'DOS maximum');
  assert(dos.n_atoms_pdos === 3, 'PDOS count');
  for (const args of [
    ['[8,1,1]', water, 0, -30, 5, 500],
    ['[8,1,1]', water, -1, -30, 5, 500],
    ['[8,1,1]', water, 0.3, 5, -30, 500],
    ['[8,1,1]', water, 0.3, Number.NaN, 5, 500],
    ['[8,1,1]', water, 0.3, -30, 5, 1],
    ['[8,1,1]', water, 0.3, -30, 5, -1],
    ['[8,1,1]', water, 0.3, -30, 5, 2.5],
    ['[8,1,1]', water, 0.3, -30, 5, Number.NaN],
    ['[8,1,1]', water.slice(0, -2), 0.3, -30, 5, 500],
  ]) {
    assert(JSON.parse(wasm.compute_dos(...args)).error !== undefined, 'invalid DOS input');
  }
  for (const z of [0, 119, 104]) {
    assert(
      JSON.parse(wasm.compute_dos(`[${z}]`, '[0,0,0]', 0.3, -30, 5, 500)).error !== undefined,
      `invalid DOS element Z=${z} must be an error`,
    );
  }
});

test('HTST rates and sweeps validate their state', () => {
  const rate = JSON.parse(wasm.compute_htst_rate(0.2, -0.1, 300));
  assert(!rate.error, `HTST error: ${rate.error}`);
  assert(Math.abs(rate.forward_rate_s_inv - 2729583501.679446) < 1e-3, 'HTST forward');
  assert(Math.abs(rate.reverse_rate_s_inv - 57038792.46247201) < 1e-3, 'HTST reverse');
  assert(Math.abs(rate.equilibrium_constant - 47.85486129418576) < 1e-12, 'HTST K');
  const sweep = JSON.parse(wasm.compute_htst_sweep(0.2, -0.1, '[300,400]'));
  assert(!sweep.error && sweep.length === 2, 'HTST sweep length');
  assert(Math.abs(sweep[1].forward_rate_s_inv - 25176662146.366444) < 1e-3, 'HTST hot rate');
  for (const args of [
    [0.2, -0.1, 0],
    [0.2, -0.1, -1],
    [0.2, -0.1, Number.NaN],
    [-0.1, -0.1, 300],
    [0.2, Number.NaN, 300],
  ]) {
    assert(JSON.parse(wasm.compute_htst_rate(...args)).error !== undefined, 'invalid HTST state');
  }
  for (const temps of ['[]', '[300,0]', '[300,null]', '[300,-1]']) {
    assert(JSON.parse(wasm.compute_htst_sweep(0.2, -0.1, temps)).error !== undefined, 'invalid HTST sweep');
  }
});

test('QM/MM mechanical embedding gates xTB to closed-shell singlets', () => {
  const system = JSON.stringify({
    qm_elements: [8, 1, 1],
    qm_positions: [[0, 0, 0], [0.9572, 0, 0], [-0.239987, 0.927297, 0]],
    mm_elements: [8],
    mm_positions: [[0, 0, 5]],
    mm_charges: [-0.5],
  });
  const uhf = JSON.parse(
    wasm.compute_qmmm_energy(
      system,
      JSON.stringify({ method: 'uhf', qm_charge: 0, qm_multiplicity: 1, include_mm_mm: true }),
    ),
  );
  assert(!uhf.error, `QM/MM UHF error: ${uhf.error}`);
  assert(uhf.n_qm === 3 && uhf.n_mm === 1, 'QM/MM sizes');
  assert(Math.abs(uhf.total_energy_kcal_mol + 47039.76176888472) < 1e-6, 'QM/MM total');
  assert(
    Math.abs(
      uhf.qm_energy_kcal_mol + uhf.qm_mm_energy_kcal_mol + uhf.mm_mm_energy_kcal_mol -
        uhf.total_energy_kcal_mol,
    ) < 1e-9,
    'QM/MM decomposition',
  );
  const xtb = JSON.parse(
    wasm.compute_qmmm_energy(
      system,
      JSON.stringify({ method: 'xtb', qm_charge: 0, qm_multiplicity: 1, include_mm_mm: true }),
    ),
  );
  assert(!xtb.error && Math.abs(xtb.total_energy_kcal_mol + 3181.3724089093485) < 1e-6, 'QM/MM xTB');
  for (const multiplicity of [2, 3]) {
    assert(
      JSON.parse(
        wasm.compute_qmmm_energy(
          system,
          JSON.stringify({ method: 'xtb', qm_charge: 0, qm_multiplicity: multiplicity }),
        ),
      ).error !== undefined,
      'xTB open-shell multiplicity must be rejected',
    );
  }
  assert(JSON.parse(wasm.compute_qmmm_energy('not-json', '{}')).error !== undefined, 'bad system JSON');
  assert(JSON.parse(wasm.compute_qmmm_energy(system, 'not-json')).error !== undefined, 'bad config JSON');
});

test('Microkinetic network and steady-state solvers validate frames and tolerance', () => {
  const network = JSON.parse(wasm.solve_microkinetic_network('', 20));
  assert(!network.error, `network error: ${network.error}`);
  assert(network.n_steps === 20 && network.n_rates === 1, 'network shape');
  assert(network.final_populations.length === 2, 'network populations');
  assert(
    Math.abs(network.final_populations[0] + network.final_populations[1] - 1) < 1e-12,
    'network mass',
  );
  const steady = JSON.parse(wasm.solve_microkinetic_steady_state('', 20, 1e-10));
  assert(!steady.error, `steady error: ${steady.error}`);
  assert(steady.tol === 1e-10 && steady.final_populations.length === 2, 'steady shape');
  assert(Number.isFinite(steady.residual), 'steady residual');

  const diagnostics = JSON.parse(wasm.extract_kinetics_diagnostics('', 20));
  assert(!diagnostics.error, `diagnostics error: ${diagnostics.error}`);
  assert(diagnostics.is_steady_state === false, 'demo is not steady');
  assert(Math.abs(diagnostics.max_population - 0.9800069400037741) < 1e-15, 'diagnostics max population');
  assert(Math.abs(diagnostics.total_population - 1.0000000000000002) < 1e-15, 'diagnostics total');
  assert(
    Math.abs(diagnostics.mass_conservation_error - 2.220446049250313e-16) < 1e-18,
    'diagnostics mass error',
  );
  assert(Math.abs(diagnostics.max_rate_of_change - 7.94623340044654e-6) < 1e-15, 'diagnostics rate');
  assert(
    wasm.extract_kinetics_diagnostics('', 20) === wasm.extract_kinetics_diagnostics_wasm('', 20),
    'diagnostics alias',
  );

  const custom = JSON.stringify({
    species: ['A', 'B'],
    steps: [{
      step_id: 'A->B',
      activation_free_energy_ev: 0.5,
      reaction_free_energy_ev: -0.1,
      prefactor_s_inv: null,
    }],
    stoichiometry: [[[0, -1.0], [1, 1.0]]],
    initial_populations: [1.0, 0.0],
    total_time_s: 0.001,
    n_frames: 2,
    state: {temperature_k: 298.15, pressure_bar: 1.0},
  });
  const fast = JSON.parse(wasm.extract_kinetics_diagnostics(custom, 2));
  const slow = JSON.parse(wasm.extract_kinetics_diagnostics(custom, 20));
  assert(Math.abs(fast.max_rate_of_change - 980.0069400033173) < 1e-9, 'two-frame rate');
  assert(Math.abs(slow.max_rate_of_change - 7.94623340044654e-6) < 1e-15, 'n_steps overrides n_frames');
  assert(JSON.parse(wasm.solve_microkinetic_network(custom, 20)).n_steps === 20, 'solve overrides n_frames');
  assert(
    JSON.parse(wasm.solve_microkinetic_steady_state(custom, 2, 1e-10)).n_steps === 2,
    'steady overrides n_frames',
  );

  for (const n of [0, 1, -1, 1.5, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(JSON.parse(wasm.extract_kinetics_diagnostics('', n)).error !== undefined, `bad diagnostics frames ${n}`);
    assert(JSON.parse(wasm.solve_microkinetic_network('', n)).error !== undefined, `bad network frames ${n}`);
    assert(JSON.parse(wasm.solve_microkinetic_steady_state('', n, 1e-10)).error !== undefined, `bad steady frames ${n}`);
  }
  for (const tol of [0, -1, Number.NaN, Number.POSITIVE_INFINITY]) {
    assert(JSON.parse(wasm.solve_microkinetic_steady_state('', 20, tol)).error !== undefined, 'bad tolerance');
  }
  for (const bad of ['not-json', '[]', '{}']) {
    assert(JSON.parse(wasm.extract_kinetics_diagnostics(bad, 20)).error !== undefined, 'bad diagnostics JSON');
    assert(JSON.parse(wasm.solve_microkinetic_network(bad, 20)).error !== undefined, 'bad network JSON');
    assert(JSON.parse(wasm.solve_microkinetic_steady_state(bad, 20, 1e-10)).error !== undefined, 'bad steady JSON');
  }
});

test('k-mesh validates dimensions, centering and size', () => {
  const mesh = JSON.parse(wasm.compute_kmesh('[3,3,1]', 'gamma'));
  assert(!mesh.error, `k-mesh error: ${mesh.error}`);
  assert(mesh.n_points === 9 && mesh.weights.length === 9, 'gamma mesh size');
  assert(Math.abs(mesh.weights.reduce((a, b) => a + b, 0) - 1) < 1e-12, 'mesh weights');
  assert(mesh.fractional_coords.some((p) => Math.abs(p[0]) < 1e-15 && Math.abs(p[1]) < 1e-15), 'gamma point');
  for (const grid of ['[0,2,2]', '[-1,2,2]', '[1048577,1,1]']) {
    assert(JSON.parse(wasm.compute_kmesh(grid, 'monkhorst-pack')).error !== undefined, 'invalid grid');
  }
  assert(JSON.parse(wasm.compute_kmesh('[2,2,2]', 'unknown')).error !== undefined, 'invalid centering');
});

test('Ensemble J-couplings validate conformer size and finiteness', () => {
  const coords = JSON.stringify(JSON.parse(wasm.embed('CCO', 42)).coords);
  const couplings = JSON.parse(
    wasm.compute_ensemble_j_couplings('CCO', `[${coords}]`, '[0]', 298.15),
  );
  assert(!couplings.error && couplings.length > 0, 'ensemble couplings');
  assert(couplings.every((c) => Number.isFinite(c.j_hz)), 'finite couplings');
  const short = JSON.stringify(JSON.parse(coords).slice(0, -3));
  const long = JSON.stringify([...JSON.parse(coords), 1, 2, 3]);
  for (const [conformers, energies, temperature] of [
    ['[]', '[0]', 298.15],
    [`[${short}]`, '[0]', 298.15],
    [`[${long}]`, '[0]', 298.15],
    [`[${coords},${short}]`, '[0,1]', 298.15],
    [`[${coords}]`, '[0]', 0],
    [`[${coords}]`, '[null]', 298.15],
  ]) {
    assert(
      JSON.parse(
        wasm.compute_ensemble_j_couplings('CCO', conformers, energies, temperature),
      ).error !== undefined,
      'invalid ensemble J input must be an error',
    );
  }
});

test('GSM+MBH+HTST adapter reports a measured ethane barrier', () => {
  const reactant = JSON.stringify([
    -0.7622005939483643, -0.005560997873544693, -0.06853387504816055,
    0.7405127882957458, -0.03335829824209213, 0.02481810934841633,
    -1.1345206499099731, -0.16261477768421173, 0.9831891059875488,
    -1.065557837486267, 1.0133341550827026, -0.3401004374027252,
    -1.2027016878128052, -0.8066222071647644, -0.6562017798423767,
    1.0532429218292236, 0.8923130631446838, 0.5541571974754333,
    1.2244774103164673, 0.046977680176496506, -0.9764147400856018,
    1.1467477083206177, -0.94446861743927, 0.4790864884853363,
  ]);
  const product = JSON.stringify([
    -0.7622005939483643, -0.005560997873544693, -0.06853387504816055,
    0.7405127882957458, -0.03335829824209213, 0.02481810934841633,
    -1.1345206499099731, -0.16261477768421173, 0.9831891059875488,
    -1.065557837486267, 1.0133341550827026, -0.3401004374027252,
    -1.2027016878128052, -0.8066222071647644, -0.6562017798423767,
    1.0166638527471474, -0.9459421551808677, 0.5956059592434211,
    1.138005458612453, 0.8061207930075355, 0.6415978722955222,
    1.2531789627994288, 0.038952066795897966, -0.9413357028920126,
  ]);
  const result = JSON.parse(
    wasm.analyze_gsm_mbh_htst_step(
      'CC', reactant, product, 'uff', 298.15, 1.0,
    ),
  );
  assert(!result.error, `GSM+MBH+HTST error: ${result.error}`);
  assert(
    wasm.analyze_gsm_mbh_htst_step_wasm('CC', reactant, product, 'uff', 298.15, 1.0) ===
      wasm.analyze_gsm_mbh_htst_step('CC', reactant, product, 'uff', 298.15, 1.0),
    'GSM+MBH+HTST alias',
  );
  assert(result.method === 'uff' && result.converged === true, 'adapter metadata');
  assert(Math.abs(result.barrier_kcal_mol - 2.712040845454513) < 1e-9, 'barrier');
  assert(Math.abs(result.imaginary_frequency_cm1 + 130.3837788456876) < 1e-6, 'imaginary mode');
  assert(result.n_nodes === 11 && result.energy_evaluations > 0, 'path metadata');
  for (const args of [
    ['CC', reactant.slice(0, -2), product, 'uff', 298.15, 1.0],
    ['CC', reactant, product.slice(0, -2), 'uff', 298.15, 1.0],
    ['CC', reactant, reactant, 'uff', 298.15, 1.0],
    ['CC', reactant, product, 'uff', 0, 1.0],
    ['CC', reactant, product, 'uff', 298.15, 0],
  ]) {
    assert(
      JSON.parse(wasm.analyze_gsm_mbh_htst_step(...args)).error !== undefined,
      'invalid GSM+MBH+HTST input must be an error',
    );
  }
});

test('Thermal-property chart rejects non-finite ln(K)', () => {
  const chart = JSON.parse(wasm.compute_thermal_prop_chart(0.2, 10, '[300,400]'));
  assert(!chart.error, `thermal chart error: ${chart.error}`);
  assert(chart.series.map((s) => s.series_id).join(',') === 'arrhenius,equilibrium_constant', 'series');
  assert(chart.series.every((s) => s.y.every(Number.isFinite)), 'finite chart');
  assert(Math.abs(chart.series[1].y[0] + 386.81727071834405) < 1e-9, 'ln K');
  for (const dg of [100, -100]) {
    assert(
      JSON.parse(wasm.compute_thermal_prop_chart(0.2, dg, '[300,400]')).error !== undefined,
      'non-finite ln K must be an error',
    );
  }
  assert(
    JSON.parse(wasm.compute_thermal_prop_chart(0.2, 10, '[]')).error !== undefined,
    'empty temperature grid must be an error',
  );
});

test('Trajectory and reaction-coordinate charts validate endpoints', () => {
  const reactant = JSON.stringify(JSON.parse(wasm.embed('CC', 1)).coords);
  const product = JSON.stringify(JSON.parse(wasm.embed('CC', 2)).coords);
  const trajectory = JSON.parse(
    wasm.compute_trajectory_chart('CC', reactant, product, 'uff'),
  );
  assert(!trajectory.error, `trajectory error: ${trajectory.error}`);
  assert(trajectory.title === 'GSM Trajectory', 'trajectory title');
  assert(trajectory.series.length === 2 && trajectory.series[0].x.length === 11, 'trajectory series');
  assert(Math.abs(trajectory.series[0].y[0] - 1.7475424004842728) < 1e-9, 'trajectory energy');
  assert(Math.abs(trajectory.series[1].y[1] - 0.7644343412211119) < 1e-9, 'trajectory distance');
  const coordinate = JSON.parse(
    wasm.compute_reaction_coordinate_chart('CC', reactant, product, 'uff'),
  );
  assert(!coordinate.error, `coordinate error: ${coordinate.error}`);
  assert(coordinate.title === 'Reaction Coordinate', 'coordinate title');
  assert(Math.abs(coordinate.series[0].x[1] - 0.7644343412211119) < 1e-9, 'reaction coordinate');
  for (const fn of ['compute_trajectory_chart', 'compute_reaction_coordinate_chart']) {
    assert(
      JSON.parse(wasm[fn]('CC', reactant, reactant, 'uff')).error !== undefined,
      'identical endpoints must be an error',
    );
    assert(
      JSON.parse(wasm[fn]('CC', reactant, product, 'foo')).error !== undefined,
      'invalid backend must be an error',
    );
  }
});

test('SASA and non-polar solvation reject dummy elements', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const sasa = JSON.parse(wasm.compute_sasa('[8,1,1]', water, 1.4));
  assert(!sasa.error, `SASA error: ${sasa.error}`);
  assert(Math.abs(sasa.total_sasa - 121.6332155479927) < 1e-9, 'SASA total');
  assert(sasa.atom_sasa.length === 3 && sasa.num_points === 0, 'SASA metadata');
  const nonpolar = JSON.parse(wasm.compute_nonpolar_solvation('[8,1,1]', water, 1.4));
  assert(!nonpolar.error, `nonpolar error: ${nonpolar.error}`);
  assert(Math.abs(nonpolar.energy_kcal_mol + 8.460725614067538) < 1e-9, 'nonpolar energy');
  for (const elements of ['[0,1,1]', '[119,1,1]']) {
    assert(JSON.parse(wasm.compute_sasa(elements, water, 1.4)).error !== undefined, 'invalid SASA element');
    assert(
      JSON.parse(wasm.compute_nonpolar_solvation(elements, water, 1.4)).error !== undefined,
      'invalid nonpolar element',
    );
  }
});

test('ALPB solvation and Born radii validate elements and parameters', () => {
  const water = '[0,0,0,0.757,0.586,0,-0.757,0.586,0]';
  const charges = '[-0.834,0.417,0.417]';
  const result = JSON.parse(
    wasm.compute_alpb_solvation('[8,1,1]', water, charges, 78.5, 1.4, 0.005),
  );
  assert(!result.error, `ALPB error: ${result.error}`);
  assert(Math.abs(result.electrostatic_energy + 10.756620450688859) < 1e-9, 'ALPB electrostatic');
  assert(Math.abs(result.nonpolar_energy - 0.6081346422326648) < 1e-9, 'ALPB nonpolar');
  assert(Math.abs(result.total_energy + 10.148485808456194) < 1e-9, 'ALPB total');
  assert(Math.abs(result.alpb_factor - 0.9927734691268697) < 1e-12, 'ALPB factor');
  const radii = JSON.parse(wasm.compute_alpb_born_radii('[8,1,1]', water, 1.4));
  assert(!radii.error, `Born radii error: ${radii.error}`);
  assert(Math.abs(radii.radii[0] - 1.474860791359857) < 1e-12, 'Born radius');
  assert(radii.intrinsic.join(',') === '1.52,1.2,1.2', 'intrinsic radii');
  for (const args of [
    ['[0,1,1]', water, charges, 78.5, 1.4, 0.005],
    ['[119,1,1]', water, charges, 78.5, 1.4, 0.005],
    ['[8,1,1]', water, charges, 0, 1.4, 0.005],
    ['[8,1,1]', water, charges, 78.5, -1, 0.005],
    ['[8,1,1]', water, charges, 78.5, 1.4, -0.005],
  ]) {
    assert(
      JSON.parse(wasm.compute_alpb_solvation(...args)).error !== undefined,
      'invalid ALPB input must be an error',
    );
  }
  assert(
    JSON.parse(wasm.compute_alpb_born_radii('[8,1,1]', water, Number.NaN)).error !== undefined,
    'invalid probe radius must be an error',
  );
});

test('Multi-method DOS covers EHT/PM3/xTB/GFN/HF-3c and validates geometry', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const expected = {
    eht: [6, -14.800000000000008, -0.24947397393836696, 14.550526026061634],
    pm3: [6, -12.3334224527889, 4.078555849741843, 16.41197830253074],
    xtb: [6, -12.176969511655383, 2.4622610263824396, 14.639230538037822],
    gfn1: [8, -13.620885348543013, -4.292044171573016, 9.328841176969997],
    gfn2: [6, -12.176969511655383, 2.4622610263824396, 14.639230538037822],
    hf3c: [7, -10.64592845477208, 16.472896732086202, 27.11882518685828],
  };
  for (const [method, [nOrb, homo, lumo, gap]] of Object.entries(expected)) {
    const dos = JSON.parse(
      wasm.compute_dos_multimethod('[8,1,1]', water, method, 0.3, -30, 5, 64),
    );
    assert(!dos.error, `${method} DOS error: ${dos.error}`);
    assert(dos.method === method && dos.orbital_energies.length === nOrb, `${method} metadata`);
    assert(Math.abs(dos.homo_energy - homo) < 1e-9, `${method} HOMO`);
    assert(Math.abs(dos.lumo_energy - lumo) < 1e-9, `${method} LUMO`);
    assert(Math.abs(dos.gap - gap) < 1e-9, `${method} gap`);
    assert(dos.energies.every(Number.isFinite) && dos.total_dos.every(Number.isFinite), `${method} finite`);
  }
  for (const coords of [
    '[0,0,0,0.9572,0,0,-0.239987,0.927297]',
    '[0,0,0,NaN,0,0,-0.24,0.93,0]',
    '[]',
  ]) {
    assert(
      JSON.parse(wasm.compute_dos_multimethod('[8,1,1]', coords, 'eht', 0.3, -30, 5, 64)).error !== undefined,
      'invalid multi-method DOS geometry must be an error',
    );
  }
});

test('Orbital mesh validates padding, isovalue and MO index', () => {
  const water = '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]';
  const mesh = JSON.parse(
    wasm.compute_orbital_mesh('[8,1,1]', water, 'eht', 0, 0.4, 3, 0.02),
  );
  assert(mesh.mesh.num_triangles > 0, `triangles = ${mesh.mesh.num_triangles}`);
  assert(Number.isFinite(mesh.gap), `gap = ${mesh.gap}`);
  assert(mesh.mesh.vertices.length === mesh.mesh.normals.length, 'vertex/normal parity');
  for (const [key, value] of [
    ['padding', -1],
    ['padding', Number.NaN],
    ['isovalue', Number.NaN],
    ['isovalue', Number.POSITIVE_INFINITY],
    ['mo_index', 9999],
  ]) {
    const args = { padding: 3, isovalue: 0.02, mo_index: 0, [key]: value };
    const result = JSON.parse(
      wasm.compute_orbital_mesh(
        '[8,1,1]', water, 'eht', args.mo_index, 0.4, args.padding, args.isovalue,
      ),
    );
    assert(result.error !== undefined, `invalid ${key}=${value}`);
  }
  assert(
    JSON.parse(wasm.compute_orbital_mesh('[8,1,1]', water, 'dft', 0, 0.4, 3, 0.02)).error !== undefined,
    'unknown method must be an error',
  );
});

test('Multi-backend MD validates elements, backend and thermostat', () => {
  const embedded = JSON.parse(wasm.embed('CCO', 42));
  const coords = JSON.stringify(embedded.coords);
  const elements = JSON.stringify(embedded.elements);
  const traj = JSON.parse(
    wasm.compute_md_trajectory_with_method(
      'CCO', coords, elements, 5, 0.25, 42, 300, 'uff',
    ),
  );
  assert(traj.frames.length === 6, `frames = ${traj.frames.length}`);
  assert(traj.frames.every((f) => f.coords.every(Number.isFinite)), 'finite coordinates');
  assert(traj.energy_drift_percent === null, 'thermostatted drift is null');
  assert(
    JSON.parse(
      wasm.compute_md_trajectory_with_method(
        'CCO', coords, elements, 5, 0.25, 42, 300, 'foo',
      ),
    ).error !== undefined,
    'unknown backend must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_md_trajectory_with_method(
        'CCO', coords, '[6,6]', 5, 0.25, 42, 300, 'uff',
      ),
    ).error !== undefined,
    'element count mismatch must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_md_trajectory_with_method(
        'CCO', coords, elements, 5, 0, 42, 300, 'uff',
      ),
    ).error !== undefined,
    'zero dt must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_md_trajectory_with_method(
        'CCO', coords, elements, 5, 0.25, 42, -1, 'uff',
      ),
    ).error !== undefined,
    'negative thermostat target must be an error',
  );
});

test('1D reaction dynamics validates scope and config', () => {
  const config = JSON.stringify({
    n_neb_images: 4, neb_iterations: 2, n_approach_frames: 2, n_departure_frames: 2,
  });
  const result = JSON.parse(
    wasm.compute_reaction_dynamics('["CC"]', '["CC"]', 'uff', config),
  );
  assert(!result.error, `reaction error: ${result.error}`);
  assert(result.n_atoms === 8, `atoms = ${result.n_atoms}`);
  assert(result.frames.length === 8, `frames = ${result.frames.length}`);
  assert(result.frames[0].phase === 'approach', 'first phase');
  assert(result.frames.some((f) => f.phase === 'reaction'), 'reaction phase');
  assert(result.frames[result.frames.length - 1].phase === 'departure', 'last phase');
  assert(result.frames.every((f) => Number.isFinite(f.energy_kcal_mol)), 'finite energies');
  assert(Number.isFinite(result.activation_energy_kcal_mol), 'finite activation');

  const reordered = JSON.parse(
    wasm.compute_reaction_dynamics('["CCO"]', '["OCC"]', 'uff', config),
  );
  assert(!reordered.error, `reordered reaction error: ${reordered.error}`);
  assert(
    Math.abs(reordered.activation_energy_kcal_mol) < 5,
    `CCO/OCC spurious barrier = ${reordered.activation_energy_kcal_mol}`,
  );
  assert(reordered.frames.every((f) => Number.isFinite(f.energy_kcal_mol)), 'reordered finite frames');

  const tautomer = JSON.parse(
    wasm.compute_reaction_dynamics('["CC=O"]', '["C=C-O"]', 'uff', config),
  );
  assert(
    tautomer.error !== undefined && tautomer.error.includes('not isomorphic'),
    'keto/enol must be rejected as non-isomorphic',
  );

  const multi = JSON.parse(
    wasm.compute_reaction_dynamics('["CC","O"]', '["CCO"]', 'uff', config),
  );
  assert(
    multi.error !== undefined && multi.error.includes('one molecule per side'),
    'multi-fragment input must be rejected explicitly',
  );
  assert(
    JSON.parse(wasm.compute_reaction_dynamics('[]', '["CC"]', 'uff', config)).error !== undefined,
    'empty reactants must be an error',
  );
  assert(
    JSON.parse(wasm.compute_reaction_dynamics('["CC"]', '["CC"]', 'foo', config)).error !== undefined,
    'unknown backend must be an error',
  );
});

test('Beta KPM DOS validates its config and returns a finite spectrum', () => {
  const beta = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'beta', 'index.js'));
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const result = JSON.parse(beta.beta_compute_kpm_dos('[8,1,1]', water, '{}'));
  assert(!result.error, `KPM error: ${result.error}`);
  assert(result.energies.length === 200, `points = ${result.energies.length}`);
  assert(result.total_dos.length === 200, 'DOS length');
  assert(result.e_min < result.e_max, 'spectral window');
  assert(result.total_dos.every(Number.isFinite), 'finite DOS');
  assert(Math.max(...result.total_dos) > 0, 'nonzero DOS');

  const partial = JSON.parse(
    beta.beta_compute_kpm_dos('[8,1,1]', water, '{"order":50,"n_points":20}'),
  );
  assert(partial.order === 50 && partial.energies.length === 20, 'partial config');

  for (const config of [
    '{"order":0}',
    '{"n_points":1}',
    '{"e_min":1,"e_max":-3}',
    '{"temperature":-1}',
    'notjson',
  ]) {
    const bad = JSON.parse(beta.beta_compute_kpm_dos('[8,1,1]', water, config));
    assert(bad.error !== undefined, `invalid config: ${config}`);
  }
});

test('Beta KPM Mulliken aggregates per atom with valence charges', () => {
  const beta = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'beta', 'index.js'));
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const result = JSON.parse(beta.beta_compute_kpm_mulliken('[8,1,1]', water));
  assert(!result.error, `Mulliken error: ${result.error}`);
  assert(result.mulliken_charges.length === 3, 'one charge per atom');
  assert(result.orbital_populations.length === 6, 'one population per basis function');
  assert(result.n_electrons_target === 8, 'target electrons');
  assert(Math.abs(result.n_electrons_kpm - 8) < 0.01, 'KPM electron count');
  assert(Math.abs(result.mulliken_charges.reduce((a, b) => a + b, 0)) < 0.01, 'neutral sum');
  assert(result.mulliken_charges[0] < 0, 'oxygen is negative');
  assert(result.mulliken_charges[1] > 0 && result.mulliken_charges[2] > 0, 'hydrogens positive');
  assert(
    Math.abs(result.orbital_populations.reduce((a, b) => a + b, 0) - 8) < 0.01,
    'population sum',
  );
  const exact = JSON.parse(wasm.compute_population('[8,1,1]', water));
  const worst = Math.max(
    ...result.mulliken_charges.map((q, i) => Math.abs(q - exact.mulliken_charges[i])),
  );
  assert(worst < 0.01, `KPM vs exact EHT Mulliken worst = ${worst}`);
  const sparse = JSON.parse(beta.beta_compute_kpm_mulliken('[8,1,1]', water, '{"threshold":1e-8}'));
  sparse.mulliken_charges.forEach((q, i) =>
    assert(Math.abs(q - result.mulliken_charges[i]) < 1e-6, 'sparse charges match'),
  );
  assert(
    JSON.parse(beta.beta_compute_kpm_mulliken('[8,1,1]', water, '{"treshold":1}')).error !== undefined,
    'unknown KPM option must be an error',
  );
  const dos = (config) => JSON.parse(beta.beta_compute_kpm_dos('[8,1,1]', water, config));
  assert(dos('{"width":0.1}').order > dos('{"width":1}').order, 'narrower DOS needs a higher order');
  assert(dos('{"width":0}').error !== undefined, 'zero DOS width');
  assert(
    JSON.parse(beta.beta_compute_kpm_mulliken('[8,1,1]', '[0,0]')).error !== undefined,
    'coordinate length mismatch must be an error',
  );
  assert(
    JSON.parse(beta.beta_compute_kpm_mulliken('[0,1,1]', water)).error !== undefined,
    'unsupported element must be an error',
  );
});

test('Beta MBH validates topology and returns finite frequencies', () => {
  const beta = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'beta', 'index.js'));
  const coords = [
    -0.9138388263062978, 0.1659622778130684, -0.011561960402451719,
    0.4702358374909511, -0.4712504165865102, -0.024641340010557483,
    1.393391232064697, 0.35426466160339426, 0.6314939225924451,
    -0.8934735945395321, 1.1340471859809178, -0.5554826269254093,
    -1.6415841688179094, -0.5097096909833166, -0.5083681971024401,
    -1.241489019262338, 0.341709735175816, 1.034994779195849,
    0.7917249063721054, -0.6608383839339229, -1.0738937659471182,
    0.4254716809142895, -1.4471741715927897, 0.5032422779428478,
    1.6095619520840005, 1.0929888025233394, 0.004216910656836959,
  ];
  const elements = [6, 6, 8, 1, 1, 1, 1, 1, 1];
  const result = JSON.parse(
    beta.beta_compute_mbh_frequencies(JSON.stringify(elements), JSON.stringify(coords), 'CCO'),
  );
  assert(!result.error, `MBH error: ${result.error}`);
  assert(result.frequencies.length === 27, `frequencies = ${result.frequencies.length}`);
  assert(result.n_blocks === 0 && result.n_flexible === 9, 'full flexible decomposition');
  assert(result.n_dof_reduced === 27 && result.n_dof_full === 27, 'DOF');
  assert(result.speedup === 1, 'speedup');
  assert(result.frequencies.every(Number.isFinite), 'finite frequencies');
  assert(
    result.frequencies.every((f, i) => i === 0 || result.frequencies[i - 1] <= f),
    'sorted frequencies',
  );
  assert(Math.abs(result.frequencies[0] + 2.54) < 0.1, `lowest = ${result.frequencies[0]}`);
  assert(Math.abs(result.frequencies[26] - 3741.52) < 0.1, `highest = ${result.frequencies[26]}`);

  const benzene = JSON.parse(wasm.embed('c1ccccc1', 42));
  const ring = JSON.parse(
    beta.beta_compute_mbh_frequencies(
      JSON.stringify(benzene.elements), JSON.stringify(benzene.coords), 'c1ccccc1',
    ),
  );
  assert(!ring.error, `benzene MBH error: ${ring.error}`);
  assert(ring.n_blocks === 1 && ring.n_flexible === 6, 'ring block');
  assert(ring.n_dof_reduced === 24 && ring.n_dof_full === 36, 'ring DOF');
  assert(Math.abs(ring.speedup - 1.5) < 1e-12, 'ring speedup');
  assert(ring.frequencies.length === 24, 'ring frequencies');

  const errors = [
    beta.beta_compute_mbh_frequencies(JSON.stringify(elements), JSON.stringify(coords), 'notasmiles'),
    beta.beta_compute_mbh_frequencies(
      JSON.stringify([6, 6, 26, 1, 1, 1, 1, 1, 1]), JSON.stringify(coords), 'CCO',
    ),
    beta.beta_compute_mbh_frequencies(
      JSON.stringify(elements), JSON.stringify(coords.slice(0, -1)), 'CCO',
    ),
  ];
  for (const raw of errors) {
    assert(JSON.parse(raw).error !== undefined, `expected an error, got ${raw}`);
  }
});

test('Beta RandNLA validates config and matches exact EHT', () => {
  const beta = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'beta', 'index.js'));
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const exact = JSON.parse(wasm.solve_eht('[8,1,1]', water, 0));
  const result = JSON.parse(beta.beta_solve_eht_randnla('[8,1,1]', water, '{}'));
  assert(!result.error, `RandNLA error: ${result.error}`);
  assert(result.orbital_energies.length === 6, 'all orbitals');
  assert(result.k === 6, 'default sketch is exact for N=6');
  assert(result.used_fallback === false, 'no fallback needed');
  assert(result.residual_error < 1e-10, 'residual');
  assert(result.homo_index === exact.homo_index, 'homo index');
  assert(Math.abs(result.homo_energy - exact.homo_energy) < 1e-9, 'homo');
  assert(Math.abs(result.lumo_energy - exact.lumo_energy) < 1e-9, 'lumo');
  assert(Math.abs(result.gap - exact.gap) < 1e-9, 'gap');
  assert(result.orbital_energies.every(Number.isFinite), 'finite energies');

  const partial = JSON.parse(
    beta.beta_solve_eht_randnla('[8,1,1]', water, '{"sketch_size":4}'),
  );
  assert(!partial.error, `partial config error: ${partial.error}`);
  assert(partial.k === 4 && partial.used_fallback === true, 'partial config and fallback');

  for (const config of ['{"sketch_size":0}', '{"max_error":-1}', 'notjson']) {
    const bad = JSON.parse(beta.beta_solve_eht_randnla('[8,1,1]', water, config));
    assert(bad.error !== undefined, `invalid config: ${config}`);
  }
  assert(
    JSON.parse(
      beta.beta_solve_eht_randnla('[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]', '{}'),
    ).error !== undefined,
    'short coords must be an error',
  );
  assert(
    JSON.parse(beta.beta_solve_eht_randnla('[0,1,1]', water, '{}')).error !== undefined,
    'unsupported element must be an error',
  );
});

test('Beta CPM validates potential and matches canonical CPM', () => {
  const beta = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'beta', 'index.js'));
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const canonical =
    typeof wasm.compute_cpm_charges === 'function'
      ? JSON.parse(wasm.compute_cpm_charges('[8,1,1]', water, 4.44, 78.5))
      : null;
  const result = JSON.parse(beta.beta_compute_cpm_charges('[8,1,1]', water, 4.44));
  assert(!result.error, `CPM error: ${result.error}`);
  assert(result.charges.length === 3, 'one charge per atom');
  assert(result.charges.every(Number.isFinite), 'finite charges');
  assert(result.converged === true && result.iterations === 1, 'convergence metadata');
  assert(Math.abs(result.mu_ev - 4.44) < 1e-12, 'potential echoed');
  assert(Math.abs(result.energy - result.grand_potential) < 1e-12, 'energy alias');
  assert(Math.abs(result.total_charge + 0.6675556733842216) < 1e-9, 'total charge');
  assert(Math.abs(result.grand_potential + 0.9587156381548141) < 1e-9, 'grand potential');
  assert(Math.abs(result.electrostatic_energy + 3.922663) < 1e-5, 'electrostatic energy');
  if (canonical) {
    assert(
      Math.max(...result.charges.map((q, i) => Math.abs(q - canonical.charges[i]))) < 1e-12,
      'beta/canonical parity',
    );
  }

  const higher = JSON.parse(beta.beta_compute_cpm_charges('[8,1,1]', water, 5.44));
  assert(higher.total_charge > result.total_charge, 'charge response direction');

  for (const potential of [Number.NaN, Infinity, -Infinity]) {
    assert(
      JSON.parse(beta.beta_compute_cpm_charges('[8,1,1]', water, potential)).error !== undefined,
      `invalid potential ${potential} must be an error`,
    );
  }
  assert(
    JSON.parse(
      beta.beta_compute_cpm_charges(
        '[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]', 4.44,
      ),
    ).error !== undefined,
    'short coords must be an error',
  );
  assert(
    JSON.parse(beta.beta_compute_cpm_charges('[0,1,1]', water, 4.44)).error !== undefined,
    'unsupported element must be an error',
  );
  assert(
    JSON.parse(beta.beta_compute_cpm_charges('[]', '[]', 4.44)).error !== undefined,
    'empty geometry must be an error',
  );
});

test('Alpha DFT matches PySCF water and validates input', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_compute_dft !== 'function') {
    console.log('    alpha-dft is not built; skipping');
    return;
  }
  const water = '[0,0,0,0.757,0.586,0,-0.757,0.586,0]';
  const pbeRaw = alpha.alpha_compute_dft('[8,1,1]', water, 'pbe');
  const pbe = JSON.parse(pbeRaw);
  assert(!pbe.error, `DFT error: ${pbe.error}`);
  assert(pbe.converged === true, 'PBE converged');
  assert(pbe.n_basis === 7 && pbe.n_electrons === 10, 'basis/electrons');
  assert(pbe.n_alpha === 5 && pbe.n_beta === 5 && pbe.unrestricted === false, 'spin');
  assert(pbe.method === 'Pbe', 'method');
  assert(Math.abs(pbe.total_energy - (-75.22541345216948)) < 1e-3, 'PBE energy');
  assert(Math.abs(pbe.gap - 10.22988878027763) < 0.05, 'PBE gap');
  assert(Math.abs(pbe.total_energy_ev - pbe.total_energy * 27.211386) < 1e-3, 'eV parity');
  assert(pbe.mulliken_charges.length === 3, 'charges');
  assert(Math.abs(pbe.mulliken_charges.reduce((a, b) => a + b, 0)) < 0.01, 'neutral');
  assert(pbe.orbital_energies.every(Number.isFinite), 'finite orbitals');
  assert(pbe.density.length === 49 && pbe.coefficients.length === 49, 'dense matrices');

  const svwn = JSON.parse(alpha.alpha_compute_dft('[8,1,1]', water, 'svwn'));
  assert(!svwn.error, `SVWN error: ${svwn.error}`);
  assert(svwn.converged === true, 'SVWN converged');
  assert(Math.abs(svwn.total_energy - (-74.73189668031885)) < 1e-3, 'SVWN energy');
  assert(Math.abs(svwn.total_energy - pbe.total_energy) > 0.1, 'functionals differ');

  const pbe0 = JSON.parse(alpha.alpha_compute_dft('[8,1,1]', water, 'pbe0'));
  if (!pbe0.error) {
    assert(pbe0.method === 'Pbe0' && pbe0.converged === true, 'PBE0');
    assert(pbe0.total_energy < pbe.total_energy, 'PBE0 exchange lowers the energy');
  }

  for (const method of ['foo', '']) {
    assert(
      JSON.parse(alpha.alpha_compute_dft('[8,1,1]', water, method)).error !== undefined,
      `invalid method '${method}' must be an error`,
    );
  }
  for (const coords of [
    '[0,0,0,0.757,0.586,0,-0.757,0.586]',
    '[0,0,0,0.757,0.586,0,-0.757,0.586,0,1]',
  ]) {
    assert(
      JSON.parse(alpha.alpha_compute_dft('[8,1,1]', coords, 'pbe')).error !== undefined,
      'coordinate mismatch must be an error',
    );
  }
  for (const elements of ['[0,1,1]', '[119,1,1]', '[]']) {
    assert(
      JSON.parse(alpha.alpha_compute_dft(elements, water, 'pbe')).error !== undefined,
      `invalid elements ${elements} must be an error`,
    );
  }
});

test('Alpha ReaxFF gradient matches analytical reference and validates input', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_compute_reaxff_gradient !== 'function') {
    console.log('    alpha-reaxff is not built; skipping');
    return;
  }
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const gradient = JSON.parse(alpha.alpha_compute_reaxff_gradient('[8,1,1]', water));
  assert(!gradient.error, `ReaxFF error: ${gradient.error}`);
  assert(Object.keys(gradient).length === 2, 'gradient payload keys');
  assert(Math.abs(gradient.energy_kcal_mol + 237.06161998107342) < 1e-6, 'water energy');
  assert(gradient.gradient.length === 9, 'gradient length');
  assert(gradient.gradient.every(Number.isFinite), 'finite gradient');
  assert(Math.abs(gradient.gradient.reduce((a, b) => a + b, 0)) < 1e-9, 'translation sum');

  const h2 = JSON.parse(alpha.alpha_compute_reaxff_gradient('[1,1]', '[0,0,0,0.74,0,0]'));
  assert(Math.abs(h2.energy_kcal_mol + 105.81156417665) < 1e-6, 'H2 energy');
  assert(h2.gradient.length === 6 && Math.abs(h2.gradient.reduce((a, b) => a + b, 0)) < 1e-9, 'H2 gradient');

  const breakdown = JSON.parse(alpha.alpha_compute_reaxff_energy('[8,1,1]', water));
  assert(!breakdown.error, `energy error: ${breakdown.error}`);
  assert(
    Math.abs(breakdown.total - (breakdown.bonded + breakdown.coulomb + breakdown.van_der_waals)) < 1e-9,
    'component sum',
  );
  assert(
    Math.abs(breakdown.total - gradient.energy_kcal_mol) < 1e-9,
    'energy breakdown matches the gradient energy',
  );
  const terms = Object.values(breakdown.terms);
  assert(terms.length === 12, 'twelve energy terms');
  assert(breakdown.model === 'reaxff-cho', 'full model for C/H/O');
  const ammonia = '[0,0,0.1162,0,0.9397,-0.2711,0.8138,-0.4699,-0.2711,-0.8138,-0.4699,-0.2711]';
  const nitrogen = JSON.parse(alpha.alpha_compute_reaxff_energy('[7,1,1,1]', ammonia));
  assert(nitrogen.model === 'simplified-chon' && Number.isFinite(nitrogen.total), 'nitrogen still works');
  assert(Math.abs(terms.reduce((a, b) => a + b, 0) - breakdown.total) < 1e-9, 'terms add up');
  assert(Math.abs(breakdown.charges[0] + 0.5251510555964243) < 1e-9, 'oxygen charge');
  assert(
    [breakdown.bonded, breakdown.coulomb, breakdown.van_der_waals, breakdown.total].every(
      Number.isFinite,
    ),
    'finite components',
  );

  for (const [elements, coords] of [
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]'],
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]'],
    ['[26,1,1]', water],
    ['[]', '[]'],
  ]) {
    assert(
      JSON.parse(alpha.alpha_compute_reaxff_gradient(elements, coords)).error !== undefined,
      `invalid input ${elements}/${coords} must be an error`,
    );
  }
});

test('Alpha EEM charges validate geometry and preserve neutrality', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_compute_eem_charges !== 'function') {
    console.log('    alpha-reaxff is not built; skipping');
    return;
  }
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const result = JSON.parse(alpha.alpha_compute_eem_charges('[8,1,1]', water));
  assert(!result.error, `EEM error: ${result.error}`);
  assert(result.charges.length === 3, 'one charge per atom');
  assert(result.charges.every(Number.isFinite), 'finite charges');
  const expected = [-0.6172195134017743, 0.30870172875843593, 0.30851778464333834];
  assert(
    Math.max(...result.charges.map((q, i) => Math.abs(q - expected[i]))) < 1e-10,
    'water charges match Python',
  );
  assert(Math.abs(result.total_charge) < 1e-12, 'neutral total');

  const h2 = JSON.parse(alpha.alpha_compute_eem_charges('[1,1]', '[0,0,0,0.74,0,0]'));
  assert(Math.abs(h2.charges[0]) < 1e-12 && Math.abs(h2.charges[1]) < 1e-12, 'symmetric H2');
  const co = JSON.parse(alpha.alpha_compute_eem_charges('[6,8]', '[0,0,0,1.13,0,0]'));
  assert(co.charges[0] > 0 && co.charges[1] < 0, 'CO polarity');
  assert(Math.abs(co.charges[0] + co.charges[1]) < 1e-10, 'CO neutrality');

  for (const [elements, coords] of [
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]'],
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]'],
    ['[]', '[]'],
    ['[0,1,1]', water],
    ['[119,1,1]', water],
  ]) {
    assert(
      JSON.parse(alpha.alpha_compute_eem_charges(elements, coords)).error !== undefined,
      `invalid input ${elements}/${coords} must be an error`,
    );
  }
});

test('Alpha MLFF validates AEVs and network dimensions', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_compute_aevs !== 'function') {
    console.log('    alpha-mlff is not built; skipping');
    return;
  }
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const aev = JSON.parse(alpha.alpha_compute_aevs('[8,1,1]', water, '{}'));
  assert(!aev.error, `AEV error: ${aev.error}`);
  assert(aev.n_atoms === 3 && aev.aev_length === 32, 'AEV metadata');
  assert(aev.aevs.length === 3 && aev.aevs.every((v) => v.length === 32), 'AEV shape');
  assert(aev.aevs.every((v) => v.every(Number.isFinite)), 'finite AEVs');
  assert(Math.abs(aev.aevs[0][0] - 1.7425422017858958) < 1e-10, 'AEV reference value');

  for (const [elements, coords, params] of [
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]', '{}'],
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]', '{}'],
    ['[]', '[]', '{}'],
    ['[8,1,1]', water, '{"radial_cutoff":0}'],
    ['[0,1,1]', water, '{}'],
  ]) {
    assert(
      JSON.parse(alpha.alpha_compute_aevs(elements, coords, params)).error !== undefined,
      `invalid AEV input ${elements}/${coords}/${params} must be an error`,
    );
  }

  const zeroLayer = {
    layers: [
      {
        in_features: 32,
        out_features: 1,
        weights: new Array(32).fill(0),
        bias: [0],
        activation: 'Linear',
      },
    ],
  };
  const config = JSON.stringify({
    aev_params: {},
    element_nets: { 1: zeroLayer, 8: zeroLayer },
  });
  const mlff = JSON.parse(alpha.alpha_compute_mlff('[8,1,1]', water, config));
  assert(!mlff.error, `MLFF error: ${mlff.error}`);
  assert(mlff.energy === 0, 'zero-net energy');
  assert(mlff.atomic_energies.length === 3 && mlff.atomic_energies.every((e) => e === 0), 'atomic energies');
  assert(mlff.forces.length === 3 && mlff.forces.flat().every((f) => f === 0), 'nested zero forces');

  for (const bad of [
    JSON.stringify({ aev_params: {}, element_nets: { 8: zeroLayer } }),
    JSON.stringify({
      aev_params: {},
      element_nets: {
        1: { layers: [{ in_features: 10, out_features: 1, weights: new Array(10).fill(0), bias: [0], activation: 'Linear' }] },
        8: zeroLayer,
      },
    }),
    JSON.stringify({ aev_params: {}, element_nets: { 1: { layers: [] }, 8: { layers: [] } } }),
  ]) {
    assert(
      JSON.parse(alpha.alpha_compute_mlff('[8,1,1]', water, bad)).error !== undefined,
      'invalid MLFF config must be an error',
    );
  }
});

test('Alpha Obara-Saika validates Boys, ERI and Schwarz inputs', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_boys_function !== 'function') {
    console.log('    alpha-obara-saika is not built; skipping');
    return;
  }
  const boys = (n, x) => JSON.parse(alpha.alpha_boys_function(n, x));
  assert(Math.abs(boys(0, 0).value - 1) < 1e-15, 'F0(0)');
  assert(Math.abs(boys(0, 2.5).value - 0.5462919717851479) < 1e-14, 'F0(2.5)');
  assert(Math.abs(boys(1, 2.5).value - 0.09284139463224986) < 1e-14, 'F1(2.5)');
  assert(Math.abs(boys(2, 0).value - 0.2) < 1e-15, 'F2(0)');
  for (const [n, x] of [[0, -1], [0, NaN], [0, Infinity], [10001, 1]]) {
    assert(boys(n, x).error !== undefined, `invalid Boys (${n}, ${x}) must be an error`);
  }

  const shell = (a, c) => JSON.stringify({ alpha: a, center: c });
  const eri = JSON.parse(
    alpha.alpha_eri_ssss(
      shell(1, [0, 0, 0]), shell(1, [1, 0, 0]),
      shell(1, [0, 1, 0]), shell(1, [0, 2, 0]),
    ),
  );
  assert(!eri.error, `ERI error: ${eri.error}`);
  assert(Math.abs(eri.eri - 0.8789112566814015) < 1e-14, 'ERI value');
  const selfEri = JSON.parse(
    alpha.alpha_eri_ssss(
      shell(1, [0, 0, 0]), shell(1, [1, 0, 0]),
      shell(1, [0, 0, 0]), shell(1, [1, 0, 0]),
    ),
  );
  const bound = JSON.parse(alpha.alpha_schwarz_bound(1, '[0,0,0]', 1, '[1,0,0]'));
  assert(!bound.error, `Schwarz error: ${bound.error}`);
  assert(Math.abs(bound.schwarz_bound - 1.2684113053880532) < 1e-14, 'Schwarz value');
  assert(
    Math.abs(bound.schwarz_bound * bound.schwarz_bound - selfEri.eri) < 1e-14,
    'Schwarz bound squared equals self ERI',
  );

  for (const args of [
    [shell(0, [0, 0, 0]), shell(1, [1, 0, 0]), shell(1, [0, 1, 0]), shell(1, [0, 2, 0])],
    [shell(1, [NaN, 0, 0]), shell(1, [1, 0, 0]), shell(1, [0, 1, 0]), shell(1, [0, 2, 0])],
  ]) {
    assert(JSON.parse(alpha.alpha_eri_ssss(...args)).error !== undefined, 'invalid ERI input');
  }
  for (const args of [
    [0, '[0,0,0]', 1, '[1,0,0]'],
    [1, '[NaN,0,0]', 1, '[1,0,0]'],
  ]) {
    assert(
      JSON.parse(alpha.alpha_schwarz_bound(...args)).error !== undefined,
      'invalid Schwarz input',
    );
  }
});

test('Alpha CGA rotation and torsion refinement hit the target', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_rotate_dihedral_cga !== 'function') {
    console.log('    alpha-cga is not built; skipping');
    return;
  }
  const embedded = JSON.parse(wasm.embed('CCCC', 42));
  const coords = embedded.coords;
  const elements = embedded.elements;
  const point = (values, i) => values.slice(3 * i, 3 * i + 3);
  const sub = (a, b) => a.map((v, i) => v - b[i]);
  const dot = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0);
  const cross = (a, b) => [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];
  const dihedral = (values) => {
    const [p1, p2, p3, p4] = [0, 1, 2, 3].map((i) => point(values, i));
    const [b1, b2, b3] = [sub(p2, p1), sub(p3, p2), sub(p4, p3)];
    const n1 = cross(b1, b2);
    const n2 = cross(b2, b3);
    const norm = Math.hypot(...b2);
    const m1 = cross(n1, b2.map((x) => x / norm));
    return Math.atan2(-dot(m1, n2), -dot(n1, n2)) + Math.PI;
  };
  const initial = dihedral(coords);
  const subtree = Array.from({ length: elements.length - 3 }, (_, i) => i + 3);
  const rotated = JSON.parse(
    alpha.alpha_rotate_dihedral_cga(
      JSON.stringify(coords), JSON.stringify(subtree),
      JSON.stringify(point(coords, 1)), JSON.stringify(point(coords, 2)), 0.5,
    ),
  );
  assert(!rotated.error, `rotate error: ${rotated.error}`);
  assert(Math.abs(dihedral(rotated.coords) - (initial - 0.5)) < 1e-10, 'rotation direction');

  for (const target of [0, 1, 3]) {
    const refined = JSON.parse(
      alpha.alpha_refine_torsion_cga(
        JSON.stringify(elements), JSON.stringify(coords), 'CCCC',
        '[0,1,2,3]', target,
      ),
    );
    assert(!refined.error, `refine error: ${refined.error}`);
    assert(Math.abs(dihedral(refined.coords) - target) < 1e-10, `target ${target}`);
  }

  for (const args of [
    ['[]', '[]', '[0,0,0]', '[1,0,0]', 1],
    [JSON.stringify(coords), '[99]', '[0,0,0]', '[1,0,0]', 1],
    [JSON.stringify(coords), '[3]', '[0,0,0]', '[1,0,0]', Number.NaN],
  ]) {
    assert(JSON.parse(alpha.alpha_rotate_dihedral_cga(...args)).error !== undefined, 'invalid rotate');
  }
  for (const args of [
    [JSON.stringify(elements), JSON.stringify(coords), 'CCCC', '[0,1,2,99]', 1],
    [JSON.stringify(elements), JSON.stringify(coords), 'CCCC', '[0,1,2,3]', Number.NaN],
    [JSON.stringify(elements), JSON.stringify(coords), 'CC', '[0,1,2,3]', 1],
  ]) {
    assert(JSON.parse(alpha.alpha_refine_torsion_cga(...args)).error !== undefined, 'invalid refine');
  }
});

test('Alpha GSM validates interpolation, config and TS contract', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_gsm_find_ts !== 'function') {
    console.log('    alpha-gsm is not built; skipping');
    return;
  }
  const interp = JSON.parse(alpha.alpha_gsm_interpolate('[0,0,0]', '[2,2,2]', 0.5));
  assert(!interp.error && interp.coords.every((v) => v === 1), 'interpolation');
  assert(Object.keys(interp).length === 1, 'interpolation payload is {coords}');
  for (const args of [
    ['[0,0,0]', '[1,1]', 0.5],
    ['[]', '[]', 0.5],
    ['[0,0,0]', '[1,0,0]', Number.NaN],
    ['[0,0,0]', '[1,0,0]', 2],
  ]) {
    assert(JSON.parse(alpha.alpha_gsm_interpolate(...args)).error !== undefined, 'invalid interpolation');
  }

  const plan = JSON.parse(alpha.alpha_gsm_backend_plan('CCCC'));
  assert(Array.isArray(plan) && plan.some((c) => c.backend === 'uff' && c.available), 'backend plan');

  const embeddedR = JSON.parse(wasm.embed('CCCC', 42));
  const embeddedP = JSON.parse(wasm.embed('CCCC', 3));
  const r = JSON.stringify(embeddedR.coords);
  const p = JSON.stringify(embeddedP.coords);
  const evaluations = JSON.parse(alpha.alpha_gsm_compare_backends('CCCC', r, '["uff"]'));
  assert(Array.isArray(evaluations) && evaluations[0].backend === 'uff', 'backend comparison');
  assert(Number.isFinite(evaluations[0].energy_kcal_mol), 'finite comparison energy');

  const result = JSON.parse(
    alpha.alpha_gsm_find_ts('CCCC', r, p, '{"max_nodes":5}'),
  );
  assert(!result.error, `GSM error: ${result.error}`);
  assert(result.backend === 'uff' && result.n_nodes === 5, 'metadata');
  assert(result.path_energies.length === 5 && result.path_coords.length === 5, 'path length');
  assert(result.ts_coords.length === embeddedR.coords.length, 'TS coordinate length');
  assert(result.ts_node_index >= 0 && result.ts_node_index < result.n_nodes, 'TS index');
  assert(Math.abs(result.activation_energy - (result.ts_energy - result.path_energies[0])) < 1e-9, 'activation');
  assert(
    Math.abs(result.reverse_barrier - (result.ts_energy - result.path_energies[result.path_energies.length - 1])) < 1e-9,
    'reverse barrier',
  );

  const mmff = JSON.parse(
    alpha.alpha_gsm_find_ts_with_method('CCCC', r, p, '{"max_nodes":5}', 'mmff94'),
  );
  assert(!mmff.error, `MMFF94 GSM error: ${mmff.error}`);
  assert(mmff.backend === 'mmff94', 'MMFF94 backend echoed');
  assert(Number.isFinite(mmff.ts_energy), 'MMFF94 TS finite');
  assert(Math.abs(mmff.activation_energy - (mmff.ts_energy - mmff.path_energies[0])) < 1e-9, 'MMFF94 activation');
  assert(Math.abs(mmff.reverse_barrier - (mmff.ts_energy - mmff.path_energies[mmff.path_energies.length - 1])) < 1e-9, 'MMFF94 reverse');
  assert(
    JSON.parse(alpha.alpha_gsm_find_ts_with_method('CCCC', r, p, '{}', 'eht')).error !== undefined,
    'EHT must be rejected as a barrier backend',
  );
  const pm3 = JSON.parse(
    alpha.alpha_gsm_find_ts_with_method(
      '[H][H]', '[0,0,0,0.74,0,0]', '[0,0,0,1.20,0,0]', '{"max_nodes":3}', 'pm3',
    ),
  );
  assert(!pm3.error, `PM3 GSM error: ${pm3.error}`);
  assert(pm3.backend === 'pm3' && pm3.path_energies.length === 3, 'PM3 path');
  assert(Number.isFinite(pm3.ts_energy) && pm3.energy_evaluations > 0, 'PM3 finite result');
  const xtb = JSON.parse(
    alpha.alpha_gsm_find_ts_with_method(
      '[H][H]', '[0,0,0,0.74,0,0]', '[0,0,0,1.20,0,0]', '{"max_nodes":3}', 'xtb',
    ),
  );
  assert(!xtb.error, `xTB GSM error: ${xtb.error}`);
  assert(xtb.backend === 'xtb' && xtb.path_energies.length === 3, 'xTB path');
  assert(Math.abs(xtb.ts_energy + 608.6761839829519) < 1e-9, 'xTB TS');
  assert(Math.abs(xtb.activation_energy - 7.52788780133983) < 1e-9, 'xTB activation');
  assert(Math.abs(xtb.reverse_barrier + 18.702151615450816) < 1e-9, 'xTB reverse');
  assert(xtb.energy_evaluations === 3840, 'xTB evaluations');

  for (const [smiles, rc, pc, cfg] of [
    ['CCCC', r, p, '{"max_nodes":2}'],
    ['notasmiles', r, p, '{}'],
    ['CCCC', JSON.stringify(embeddedR.coords.slice(0, -1)), p, '{}'],
  ]) {
    assert(
      JSON.parse(alpha.alpha_gsm_find_ts(smiles, rc, pc, cfg)).error !== undefined,
      'invalid GSM input must be an error',
    );
  }
  assert(
    JSON.parse(alpha.alpha_gsm_find_ts_with_method('CCCC', r, p, '{}', 'foo')).error !== undefined,
    'invalid GSM backend must be an error',
  );
});

test('Alpha SDR embeds distance pairs and validates inputs', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  if (typeof alpha.alpha_sdr_embed !== 'function') {
    console.log('    alpha-sdr is not built; skipping');
    return;
  }
  const pairs = '[[0,1,1.5],[0,2,1.5],[1,2,1.5]]';
  const result = JSON.parse(alpha.alpha_sdr_embed(pairs, 3, '{}'));
  assert(!result.error, `SDR error: ${result.error}`);
  assert(result.num_atoms === 3 && result.coords.length === 9, 'embedding shape');
  assert(result.coords.every(Number.isFinite), 'finite coordinates');
  for (const [i, j, target] of [[0, 1, 1.5], [0, 2, 1.5], [1, 2, 1.5]]) {
    const dx = result.coords[3 * i] - result.coords[3 * j];
    const dy = result.coords[3 * i + 1] - result.coords[3 * j + 1];
    const dz = result.coords[3 * i + 2] - result.coords[3 * j + 2];
    assert(Math.abs(Math.hypot(dx, dy, dz) - target) < 1e-10, `distance ${i}-${j}`);
  }
  assert(result.convergence.converged === true, 'converged');
  assert(result.convergence.iterations >= 1, 'iterations');
  assert(result.convergence.final_residual < 1e-8, 'residual');
  assert(result.max_distance_error < 1e-10, 'max error');
  assert(result.retries_avoided === 0, 'retries');

  const partial = JSON.parse(alpha.alpha_sdr_embed('[[0,1,1.5]]', 2, '{"max_iter":1}'));
  assert(!partial.error, `partial config error: ${partial.error}`);

  for (const [pairsJson, n, cfg] of [
    ['[]', 0, '{}'],
    ['[]', 3, '{}'],
    ['[[0,3,1]]', 3, '{}'],
    ['[[1,1,1]]', 3, '{}'],
    ['[[-1,0,1]]', 3, '{}'],
    ['[[0.5,1,1]]', 3, '{}'],
    ['[[0,1,0]]', 3, '{}'],
    ['[[0,1,1]]', 2, '{"max_iter":0}'],
    ['[[0,1,1]]', 2, '{"tol":0}'],
  ]) {
    assert(
      JSON.parse(alpha.alpha_sdr_embed(pairsJson, n, cfg)).error !== undefined,
      `invalid SDR input ${pairsJson}/${n}/${cfg} must be an error`,
    );
  }
});

test('malformed SMILES are errors', () => {
  for (const smiles of ['CC)CCO', 'C#', 'C1C1', 'Sn', 'C..C']) {
    assert(JSON.parse(wasm.parse_smiles(smiles)).error, smiles);
  }
});

test('UV-Vis spectrum validates parameters and returns finite output', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  // The first EHT excitation of water is at 14.55 eV.
  const result = JSON.parse(wasm.compute_uv_vis_spectrum('[8,1,1]', water, 0.25, 0.5, 20.0, 600));
  assert(!result.error, `UV-Vis error: ${result.error}`);
  assert(result.energies_ev.length === 600 && result.intensities.length === 600, 'grid');
  assert(Math.abs(result.energies_ev[0] - 0.5) < 1e-12, 'grid start');
  assert(Math.abs(result.energies_ev[599] - 20.0) < 1e-12, 'grid end');
  assert(result.sigma === 0.25, 'sigma echoed');
  assert(result.peaks.length > 0 && result.peaks.length <= 24, 'peak limit');
  assert(result.energies_ev.every(Number.isFinite), 'finite grid');
  assert(result.intensities.every(Number.isFinite), 'finite intensity');
  assert(Math.abs(Math.max(...result.intensities) - 0.4748685328804671) < 1e-9, 'reference maximum');

  for (const args of [
    ['[8,1,1]', water, 0, 0.5, 8.0, 600],
    ['[8,1,1]', water, -0.25, 0.5, 8.0, 600],
    ['[8,1,1]', water, Number.NaN, 0.5, 8.0, 600],
    ['[8,1,1]', water, 0.25, 2.0, 1.0, 600],
    ['[8,1,1]', water, 0.25, Number.NaN, 8.0, 600],
    ['[8,1,1]', water, 0.25, 0.5, 8.0, 1],
  ]) {
    assert(
      JSON.parse(wasm.compute_uv_vis_spectrum(...args)).error !== undefined,
      'invalid UV-Vis parameters must be an error',
    );
  }
  for (const [elements, coords] of [
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]'],
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]'],
    ['[]', '[]'],
    ['[0,1,1]', water],
  ]) {
    assert(
      JSON.parse(wasm.compute_uv_vis_spectrum(elements, coords, 0.25, 0.5, 8.0, 600)).error !== undefined,
      'invalid geometry must be an error',
    );
  }
});

test('Module metadata reflects compiled feature sets', () => {
  const alpha = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'alpha', 'index.js'));
  const beta = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'beta', 'index.js'));
  const a = JSON.parse(alpha.alpha_modules_info());
  const b = JSON.parse(beta.beta_modules_info());
  assert(Array.isArray(a.alpha_modules) && a.alpha_modules.length > 0, 'alpha modules');
  assert(a.version.startsWith('3.'), 'alpha version');
  assert(typeof a.stability === 'string' && a.stability.length > 0, 'alpha stability');
  assert(Array.isArray(b.beta_modules), 'beta modules');
  assert(b.beta_modules.includes('kpm') && b.beta_modules.includes('randnla') && b.beta_modules.includes('cpm'), 'core beta modules');
  assert(b.version === a.version, 'shared version');
  assert(new Set(b.beta_modules).size === b.beta_modules.length, 'no duplicate beta modules');
});

test('Beta PSD distance and projection validate matrices', () => {
  const beta = require(path.join(rootDir, 'crates', 'wasm', 'pkg-node', 'beta', 'index.js'));
  const identity = '[1,0,0,1]';
  const diag = '[2,0,0,3]';
  const distance = JSON.parse(beta.beta_psd_distance(identity, diag, 2));
  assert(!distance.error, `PSD distance error: ${distance.error}`);
  assert(Math.abs(distance.distance - Math.sqrt(5)) < 1e-12, 'Frobenius distance');

  const indefinite = JSON.parse(beta.beta_psd_projection('[1,2,2,-1]', 2));
  assert(!indefinite.error, `PSD projection error: ${indefinite.error}`);
  assert(indefinite.was_psd === false, 'indefinite matrix is not PSD');
  const phi = (1 + Math.sqrt(5)) / 2;
  assert(Math.abs(indefinite.matrix[0] - phi) < 1e-12, 'projection 00');
  assert(Math.abs(indefinite.matrix[1] - 1) < 1e-12, 'projection 01');
  assert(Math.abs(indefinite.matrix[2] - 1) < 1e-12, 'projection 10');
  assert(Math.abs(indefinite.matrix[3] - (phi - 1)) < 1e-12, 'projection 11');

  const psd = JSON.parse(beta.beta_psd_projection(diag, 2));
  assert(!psd.error && psd.was_psd === true, 'PSD matrix unchanged');
  assert(Math.max(...psd.matrix.map((v, i) => Math.abs(v - [2, 0, 0, 3][i]))) < 1e-12, 'PSD values');

  for (const args of [
    [identity, diag, 0],
    [identity, '[1,0,0]', 2],
    ['[1,NaN,0,1]', diag, 2],
  ]) {
    assert(JSON.parse(beta.beta_psd_distance(...args)).error !== undefined, 'invalid distance input');
  }
  for (const [matrix, dim] of [
    ['[]', 0],
    ['[1,0,0]', 2],
    ['[1,2,3,4]', 2],
    ['[1,NaN,NaN,1]', 2],
  ]) {
    assert(JSON.parse(beta.beta_psd_projection(matrix, dim)).error !== undefined, 'invalid projection input');
  }
});

test('Alpha periodic EHT band structure validates lattice and config', () => {
  const elements = '[6,6]';
  const coords = '[0,0,0,1.42,0,0]';
  const lattice = '[[2.46,0,0],[-1.23,2.13,0],[0,0,10]]';
  const config = JSON.stringify({
    n_kpoints_per_segment: 10,
    path: [[[0,0,0], 'G'], [[0.5,0,0], 'X'], [[0.5,0.5,0], 'M'], [[0,0,0], 'G']],
  });
  const result = JSON.parse(
    wasm.alpha_periodic_band_structure_eht(elements, coords, lattice, config, 8),
  );
  assert(!result.error, `band structure error: ${result.error}`);
  assert(result.n_kpoints === 31 && result.n_bands === 8, 'grid/bands');
  assert(result.bands.length === 31 && result.bands.every((b) => b.length === 8), 'band shape');
  assert(result.bands.flat().every(Number.isFinite), 'finite bands');
  assert(result.high_symmetry_points.length === 4, 'high-symmetry points');
  assert(Math.abs(result.fermi_energy + 9.340720879006353) < 1e-9, 'Fermi energy');
  assert(result.direct_gap !== null && result.direct_gap >= 0, 'direct gap');
  // Band edges from PySCF periodic overlaps with the same basis and parameters.
  assert(Math.abs(Math.max(...result.bands.map((b) => b[3])) + 10.0637889) < 1e-5, 'valence band edge');
  assert(Math.abs(Math.min(...result.bands.map((b) => b[4])) + 8.5289278) < 1e-5, 'conduction band edge');
  assert(Math.abs(result.indirect_gap - 1.5348612) < 1e-5, 'indirect gap');

  const partial = JSON.parse(
    wasm.alpha_periodic_band_structure_eht(elements, coords, lattice, '{"n_kpoints_per_segment":5}', 8),
  );
  assert(!partial.error && partial.n_kpoints === 16, 'partial config uses default path');

  for (const [ec, lat, cfg, ne] of [
    ['[6,6]', '[0,0,0]', config, 8],
    [elements, '[[1,0,0],[2,0,0],[0,0,1]]', config, 8],
    [elements, '[[NaN,0,0],[0,1,0],[0,0,1]]', config, 8],
    [elements, lattice, config, 0],
    [elements, lattice, config, 999],
    [elements, lattice, JSON.stringify({ n_kpoints_per_segment: 10, path: [] }), 8],
    [elements, lattice, JSON.stringify({ n_kpoints_per_segment: 0 }), 8],
    [elements, lattice, 'notjson', 8],
  ]) {
    const bad = JSON.parse(
      wasm.alpha_periodic_band_structure_eht(elements, ec === elements ? coords : ec, lat, cfg, ne),
    );
    assert(bad.error !== undefined, `invalid band input ${ec}/${lat}/${ne} must be an error`);
  }
  const isJson = (parsed) => {
    try {
      JSON.parse(parsed);
      return true;
    } catch {
      return false;
    }
  };
  assert(
    isJson(wasm.alpha_periodic_band_structure_eht('[6,6]', '[0,0,0]', lattice, config, 8)),
    'parser errors must be valid JSON',
  );
});

test('sTDA UV-Vis validates parameters and returns oscillator data', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const narrow = JSON.parse(wasm.compute_stda_uvvis('[8,1,1]', water, 0.3, 1.0, 8.0, 500, 'gaussian'));
  assert(narrow.excitations.length === 0, 'water has no EHT excitation below 8 eV');
  const result = JSON.parse(wasm.compute_stda_uvvis('[8,1,1]', water, 0.3, 1.0, 20.0, 500, 'gaussian'));
  assert(!result.error, `sTDA error: ${result.error}`);
  assert(result.energies_ev.length === 500 && result.wavelengths_nm.length === 500, 'grid');
  assert(result.absorptivity.length === 500, 'absorptivity');
  assert(result.excitations.length === 3, 'excitations');
  assert(result.sigma === 0.3 && result.broadening === 'Gaussian', 'metadata');
  assert(result.energies_ev.every(Number.isFinite) && result.absorptivity.every(Number.isFinite), 'finite');
  assert(Math.abs(Math.max(...result.absorptivity) - 11357.613944813142) < 1e-9, 'reference absorptivity');
  assert(result.excitations.every((ex) => ex.energy_ev > 0 && ex.wavelength_nm > 0), 'excitation energies');
  assert(result.excitations.every((ex) => ex.from_mo < ex.to_mo), 'MO ordering');
  assert(result.excitations.every((ex) => Number.isFinite(ex.transition_dipole)), 'transition dipoles');

  const lorentz = JSON.parse(wasm.compute_stda_uvvis('[8,1,1]', water, 0.3, 1.0, 20.0, 500, 'lorentzian'));
  assert(
    lorentz.broadening === 'Lorentzian' &&
      lorentz.absorptivity.some((value, i) => value !== result.absorptivity[i]),
    'Lorentzian broadening differs',
  );

  for (const args of [
    ['[8,1,1]', water, 0, 1.0, 8.0, 500, 'gaussian'],
    ['[8,1,1]', water, -0.3, 1.0, 8.0, 500, 'gaussian'],
    ['[8,1,1]', water, Number.NaN, 1.0, 8.0, 500, 'gaussian'],
    ['[8,1,1]', water, 0.3, 2.0, 1.0, 500, 'gaussian'],
    ['[8,1,1]', water, 0.3, 1.0, 8.0, 1, 'gaussian'],
    ['[8,1,1]', water, 0.3, 1.0, 8.0, 500, 'foo'],
  ]) {
    assert(
      JSON.parse(wasm.compute_stda_uvvis(...args)).error !== undefined,
      'invalid sTDA parameters must be an error',
    );
  }
  for (const [elements, coords] of [
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]'],
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]'],
    ['[]', '[]'],
    ['[0,1,1]', water],
  ]) {
    assert(
      JSON.parse(wasm.compute_stda_uvvis(elements, coords, 0.3, 1.0, 8.0, 500, 'gaussian')).error !== undefined,
      'invalid geometry must be an error',
    );
  }
});

test('Fluorescence validates config and reports the emitting state', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const narrow = JSON.parse(wasm.compute_fluorescence('[8,1,1]', water, 0.25, 0.5, 8.0, 400, 0.0, 1.0, 1e-3, 'gaussian'));
  assert(narrow.error?.includes('below 8.500 eV'), `empty window error: ${narrow.error}`);
  const result = JSON.parse(wasm.compute_fluorescence('[8,1,1]', water, 0.25, 0.5, 20.0, 400, 0.0, 1.0, 1e-3, 'gaussian'));
  assert(!result.error, `fluorescence error: ${result.error}`);
  assert(result.energies_ev.length === 400 && result.intensity.length === 400, 'grid');
  assert(Math.abs(result.absorption_energy_ev - 15.21335452140932) < 1e-9, 'absorption energy');
  assert(Math.abs(result.emission_energy_ev - 15.21335452140932) < 1e-9, 'emission energy');
  assert(Math.abs(result.emission_wavelength_nm - 81.49694942395548) < 1e-9, 'emission wavelength');
  assert(Math.abs(result.radiative_rate_hz - 1662778788.9119468) < 1e-3, 'Einstein A');
  assert(Math.abs(result.radiative_lifetime_ns - 0.6014029085939678) < 1e-9, 'lifetime');
  assert(result.kasha === false, 'water emitter is not the lowest singlet');
  assert(Math.abs(Math.max(...result.intensity) - 1) < 1e-12, 'normalized band');
  assert(result.energies_ev.every(Number.isFinite) && result.intensity.every(Number.isFinite), 'finite');

  const shifted = JSON.parse(wasm.compute_fluorescence('[8,1,1]', water, 0.25, 0.5, 20.0, 400, 0.5, 1.0, 1e-3, 'gaussian'));
  assert(Math.abs(shifted.emission_energy_ev - (result.emission_energy_ev - 0.5)) < 1e-12, 'Stokes shift');

  for (const args of [
    ['[8,1,1]', water, 0, 0.5, 8.0, 400, 0, 1, 1e-3, 'gaussian'],
    ['[8,1,1]', water, -0.25, 0.5, 8.0, 400, 0, 1, 1e-3, 'gaussian'],
    ['[8,1,1]', water, 0.25, 2.0, 1.0, 400, 0, 1, 1e-3, 'gaussian'],
    ['[8,1,1]', water, 0.25, 0.5, 8.0, 1, 0, 1, 1e-3, 'gaussian'],
    ['[8,1,1]', water, 0.25, 0.5, 8.0, 400, Number.NaN, 1, 1e-3, 'gaussian'],
    ['[8,1,1]', water, 0.25, 0.5, 8.0, 400, -1, 1, 1e-3, 'gaussian'],
    ['[8,1,1]', water, 0.25, 0.5, 8.0, 400, 0, 0.5, 1e-3, 'gaussian'],
    ['[8,1,1]', water, 0.25, 0.5, 8.0, 400, 0, 1, Number.NaN, 'gaussian'],
    ['[8,1,1]', water, 0.25, 0.5, 8.0, 400, 0, 1, 1e-3, 'foo'],
  ]) {
    assert(
      JSON.parse(wasm.compute_fluorescence(...args)).error !== undefined,
      'invalid fluorescence config must be an error',
    );
  }
  for (const [elements, coords] of [
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297]'],
    ['[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]'],
    ['[]', '[]'],
    ['[0,1,1]', water],
  ]) {
    assert(
      JSON.parse(wasm.compute_fluorescence(elements, coords, 0.25, 0.5, 8.0, 400, 0, 1, 1e-3, 'gaussian')).error !== undefined,
      'invalid fluorescence geometry must be an error',
    );
  }
});

test('Vibrational analysis and IR spectrum validate controls', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const analysis = JSON.parse(wasm.compute_vibrational_analysis('[8,1,1]', water, 'eht', 0));
  assert(!analysis.error, `vibrational error: ${analysis.error}`);
  assert(analysis.n_atoms === 3 && analysis.modes.length === 9, 'modes');
  assert(analysis.n_real_modes === 3, 'real modes');
  assert(analysis.method === 'EHT', 'method');
  assert(Math.abs(analysis.zpve_ev - 0.527535537277996) < 1e-6, 'ZPVE');
  const frequencies = analysis.modes.map((mode) => mode.frequency_cm1).sort((a, b) => a - b);
  assert(frequencies.slice(0, 6).every((value) => Math.abs(value) < 1), 'translations and rotations at zero');
  assert(
    [1304.479536, 3581.439731, 3623.802909].every((value, i) => Math.abs(frequencies[6 + i] - value) < 1e-2),
    'EHT frequencies',
  );

  for (const [method, step] of [['foo', 0], ['eht', -0.005], ['eht', Number.NaN]]) {
    assert(
      JSON.parse(wasm.compute_vibrational_analysis('[8,1,1]', water, method, step)).error !== undefined,
      `invalid vibrational input ${method}/${step}`,
    );
  }
  assert(
    JSON.parse(wasm.compute_vibrational_analysis('[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]', 'eht', 0)).error !== undefined,
    'vibrational coordinate mismatch',
  );

  const uff = JSON.parse(wasm.compute_vibrational_analysis_uff('O', '[8,1,1]', water, 0));
  assert(!uff.error, `UFF vibrational error: ${uff.error}`);
  assert(uff.method === 'UFF' && uff.n_atoms === 3 && uff.n_real_modes === 3, 'UFF vibrational payload');
  assert(JSON.stringify(uff.elements) === '[8,1,1]' && uff.n_imaginary_modes === 0, 'UFF vibrational metadata');
  const uffReal = uff.modes.filter((mode) => mode.is_real);
  const uffExpected = [1757.4598999427346, 3706.0462968790475, 3759.6865897106463];
  assert(uffReal.length === uffExpected.length, 'UFF real mode count');
  for (let i = 0; i < uffExpected.length; i += 1) {
    assert(
      Math.abs(uffReal[i].frequency_cm1 - uffExpected[i]) < 1e-9,
      `UFF frequency ${i}: ${uffReal[i].frequency_cm1}`,
    );
  }
  for (const [smiles, elements, coords] of [
    ['O', '[6,6,6]', water],
    ['not_a_smiles', '[8,1,1]', water],
    ['O', '[8,1,1]', water.slice(0, -2)],
    ['O', '[8,1,1]', '[0,0,0,0.9572,0,0,-0.239987,0.927297,0,1]'],
  ]) {
    assert(
      JSON.parse(wasm.compute_vibrational_analysis_uff(smiles, elements, coords, 0)).error !== undefined,
      `invalid UFF vibrational input ${smiles}/${elements} must be an error`,
    );
  }
  assert(
    JSON.parse(wasm.compute_vibrational_analysis_uff('O', '[8,1,1]', water, -0.005)).error !== undefined,
    'negative UFF step must be an error',
  );

  const spectrum = JSON.parse(wasm.compute_ir_spectrum(JSON.stringify(analysis), 15, 400, 4000, 1000));
  assert(!spectrum.error, `IR error: ${spectrum.error}`);
  assert(spectrum.wavenumbers.length === 1000 && spectrum.intensities.length === 1000, 'IR grid');
  assert(spectrum.wavenumbers[0] === 400 && spectrum.wavenumbers[999] === 4000, 'IR range');
  assert(spectrum.gamma === 15, 'IR gamma');
  assert(spectrum.peaks.length === 3, 'IR peaks');
  assert(Math.abs(Math.max(...spectrum.intensities) - 8.328845830911437) < 1e-5, 'IR maximum');
  assert(spectrum.wavenumbers.every(Number.isFinite) && spectrum.intensities.every(Number.isFinite), 'IR finite');

  for (const args of [
    [analysis, 0, 400, 4000, 1000],
    [analysis, -1, 400, 4000, 1000],
    [analysis, 15, 4000, 400, 1000],
    [analysis, 15, 400, 4000, 1],
  ]) {
    assert(JSON.parse(wasm.compute_ir_spectrum(JSON.stringify(args[0]), args[1], args[2], args[3], args[4])).error !== undefined, 'invalid IR parameters');
  }
});

test('assign_peaks validates inputs and returns group matches', () => {
  const result = JSON.parse(wasm.assign_peaks('[1640,3000,3600]', '[12,20,25]', '[8,1,1]', ''));
  assert(!result.error, `assign_peaks error: ${result.error}`);
  assert(result.functional_groups.length === 2, 'functional groups');
  assert(result.functional_groups.includes('H-O-H bend'), 'bend group');
  assert(result.functional_groups.includes('O-H (free)'), 'OH group');
  assert(result.assignments.length === 3, 'assignments');
  assert(Math.abs(result.assignments[0].confidence - 0.6753246753246753) < 1e-12, 'confidence');

  for (const args of [
    ['[]', '[]', '[8,1,1]', ''],
    ['[1640,3000]', '[12]', '[8,1,1]', ''],
    ['[1640]', '[1]', '[]', ''],
    ['[1640]', '[1]', '[8,1,1]', '[[[0,0,0]]]'],
    ['[1640]', '[1]', '[8,1,1]', '[[[0,0]]]'],
    ['[1640]', '[1]', '[8,1,1]', 'notjson'],
  ]) {
    const bad = JSON.parse(wasm.assign_peaks(...args));
    assert(bad.error !== undefined, 'invalid assign_peaks input must be an error');
  }
  const badModes = wasm.assign_peaks('[1640]', '[1]', '[8,1,1]', 'notjson');
  assert(JSON.parse(badModes).error !== undefined, 'mode displacement error is valid JSON');
});

test('ESP grid metadata, typed values and JSON values agree', () => {
  const water = '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]';
  const grid = JSON.parse(wasm.compute_esp('[8,1,1]', water, 0.5, 2.0));
  assert(!grid.error, `ESP error: ${grid.error}`);
  assert(grid.dims.join(',') === '12,11,9', 'ESP dimensions');
  assert(Math.abs(grid.origin[0] + 2.239987) < 1e-12, 'ESP origin');
  assert(grid.values.length === 12 * 11 * 9, 'ESP value count');
  assert(grid.values.every(Number.isFinite), 'ESP finite');
  assert(Math.abs(grid.values[0] - -0.01732937014880641) < 1e-12, 'ESP first value');
  assert(Math.abs(Math.max(...grid.values) - 2.0254684020148606) < 1e-12, 'ESP maximum');

  const info = JSON.parse(wasm.compute_esp_grid_info('[8,1,1]', water, 0.5, 2.0));
  assert(!info.error, `ESP info error: ${info.error}`);
  assert(info.dims.join(',') === grid.dims.join(','), 'metadata dimensions match');
  assert(Math.abs(info.origin[0] - grid.origin[0]) < 1e-12, 'metadata origin matches');
  assert(info.spacing === grid.spacing, 'metadata spacing matches');
  assert(!('n_values' in info), 'metadata has no phantom n_values field');

  const typed = wasm.compute_esp_grid_typed('[8,1,1]', water, 0.5, 2.0);
  assert(typed.length === grid.values.length, 'typed length');
  assert(typed[0] === grid.values[0] && typed[typed.length - 1] === grid.values[grid.values.length - 1], 'typed values');

  for (const args of [
    ['[8,1,1]', water, 0, 2],
    ['[8,1,1]', water, -1, 2],
    ['[8,1,1]', water, Number.NaN, 2],
    ['[8,1,1]', water, 0.5, -1],
    ['[8,1,1]', water, 0.5, Number.NaN],
    ['[8,1,1]', water, 1e-9, 2],
    ['[]', '[]', 0.5, 2],
    ['[8,1,1]', '[0,0,0,1,0,0]', 0.5, 2],
    ['[8,1,1]', '[0,0,0,NaN,0,0,-0.24,0.93,0]', 0.5, 2],
    ['[0,1,1]', water, 0.5, 2],
    ['[119,1,1]', water, 0.5, 2],
  ]) {
    assert(
      JSON.parse(wasm.compute_esp(...args)).error !== undefined,
      `compute_esp must reject ${args.slice(2)}`,
    );
    assert(
      JSON.parse(wasm.compute_esp_grid_info(...args)).error !== undefined,
      `compute_esp_grid_info must reject ${args.slice(2)}`,
    );
    assert(wasm.compute_esp_grid_typed(...args).length === 0, 'typed API returns empty on error');
  }
});

test('NEB backend availability follows element parameter coverage', () => {
  const flags = (elements) => {
    const rows = JSON.parse(wasm.list_neb_backends(elements));
    assert(!rows.error, `list_neb_backends error: ${rows.error}`);
    return Object.fromEntries(rows.map((row) => [row.method, row.available]));
  };

  const complete = flags('[6,1,1,8]');
  for (const method of ['uff', 'mmff94', 'pm3', 'xtb', 'gfn1', 'gfn2', 'hf3c']) {
    assert(complete[method] === true, `${method} should be available for CH3OH`);
  }

  const silicon = flags('[14]');
  assert(silicon.uff && silicon.mmff94 && silicon.pm3 && silicon.xtb && silicon.gfn1 && silicon.gfn2, 'Si coverage');
  assert(silicon.hf3c === false, 'HF-3c has no Si basis');

  const iron = flags('[26]');
  assert(iron.mmff94 === true, 'MMFF94 types Fe ions');
  assert(iron.hf3c === false, 'HF-3c has no Fe basis');

  for (const method of ['uff', 'mmff94', 'pm3', 'xtb', 'gfn1', 'gfn2', 'hf3c']) {
    assert(flags('[92]')[method] === false, `${method} must be unavailable for uranium`);
  }

  for (const invalid of ['[]', '[0]', '[119]', '[255]']) {
    assert(
      JSON.parse(wasm.list_neb_backends(invalid)).error !== undefined,
      `invalid elements ${invalid} must be an error`,
    );
  }
});

test('Unit cells, GFN wrappers and orbital meshes validate input', () => {
  const cell = JSON.parse(wasm.create_unit_cell(5, 5, 5, 90, 90, 90));
  assert(cell.volume === 125 && cell.a === 5, 'cubic cell');
  for (const args of [
    [0, 5, 5, 90, 90, 90],
    [-5, 5, 5, 90, 90, 90],
    [5, 5, 5, 0, 90, 90],
    [5, 5, 5, 180, 90, 90],
    [Number.NaN, 5, 5, 90, 90, 90],
    [5, 5, 5, 90, 90, 180],
  ]) {
    assert(JSON.parse(wasm.create_unit_cell(...args)).error !== undefined, `invalid cell ${args}`);
  }

  const water = '[8,1,1]';
  const coords = '[0,0,0,0.96,0,0,-0.24,0.93,0]';
  for (const [elements, geometry] of [['[0,1,1]', coords], ['[-1,1,1]', coords], ['[119,1,1]', coords], ['[8,1,1]', '[0,0,0]']]) {
    assert(JSON.parse(wasm.compute_gfn1(elements, geometry)).error !== undefined, `GFN1 ${elements}`);
    assert(JSON.parse(wasm.compute_gfn2(elements, geometry)).error !== undefined, `GFN2 ${elements}`);
  }
  assert(!JSON.parse(wasm.compute_gfn1(water, coords)).error, 'GFN1 water');
  assert(!JSON.parse(wasm.compute_gfn2(water, coords)).error, 'GFN2 water');

  for (const [mo, spacing, iso] of [[0, 0.5, 0.02], [0, 0.5, Number.NaN], [0, 0.5, Number.POSITIVE_INFINITY], [-1, 0.5, 0.02], [1.5, 0.5, 0.02], [99, 0.5, 0.02], [0, 0, 0.02]]) {
    const mesh = JSON.parse(wasm.eht_orbital_mesh(water, coords, mo, spacing, iso));
    if (mo === 0 && spacing === 0.5 && iso === 0.02) {
      assert(!mesh.error && Math.abs(mesh.isovalue - 0.02) < 1e-6, 'valid EHT mesh');
    } else {
      assert(mesh.error !== undefined, `invalid EHT mesh ${mo}/${spacing}/${iso}`);
    }
  }
});

test('SMILES parsing and volumetric grid extents report stable payloads', () => {
  const parsed = JSON.parse(wasm.parse_smiles('CCO'));
  assert(parsed.num_atoms === 9 && parsed.num_bonds === 8, 'ethanol atom/bond counts');
  assert(parsed.atoms.length === 9, 'ethanol atom rows');
  assert(parsed.atoms[0].element === 6 && parsed.atoms[2].element === 8, 'element order');
  assert(parsed.atoms[0].hybridization === 'SP3' && parsed.atoms[0].formal_charge === 0, 'atom metadata');
  const empty = JSON.parse(wasm.parse_smiles(''));
  assert(empty.num_atoms === 0 && empty.num_bonds === 0 && empty.atoms.length === 0, 'empty SMILES');
  for (const smiles of ['   ', 'not_a_smiles']) {
    assert(JSON.parse(wasm.parse_smiles(smiles)).error !== undefined, `parse '${smiles}'`);
  }

  const water = '[0,0,0, 0.96,0,0, -0.24,0.93,0]';
  const info = JSON.parse(wasm.eht_volumetric_grid_info('[8,1,1]', water, 0.2, 2.0));
  assert(!info.error, `grid info error: ${info.error}`);
  assert(info.spacing === 0.2 && info.dims.length === 3, 'grid spacing/dims');
  assert(info.dims.every((n) => Number.isInteger(n) && n > 0), 'positive integer dims');
  assert(info.origin.length === 3 && info.origin.every(Number.isFinite), 'finite origin');
  for (const [spacing, padding] of [[0, 2], [Number.NaN, 2], [0.2, -1], [0.2, Number.NaN], [0.2, Number.POSITIVE_INFINITY]]) {
    assert(
      JSON.parse(wasm.eht_volumetric_grid_info('[8,1,1]', water, spacing, padding)).error !== undefined,
      `invalid grid info ${spacing}/${padding}`,
    );
  }
});

test('NEB single-point energy and gradient validate input', () => {
  const coords = JSON.stringify(JSON.parse(wasm.embed('CCO', 42)).coords);
  const energy = JSON.parse(wasm.neb_single_point_energy('uff', 'CCO', coords));
  assert(!energy.error, `NEB energy error: ${energy.error}`);
  assert(Math.abs(energy.energy - 6.993048432903878) < 1e-9, 'NEB UFF energy');
  assert(energy.method === 'uff', 'NEB energy method');

  const gradient = JSON.parse(wasm.neb_energy_and_gradient('uff', 'CCO', coords));
  assert(!gradient.error, `NEB gradient error: ${gradient.error}`);
  assert(Math.abs(gradient.energy - 6.993048432903878) < 1e-9, 'NEB gradient energy');
  assert(gradient.gradient.length === 27, 'NEB gradient length');
  assert(gradient.gradient.every(Number.isFinite), 'NEB gradient finite');

  for (const [method, smiles, geometry] of [
    ['uff', '', '[]'],
    ['nope', 'CCO', coords],
    ['uff', 'CCO', '[]'],
  ]) {
    assert(
      JSON.parse(wasm.neb_single_point_energy(method, smiles, geometry)).error !== undefined,
      `invalid NEB energy ${method}/${smiles} must be an error`,
    );
    assert(
      JSON.parse(wasm.neb_energy_and_gradient(method, smiles, geometry)).error !== undefined,
      `invalid NEB gradient ${method}/${smiles} must be an error`,
    );
  }
});

test('UFF simplified NEB validates counts and coordinate lengths', () => {
  const coords = JSON.stringify(JSON.parse(wasm.embed('CCO', 42)).coords);
  const path = JSON.parse(wasm.compute_simplified_neb_path('CCO', coords, coords, 5, 2, 0.1, 0.01));
  assert(!path.error, `UFF NEB error: ${path.error}`);
  assert(path.images.length === 5, 'five UFF NEB images');
  assert(path.images.every((image) => Number.isFinite(image.potential_energy_kcal_mol)), 'finite UFF NEB energies');
  assert(path.notes.length === 2, 'UFF NEB notes');

  for (const [images, iter] of [[0, 1], [1, 1], [-1, 1], [1.5, 1], [1001, 1], [5, 0], [5, -1], [5, 1.5]]) {
    assert(
      JSON.parse(
        wasm.compute_simplified_neb_path('CCO', coords, coords, images, iter, 0.1, 0.01),
      ).error !== undefined,
      `invalid UFF NEB counts ${images}/${iter} must be an error`,
    );
  }
  assert(
    JSON.parse(wasm.compute_simplified_neb_path('', coords, coords, 5, 2, 0.1, 0.01)).error !== undefined,
    'empty UFF NEB SMILES must be an error',
  );
  const short = JSON.stringify(JSON.parse(coords).slice(0, -1));
  assert(
    JSON.parse(wasm.compute_simplified_neb_path('CCO', short, coords, 5, 2, 0.1, 0.01)).error !== undefined,
    'short UFF NEB coordinates must be an error',
  );
});

test('Configurable NEB validates image and iteration counts', () => {
  const coords = JSON.stringify(JSON.parse(wasm.embed('CCO', 42)).coords);
  const path = JSON.parse(
    wasm.compute_neb_path_with_method('CCO', coords, coords, 3, 1, 0.1, 0.01, 'uff'),
  );
  assert(!path.error, `NEB error: ${path.error}`);
  assert(path.images.length === 3, 'three NEB images');
  assert(path.images.every((image) => Number.isFinite(image.potential_energy_kcal_mol)), 'finite NEB energies');
  assert(path.notes.length === 2, 'NEB notes');

  for (const [images, iter] of [[1, 1], [-1, 1], [1.5, 1], [1001, 1], [3, 0], [3, -1], [3, 1.5]]) {
    assert(
      JSON.parse(
        wasm.compute_neb_path_with_method('CCO', coords, coords, images, iter, 0.1, 0.01, 'uff'),
      ).error !== undefined,
      `invalid NEB counts ${images}/${iter} must be an error`,
    );
  }
  assert(
    JSON.parse(
      wasm.compute_neb_path_with_method('', coords, coords, 3, 1, 0.1, 0.01, 'uff'),
    ).error !== undefined,
    'empty NEB SMILES must be an error',
  );
  assert(
    JSON.parse(
      wasm.compute_neb_path_with_method('CCO', coords, coords, 3, 1, 0.1, 0.01, 'nope'),
    ).error !== undefined,
    'invalid NEB backend must be an error',
  );
});

test('Broadened IR validates n_points and reports the spectrum grid', () => {
  const elements = JSON.stringify([8, 1, 1]);
  const coords = JSON.stringify([0, 0, 0, 0.9572, 0, 0, -0.239987, 0.927297, 0]);
  const r = JSON.parse(
    wasm.compute_ir_spectrum_broadened(
      elements, coords, 'eht', 15, 400, 4000, 200, 'lorentzian', 0, '',
    ),
  );
  assert(!r.error, `broadened IR error: ${r.error}`);
  assert(r.wavenumbers.length === 200 && r.intensities.length === 200, 'IR grid');
  assert(r.wavenumbers[0] === 400 && Math.abs(r.wavenumbers[199] - 3999.9999999999995) < 1e-12, 'IR range');
  assert(r.gamma === 15, 'IR gamma');
  assert(Math.abs(Math.max(...r.intensities) - 8.328686882343089) < 1e-5, 'IR maximum');
  for (const n of [0, 1, -1, 1.5, Number.NaN]) {
    assert(
      JSON.parse(
        wasm.compute_ir_spectrum_broadened(
          elements, coords, 'eht', 15, 400, 4000, n, 'lorentzian', 0, '',
        ),
      ).error !== undefined,
      `invalid n_points ${n} must be an error`,
    );
  }
});

test('A misspelled line shape is an error, not a silent Lorentzian', () => {
  const elements = JSON.stringify([8, 1, 1]);
  const coords = JSON.stringify([0, 0, 0.1173, 0, 0.7572, -0.4692, 0, -0.7572, -0.4692]);
  const r = JSON.parse(
    wasm.compute_ir_spectrum_broadened(
      elements, coords, 'pm3', 10.0, 400.0, 4000.0, 100, 'gauassian', 0.0, '',
    ),
  );
  assert(r.error !== undefined, 'the typo must be an error');
  assert(r.error.includes('gaussian'), `the error must name the line shapes: ${r.error}`);
});

(async () => {
  await testAsync('WebGPU status reports fallback and retains init errors', async () => {
    if (typeof wasm.webgpu_status !== 'function') {
      console.log('    [SKIP] experimental-gpu is not compiled into this WASM package');
      return;
    }
    const before = JSON.parse(wasm.webgpu_status());
    assert(before.initialized === false, 'status before init must be uninitialized');
    assert(before.gpu_available === false, 'status before init must not claim a GPU');
    assert(before.backend === 'CPU-fallback', `fallback backend: ${before.backend}`);
    assert(before.error === null, 'no error before init');

    const initialized = JSON.parse(await wasm.init_webgpu());
    assert(initialized.initialized === false, 'Node has no navigator.gpu');
    assert(initialized.gpu_available === false, 'Node must use CPU fallback');
    assert(initialized.backend === 'CPU-fallback', 'fallback backend after failure');
    assert(
      typeof initialized.error === 'string' && initialized.error.includes('navigator.gpu'),
      `init error: ${initialized.error}`,
    );

    const after = JSON.parse(wasm.webgpu_status());
    assert(after.initialized === false && after.gpu_available === false, 'fallback after init');
    assert(after.error === initialized.error, 'status must retain the init error');

    const retry = JSON.parse(await wasm.init_webgpu());
    assert(retry.error === initialized.error, 'retry must report the same adapter error');
    assert(JSON.stringify(retry) === JSON.stringify(after), 'retry status is stable');
  });

  console.log('='.repeat(60));
  console.log(`Results: ${passed} passed, ${failed} failed`);
  console.log('='.repeat(60));
  process.exit(failed > 0 ? 1 : 0);
})();
