# Surface audit

Inventory of the public surfaces beyond the 120 CLI commands.

## Summary

| Surface | Audited | Evidence |
|---|---|---|
| CLI commands | 120/120 | `docs/audit/functional-audit.md` (96 FIXED, 24 PASS) |
| Rust root API | 120/120 unique names indexed | `docs/api/rust.md#root-function-index`; 1279 library tests (3 ignored) under the audited feature set |
| Python exports | 178 `__all__` entries in the audited feature build | every name resolves; docs table covers all canonical/alias names; 159 integration tests |
| WASM exports | 240 exports | every name defined; TypeScript tables cover canonical names + alpha/beta generic row; 130 Node tests |
| Documentation pages | 125/125 checked | 123 content pages (54 FIXED, 69 PASS) + 2 audit meta pages; links, anchors, images and Mermaid syntax machine-checked; 69 algorithm pages in the sidebar; build passes |

## Documentation pages

| Page | Status | Notes |
|---|---|---|
| `docs/algorithm/active-learning.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/bounds-matrix.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/canonical-smiles.md` | FIXED | reviewed and corrected during this audit (contracts, measured values, cross-surface errors or broken anchors). |
| `docs/algorithm/cif-io.md` | FIXED | reviewed and corrected during this audit (checked/unchecked Rust contracts, validation and measured values). |
| `docs/algorithm/configuration-interaction.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/conformer-ensembles.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/density-of-states.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/descriptors.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/dipole-moments.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/distance-geometry.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/electrostatic-potential.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/embedding.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/empirical-pka.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/enhanced-sampling.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/epr.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/etkdg-refinement.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/extended-huckel-theory.md` | FIXED | reviewed and corrected during this audit (contracts, measured values, cross-surface errors or broken anchors). |
| `docs/algorithm/fluorescence.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/force-fields.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/framework-optimization.md` | FIXED | reviewed and corrected during this audit (contracts, measured values, cross-surface errors or broken anchors). |
| `docs/algorithm/free-energy.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/gcmc.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/getaway.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/hapticity.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/hf3c-quantum-engine.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/hybrid-dft.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/implicit-solvation.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/ir-peak-assignment.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/ir-spectroscopy.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/kmc.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/ks-dft.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/machine-learning-potentials.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/materials-assembly.md` | FIXED | reviewed and corrected during this audit (contracts, measured values, cross-surface errors or broken anchors). |
| `docs/algorithm/metal-topology.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/microkinetic-networks.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/mlip.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/molecular-alignment.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/molecular-dynamics.md` | FIXED | reviewed; broken API anchors corrected and seed contracts updated. |
| `docs/algorithm/mp2.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/neb-paths.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/nmr-all.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/nmr-spectroscopy.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/open-shell-hf.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/overview.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/periodic-molecules.md` | FIXED | new conceptual page; Mermaid diagram and space-group/periodic-molecule contracts checked. |
| `docs/algorithm/population-analysis.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/property-ensemble.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/qmmm.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/quantum-validation-roadmap.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/raman.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/rdf-descriptors.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/reaction-networks.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/redox-pka.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/rings-stereo.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/rism.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/semiempirical-gradients.md` | FIXED | reviewed and corrected during this audit (checked/unchecked Rust contracts, validation and measured values). |
| `docs/algorithm/smarts-matching.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/smiles-parsing.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/strain-energy.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/surface-area.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/transition-state-theory.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/tree-models.md` | FIXED | reviewed and corrected during this audit (contracts, measured values, cross-surface errors or broken anchors). |
| `docs/algorithm/uvvis-spectroscopy.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/validation.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/vcd-roa.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/algorithm/web-transport.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/webgpu-validation.md` | FIXED | reviewed and corrected during this audit (harness, report contract and accelerated ESP parity). |
| `docs/algorithm/whim.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/algorithm/xps.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/audit/export-inventory.md` | PASS | generated name inventory; links checked. |
| `docs/audit/report.md` | FIXED | consolidated audit report; links, counts, gates and reproduction checked. |
| `docs/audit/commit-log.md` | PASS | generated log of 211 audit commits; links checked. |
| `docs/audit/library-audit.md` | PASS | audit registry; reconciled against export inventory and CLI catalogue. |
| `docs/audit/pass-revalidation.md` | PASS | generated per-row execution log for the LIB/CLI PASS rows; 0 failures. |
| `docs/audit/scope-exclusions.md` | FIXED | no active exclusions; same-topology UFF and connectivity-changing PM3 CI-NEB segments have ASE NEB parity gates, and approach/departure frames have quantified geometric-contract fixtures. |
| `docs/audit/surface-audit.md` | PASS | this inventory; links checked. |
| `docs/api/cli.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/api/complete-supported-reference.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/api/python.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/api/rust.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/api/typescript.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/audit/functional-audit.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/benchmarks.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/dynamics_reactivity_roadmap.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/experimental/alpb.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/alpha.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/beta.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/cga.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/cpm.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/d4.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/edl.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/eeq.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/gsm.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/kpm.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/mbh.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/overview.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/randnla.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/riemannian.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/experimental/sdr.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/guide/cli.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/guide/getting-started.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/guide/gpu-portability.md` | FIXED | reviewed and corrected during this audit (harness, report contract and accelerated ESP parity). |
| `docs/guide/live-examples.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/guide/metal-eht-validity.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/guide/migration-1.0.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/guide/migration-2.0.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/guide/python.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/guide/reaction-backends.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/guide/reaction-viewer.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/guide/rust.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/guide/typescript.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/guide/what-is-sci-form.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/index.md` | FIXED | reviewed and corrected during this audit (stale status/version, wrapper claims, missing CLI/API section or broken anchors). |
| `docs/nmr_detailed_roadmap.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/release-checklist-1.0.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/release-checklist-2.0.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/release-checklist-2.1.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/release-checklist-2.2.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/spectroscopy_roadmap.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/v2-roadmap.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/v2.1-roadmap.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/v2.2-roadmap.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/validation/cross-library-validation.es.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/validation/full-matrix.md` | PASS | links/anchors/images checked; API references checked against source. |
| `docs/validation/scientific-validation.md` | PASS | links/anchors/images checked; API references checked against source. |

## Cross-surface checks

- `python3 scripts/check_feature_parity.py`: CI and release feature lists agree.
- Python `__all__`: no missing attributes in a build with the audited feature set.
- WASM: every exported symbol resolves; Node integration suite is 38/38.
- `npm run docs:build`: clean build with MathJax, Mermaid blocks and internal links.
- Root functions: every `pub fn` in `src/lib.rs` appears in the Rust function index.
- Full name lists: [`export-inventory.md`](./export-inventory) (120 unique Rust root
  functions, Python `__all__`, 240 WASM exports).
- Library-only functions: [`library-audit.md`](./library-audit) records the
  one-by-one checks for entry points without a CLI command.

