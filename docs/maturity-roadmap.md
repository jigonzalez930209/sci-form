# Maturity Roadmap for `sci-form`

## Starting Diagnosis: Where Does `sci-form` Stand Today?

On a 5-stage maturity scale for open-source scientific software, **`sci-form` (v2.3.x)** currently sits at **Stage 2 ("Advanced technical suite, nascent ecosystem")**:

* **Strengths already achieved:** pure-Rust implementation with zero C++ dependencies, four synchronized surfaces (Rust, Python, WASM, CLI), typed errors (`SciFormError`), deterministic force fields, interactive WASM examples, and an automated validation campaign against external oracles (`122/129` PASS in the baseline campaign).
* **Primary bottleneck:** the library grew very rapidly in **functional breadth** (ETKDG, MMFF94, EHT, PM3, xTB, HF-3c, CISD, NMR, periodicity, OPES, ANI), but still carries debt in **focus, modularity, API ergonomics, and external credibility/adoption**.

The guiding principle of this roadmap is clear: **temporarily stop adding new quantum or force-field methods** and concentrate effort on consolidating, modularizing, validating, and making adoptable what already exists. In computational chemistry, 3 rock-solid modules generate far more adoption than 15 uneven ones.

---

## Stage 2 → 3 (Immediate Next Step): Consolidation, Focus & Ergonomics
**Suggested horizon:** 1 to 3 months | **Goal:** An external user can install `sci-form`, trust its results, and use it without surprises or friction.

### 1. Strict boundary between `stable` and `experimental`
* **Isolate incomplete modules:** move everything that is not production-ready behind opt-in feature flags (e.g., `experimental-ani`, `experimental-reaxff`): the `ani` module with test weights, ReaxFF without a complete `ffield` parser or analytical gradients, and pending parts of NMR/UV-Vis.
* **Public stability matrix:** publish an explicit table per module in `README.md` and `docs.rs` with three tiers (`Stable`, `Beta`, `Experimental`), stating expected accuracy and valid use cases.

### 2. Validation suite closure and transparency
* **Resolve the non-PASS baseline rows (`122/129` → `129/129`):** fix real discrepancies against oracles (RDKit, `tblite`, PySCF, MOPAC, LAMMPS) or document with physical rigor why a tolerance differs.
* **Public error report:** automatically generate a documentation page on every release with quantitative metrics ($\text{MAE}$, $\text{RMSE}$, max error, and convergence rate) broken down by method and chemical family.

### 3. Unified ergonomics in the Rust API
* **Eliminate coordinate ambiguity:** flat arrays `[x0, y0, z0, ...]` and matrices `[[x, y, z]; N]` currently coexist. Introduce a lightweight zero-cost type (e.g., `CoordsRef<'a>` / `Geometry`) with `From` conversions so functions accept both formats uniformly.
* **Unit consistency:** eliminate the "units are not uniform" caveat. Standardize a single internal convention (defaulting to $\text{eV}$ for `Energy`, with Å for lengths) and return typed structures with explicit conversion methods (`energy.as_ev()`, `energy.as_hartree()`, `energy.as_kcal_mol()`, `energy.as_kj_mol()`, or user-selectable `EnergyUnit`).

### 4. Real Python interoperability and brand resolution
* **Resolve the `sciforma` naming collision:** the PyPI package collides directly in search engines with Microsoft `SciForma`. Migrate to an unambiguous name aligned with the crate (`sci-form-rs`), keeping `sciforma` as a transition shim package with a deprecation warning.
* **Synchronized wheel publishing:** ensure CI (`maturin`) automatically publishes prebuilt wheels to PyPI for Linux (`manylinux` `x86_64` / `aarch64`), macOS (`arm64` / `x86_64`), and Windows (`x86_64`) on every version tag.
* **Native bridges to the Python scientific ecosystem:**
  * Direct zero-copy exchange with **NumPy** arrays (`numpy.ndarray`).
  * Bidirectional converters with **RDKit** (`from_rdkit_mol` / `to_rdkit_mol`).
  * Direct integration with **ASE** (`from_ase_atoms` / `to_ase_atoms`) and a `SciFormCalculator(ase.calculators.calculator.Calculator)` class to plug `sci-form` into existing optimization and dynamics workflows.

**Stage 3 exit criterion:** A researcher or developer can install the latest version in Rust, Python, or JS without compiling from source, understand in 2 minutes which modules are reliable, and connect it to RDKit/ASE/NumPy in under 10 lines of code.

---

## Stage 3 → 4: Modular Architecture & Competitive Accuracy (`v3.0`)
**Suggested horizon:** 3 to 6 months | **Goal:** Scale the architecture to keep compile times low, WASM bundles lightweight, and physical performance competitive in optimization and dynamics.

### 1. Monolith decomposition into a Cargo Workspace
Split the single crate into cohesive sub-crates behind a `sci-form` facade crate:

| Sub-crate | Responsibility | Primary Benefit |
| :--- | :--- | :--- |
| `sci-form-core` | Molecular graphs, SMILES/SMARTS/SMIRKS, stereochemistry, base types (`geometry`, `units`) & IO | Ultra-fast compilation for lightweight tools |
| `sci-form-conformer` | ETKDG, distance geometry, Kabsch alignment, $\text{RMSD}$ | Focused, stable core for cheminformatics |
| `sci-form-ff` | UFF, MMFF94, classical charges (Gasteiger, EEQ), L-BFGS/FIRE optimizers | Compact WASM binary without quantum code |
| `sci-form-qm` | EHT, PM3, xTB (GFN0/1/2), UHF/ROHF, DFT-D4, ESP/DOS/PDOS | Isolated numerical auditing and testing |
| `sci-form-spectroscopy` | IR/Hessian, NMR, UV-Vis, RRHO thermochemistry | Independent evolution of property pipelines |
| `sci-form-dynamics` | MD, NEB, GSM, metadynamics, OPES | Decoupling between energy engines and samplers |

* **Deduplication with `xtalforge`:** since crystallographic work has evolved into `xtalforge`, define a clear boundary (or consume `xtalforge-core` as an optional dependency) to avoid duplicating maintenance on periodic systems and frameworks.

### 2. High-impact scientific and numerical improvements
* **Analytical gradients for xTB (GFN1/GFN2):** replace warm-started central finite differences with analytical gradients. This reduces computational cost from $O(6N)$ evaluations to $O(1)$ per step, enabling genuinely competitive geometry optimizations and molecular dynamics against `tblite`/`xtb`.
* **Complete standard chemical IO:** robust, tolerant readers and writers for industry-standard formats: SDF/MOL (V2000 and V3000), PDB, mmCIF, extended XYZ, and **QCSchema (JSON)** compatibility to interoperate with QCElemental/QCEngine.
* **Production-ready ML potentials:** completely remove toy weights from the main repository and support inference via external trained models (`.safetensors` or ONNX via `ort`/`tract`), cleanly separating architecture from weights.

### 3. Professional-grade WASM
* **Zero JSON serialization on hot paths:** migrate remaining WASM surfaces from JSON strings to `Float64Array` / `Uint8Array` and direct views into WebAssembly linear memory.
* **Modular, lightweight bundles:** provide separate WASM build profiles (e.g., `@sci-form/conformer` under $300\text{--}500\text{ KB}$ Brotli-compressed, alongside a full QM bundle).
* **In-browser parallelism:** optional `wasm-bindgen-rayon` support (Web Workers + `SharedArrayBuffer`) with automatic graceful degradation to single-threaded execution when COOP/COEP headers are unavailable.

**Stage 4 exit criterion:** `sci-form` compiles modularly on demand, runs xTB optimizations with analytical gradients at competitive speed, reads/writes SDF/PDB/QCSchema, and ships a lightweight WASM package without JSON bottlenecks.

---

## Stage 4 → 5: Scientific Credibility, Outreach & Community
**Suggested horizon:** 6 to 12 months | **Goal:** Transition from an author-led project to a verified tool cited and used by independent third parties.

### 1. Public, reproducible benchmarks
Create a dedicated repository (`sci-form-benchmarks`) with reproducible Docker/CI scripts transparently comparing `sci-form` against established references:
* **3D generation & force fields:** `sci-form` vs. RDKit and OpenBabel on **GDB-20** and **GEOM-Drugs** (throughput in molecules/s, peak memory, failure rate, $\text{RMSD}$ distribution, and relative energies).
* **Semi-empirical / tight-binding methods:** `sci-form` vs. `xtb`/`tblite` and MOPAC on standard subsets (**S66**, **GMTKN55**, organic and organometallic complexes).
* **Web / WASM:** cold-start time, bundle size, and in-browser latency vs. JS/WASM alternatives (such as `RDKit.js` / `OpenChemLib`).

### 2. Peer-reviewed validation & citability
* Add a `CITATION.cff` file at the repository root and integrate automated **Zenodo** deposits to mint a citable DOI on every major release.
* Prepare and submit a manuscript to the **Journal of Open Source Software (JOSS)** (which specifically evaluates code quality, documentation, tests, and reproducibility), followed later by a benchmarked paper in the *Journal of Cheminformatics*.

### 3. Positioning around the unique competitive advantage
`sci-form`'s strongest differentiator against giants like RDKit, PySCF, or ORCA is **running 3D chemistry and electronic structure 100% client-side in the browser and in a single pure-Rust binary without C++**.
* **Flagship interactive showcase:** evolve the current live examples into a memorable "3D Molecular Playground": paste a SMILES or draw a molecule → generate conformers → optimize with MMFF94/xTB → render ESP surfaces / HOMO-LUMO orbitals in real time with zero backend server.
* **Targeted launch:** present the playground alongside the benchmarks on *Show HN* (Hacker News), `r/rust`, `r/comp_chem`, MatterModeling StackExchange, and cheminformatics forums, explicitly inviting issues with hard molecules and real-world edge cases.

### 4. Infrastructure for external contributors
* Author `CONTRIBUTING.md`, internal architecture guide (`ARCHITECTURE.md`), `SECURITY.md`, and explicit SemVer + MSRV (*Minimum Supported Rust Version*) policies.
* Maintain a curated backlog of `good first issue` tasks (parsers, regression tests on complex molecules, Python/TS examples) to lower the barrier for first-time contributors.

**Stage 5 exit criterion:** At least one peer-reviewed publication (JOSS), public reproducible benchmarks, external users opening real issues/PRs, and independent third-party projects depending on `sci-form`.

---

## Stage 5 (Mature, Production-Grade System)
**Suggested horizon:** 12+ months | **Goal:** Long-term academic and industrial-grade reliability.

### 1. Robustness against hostile inputs & edge cases (*Fuzzing*)
* Integrate continuous fuzzing (`cargo-fuzz` / OSS-Fuzz) across all parsers (SMILES, SMARTS, SMIRKS, SDF, CIF) and pathological geometric inputs (overlapping atoms at distance $0$, chains of thousands of atoms, unusual valences, extreme charges), guaranteeing zero panics and bounded memory usage.

### 2. Large-scale performance & hardware acceleration
* Optional accelerated linear algebra (`faer` in pure Rust, or BLAS/LAPACK backends such as OpenBLAS/Accelerate via feature flags) so SCF/xTB diagonalizations scale cleanly on systems with $N > 500$ basis functions.
* Continuous performance regression tests (CI benchmarks alerting on $> 5\%$ regressions) and numerical stability checks across architectures (`x86_64` and `aarch64`).

### 3. Governance, security & lifecycle (LTS)
* Automated dependency and license auditing (`cargo-audit`, `cargo-deny`), signed artifacts, and verifiable provenance (SLSA) on GitHub Releases.
* Stable/LTS branch policy (security patches and critical fixes backported without breaking the public API).
* **Bus Factor $> 1$:** establish at least 2–3 active maintainers with review and release permissions across complementary areas (chemical core, quantum methods, and Python/WASM bindings).

---

## Executive Summary: KPI Ladder

| Stage | Primary Focus | Key Milestones | Success KPIs (Gate Criteria) |
| :--- | :--- | :--- | :--- |
| **2 → 3** *(Immediate)* | Trust & ergonomics | Separate `stable`/`experimental`, close `129/129` tests, uniform API, NumPy/RDKit/ASE bridges, Python brand (`sci-form-rs`) | 0 modules with test weights in default build; synchronized PyPI wheels; published MAE/RMSE matrix |
| **3 → 4** *(Architecture)* | Modularity & competitive physics | Sub-crate workspace, analytical xTB gradients, SDF/PDB/QCSchema IO, JSON-free WASM | Conformer WASM bundle $< 500\text{ KB}$; xTB optimization competitive with `tblite`; compile times cut $> 40\%$ |
| **4 → 5** *(Adoption)* | Credibility & community | Reproducible benchmarks, JOSS paper + DOI, flagship WASM Playground, contributor guide | Paper accepted; $\ge 5$ external dependent projects; third-party PRs and issues |
| **5** *(Maturity)* | Production grade | Continuous fuzzing, optional BLAS/`faer`, LTS policy, SLSA, multiple maintainers | 0 panics in continuous fuzzing; strict SemVer without silent breaks; Bus Factor $\ge 2$ |

---

## What to Avoid Along the Way (Anti-patterns)

1. **Do not expand the quantum method matrix yet:** adding full DFT, additional post-HF methods, or new force fields before having analytical xTB gradients and the modular workspace will only multiply maintenance surface.
2. **Do not force 1:1 parity of experimental functions across all 4 targets:** requiring every experimental function to exist immediately in Rust, Python, WASM, and CLI slows iteration. Maintain strict 4-target parity **only for the stable API**.
3. **Do not compete head-on where immovable standards already exist:** trying to displace ORCA or PySCF in publication-grade ab initio calculations is an unnecessary battle; the territory `sci-form` can lead is **fast screening in Rust/Python + client-side computational chemistry in WASM without C++**.
