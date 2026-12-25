---
layout: home

hero:
  name: sci-form
  text: Computational Chemistry in Rust
  tagline: Conformer generation, EHT, PM3, GFN-xTB, UV-Vis sTDA, IR, NMR, ML properties, force fields — Rust, Python, TypeScript, CLI (v3.5.0)
  image:
    src: /logo.svg
    alt: sci-form
  actions:
    - theme: brand
      text: Get Started
      link: /guide/getting-started
    - theme: alt
      text: Algorithm Deep Dive
      link: /algorithm/overview
    - theme: alt
      text: View on GitHub
      link: https://github.com/jigonzalez930209/sci-form

features:
  - icon: ⚡
    title: High Performance
    details: "60+ conformers/second, parallel batch via rayon, zero C++ dependencies. ~2 MB binary."
  - icon: 🎯
    title: RDKit-Quality Accuracy
    details: "0.064 Å avg RMSD vs RDKit. 846 CSD torsion patterns. 100% stereo validation."
  - icon: 🔬
    title: Four QM Methods
    details: "HF-3c Engine, EHT (all elements), PM3 (NDDO SCF, thermochemistry), GFN-xTB (25 elements, ultra-fast)."
  - icon: 🌈
    title: Spectroscopy (Track D)
    details: "UV-Vis sTDA with oscillator strengths (Gaussian/Lorentzian broadening), IR via numerical Hessian (3N modes, ZPVE, km/mol intensities), ¹H/¹³C NMR with substituent additivity + Karplus ³J-couplings."
  - icon: ⚛️
    title: Extended Hückel Theory
    details: "Wolfsberg-Helmholtz Hamiltonian, Löwdin orthogonalization, HOMO/LUMO gaps, population analysis, dipole moments."
  - icon: 🌊
    title: Electrostatic Potential & DOS
    details: "Coulomb ESP grids (red/white/blue mapping), total/per-atom DOS with Gaussian smearing, volumetric orbital grids, Marching Cubes isosurfaces."
  - icon: 🧬
    title: ML Potentials & Descriptors
    details: "ANI-2x with TorchANI's trained weights (Devereux et al. 2020), matched to TorchANI. Plus 17 descriptors, LogP, solubility, Lipinski Ro5."
  - icon: 🧲
    title: Force Fields
    details: "UFF (50+ elements + TM) and complete MMFF94 (stretch-bend, out-of-plane, buffered 14-7 vdW, electrostatics), validated against RDKit."
  - icon: 📐
    title: Molecular Alignment
    details: "Kabsch SVD and quaternion-based Coutsias 2004. RMSD after optimal superposition."
  - icon: 🏗️
    title: Materials Assembly
    details: "Periodic unit cells, SBU topology, MOF-type framework generation with multi-node RCSR nets and one linker per inequivalent edge (afw, xah, tfy)."
  - icon: 🌐
    title: Multi-Platform Bindings
    details: "Native Rust, PyO3 (Python), WASM (TypeScript/JS, browser/Node.js/Deno/Bun), and CLI."
  - icon: 📖
    title: Documented Algorithms
    details: "Complete theoretical foundations with mathematical derivations, animated light/dark diagrams, and step-by-step pipeline explanations for every module."
  - icon: ✅
    title: Auditable Validation
    details: "129 recorded rows, 122 passing gates, 0 failures. Every method lists its reference, measured deviation, confidence region and limitations."
---
