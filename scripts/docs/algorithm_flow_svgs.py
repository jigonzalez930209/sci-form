"""Pipeline diagrams for the algorithm pages that had none.

Each page gets one ``<page>-flow.svg``: a column of numbered stage cards joined by
animated arrows (the house style of ``generate_animated_svgs.py``), plus a
scope strip that states what the method does *not* do. The text is taken from
the page itself; keep the two in step when a page changes.

    python3 scripts/docs/algorithm_flow_svgs.py          # writes docs/public/svg/*-flow.svg
"""

from __future__ import annotations

import generate_animated_svgs as g

COLORS = ["var(--sf-accent)", "var(--sf-accent2)", "var(--sf-violet)", "var(--sf-warm)", "var(--sf-rose)"]

# page -> (title, [(stage title, [key line, caption, caption...]), ...], scope note)
FLOWS: dict[str, tuple[str, list[tuple[str, list[str]]], str]] = {
    "active-learning": ("Conformal intervals and query-by-committee acquisition", [
        ("Point model", ["μ̂(x), σ(x)", "any regressor with an", "uncertainty, e.g. Random Forest", "predict_with_variance"]),
        ("Calibrate", ["q = quantile |y − μ̂|", "held-out calibration residuals", "finite-sample coverage", "under exchangeability"]),
        ("Interval", ["Ĉ(x) = [μ̂ − q, μ̂ + q]", "coverage ≥ 1 − α", "not an ensemble std"]),
        ("Acquire", ["committee disagreement", "rank unlabelled candidates", "query the most uncertain"]),
    ], "Model-agnostic wrapper: the interval is only as good as the exchangeability of calibration and new data."),
    "canonical-smiles": ("Canonical SMILES: one deterministic string per molecular graph", [
        ("Initial rank", ["Z, degree, Σ bond order", "H count, charge,", "aromaticity"]),
        ("Refine", ["hash(rank, neighbour ranks + bond orders)", "until the partition is stable", "(separates O=O–O ends)"]),
        ("Break ties", ["individualise each tied atom", "re-refine, keep the", "smallest signature"]),
        ("Write", ["DFS from rank 0", "bracket atoms keep [OH], [nH]", "explicit H count"]),
    ], "Used to deduplicate reaction-network species and to compare molecules parsed in different atom orders."),
    "cif-io": ("CIF round trip: parse-cif → JSON structure → write-cif", [
        ("Read", ["_cell_length_a/b/c", "angles default to 90°", "5.640(1) → 5.640", "path - reads stdin"]),
        ("Validate", ["lengths > 0, angles in (0°,180°)", "positive cell volume", "unique, non-empty labels", "symbol agrees with Z"]),
        ("Normalise", ["Cartesian → fractional", "fractions wrapped to [0, 1)", "≥ 1 atom site"]),
        ("Write", ["JSON → CIF", "parse-cif … | write-cif -", "round-trips"]),
    ], "No symmetry expansion beyond the listed sites; occupancies must be finite."),
    "configuration-interaction": ("CISD excited states on a closed-shell RHF/STO-3G reference", [
        ("RHF reference", ["STO-3G, closed shell", "even electron count", "non-converged → error"]),
        ("MO integrals", ["(μν|λσ) → (pq|rs)", "AO → MO transform"]),
        ("Determinants", ["reference + singles", "+ doubles for the", "selected spin coupling"]),
        ("CI matrix", ["Slater rules", "diagonalise H_CI"]),
        ("States", ["E_corr = E_CI,0 − E_RHF", "higher roots = excited", "+ oscillator strengths"]),
    ], "Odd electron counts are rejected: use UHF/ROHF. Minimal basis, so energies are qualitative."),
    "conformer-ensembles": ("embed_diverse: several embeddings, one representative per RMSD cluster", [
        ("Embed", ["seeds base … base+n−1", "n = attempts, not outputs", "reproducible"]),
        ("RMSD matrix", ["Kabsch RMSD", "every successful pair"]),
        ("Butina", ["neighbours: RMSD ≤ cutoff", "pick the densest centroid", "remove its cluster, repeat"]),
        ("Return", ["one conformer per cluster", "all failed → error records", "(CLI exit code 1)"]),
    ], "A cheap answer to “which conformers exist?”, not a force-field conformer search."),
    "descriptors": ("Graph-only descriptors: Gasteiger charges, TPSA, ECFP + Tanimoto", [
        ("Gasteiger", ["χ(q) = a + b q + c q²", "charge flows to the more", "electronegative atom,", "damping halves each step"]),
        ("Converge", ["max transfer < 1e-10", "or 100 iterations", "ethanol O ≈ −0.397 e"]),
        ("TPSA", ["Σ Ertl fragment terms", "N, O, P, S + their H"]),
        ("ECFP", ["hashed circular environments", "Tanimoto = |A∩B| / |A∪B|"]),
    ], "No 3D geometry needed: every value is a deterministic function of the molecular graph."),
    "empirical-pka": ("Empirical pKa: rule-based screen for acidic and basic sites", [
        ("Graph", ["SMILES → atoms, bonds", "Gasteiger charge q"]),
        ("Match rules", ["each atom vs acidic rules", "and vs basic rules", "N⁺R₄ / nitro N: not acids"]),
        ("Estimate", ["e.g. COOH: 4.5 − 2.0 q", "clamped to a plausible window"]),
        ("Rank", ["sites by estimate", "confidence = rule weight", "(not an error bar)"]),
    ], "A fast 2D screen; it does not replace the thermodynamic cycle in redox-pka."),
    "enhanced-sampling": ("Well-tempered metadynamics on a collective variable", [
        ("Potential", ["any Potential trait", "e.g. UFF molecule"]),
        ("CV", ["s(x): distance, angle, torsion…"]),
        ("Deposit bias", ["Gaussians along s", "h = h₀ exp(−V_b/RΔT)", "ΔT = (γ−1)T"]),
        ("Langevin MD", ["F = −∇(U + V)", "thermostat at T"]),
        ("Free energy", ["F(s) ≈ −γ/(γ−1) · V_b(s)", "or OPES / reweighting"]),
    ], "Also: OPES-style kernel bias, histogram reweighting and temperature replica exchange."),
    "epr": ("EPR: isotropic Fermi-contact hyperfine coupling from UHF", [
        ("UHF", ["P^α, P^β", "light elements, single reference"]),
        ("Spin density", ["ρ_s = Σ (P^α − P^β) φ_μ φ_ν", "evaluated at each nucleus"]),
        ("Scale", ["A_iso ∝ g_N ρ_s(R_A)", "proton reference", "1420.405751 MHz"]),
        ("Report", ["A_iso per nucleus (MHz)", "H atom: 1420.4 MHz check"]),
    ], "No g-tensor, anisotropic tensor or relativistic corrections yet."),
    "fluorescence": ("Fluorescence: vertical emission from EHT sTDA singlets", [
        ("Singlets", ["EHT occupied → virtual", "ordered by energy", "dark states included"]),
        ("Emitter", ["S₁ if f ≥ 10⁻³ (Kasha)", "else lowest bright state", "all dark → error"]),
        ("Lineshape", ["I(E) ∝ n² E³ |μ|² g(E − E_em)", "own emission envelope"]),
        ("Rate", ["Einstein A coefficient", "radiative rate k_r"]),
    ], "No S₁ geometry optimisation and no quantum yield."),
    "framework-optimization": ("optimize-framework: UFF geometry relaxation", [
        ("UFF", ["energy + forces from SMILES", "kcal/mol → eV, eV/Å"]),
        ("Direction", ["BFGS p = −H⁻¹g", "H₀ = I, reset if uphill", "or steepest descent"]),
        ("Step", ["Armijo backtracking", "capped at max_step", "fixed atoms zeroed"]),
        ("Converge", ["max |F| < force_tol", "energy stall counts only", "if forces also pass"]),
    ], "Shares the optimiser engine with other relaxations; the force field is UFF only."),
    "free-energy": ("Alchemical free energies: the estimator layer", [
        ("λ windows", ["end states + intermediates", "(caller runs the MD)"]),
        ("Reduced u", ["u_k(x) at every state", "for every sample"]),
        ("FEP", ["ΔF = −ln⟨exp(−Δu)⟩", "one-sided"]),
        ("BAR / MBAR", ["self-consistent ΔF", "all states at once"]),
        ("Diagnose", ["overlap matrix", "uncertainty, kcal/mol at T"]),
    ], "Implements the estimator step only; λ-window generation and soft-core MD are pending."),
    "gcmc": ("Grand-canonical Monte Carlo adsorption in a rigid framework", [
        ("Framework", ["rigid periodic cell", "LJ sites + optional charges"]),
        ("Moves", ["insert / delete / translate", "rotate (multi-site guests)"]),
        ("Energy", ["LJ + tail corrections", "Ewald electrostatics"]),
        ("Accept", ["P(N) ∝ zᴺ/N! · exp(−βU)", "f = φp (Peng–Robinson)"]),
        ("Isotherm", ["⟨N⟩ at each pressure", "loading per cell"]),
    ], "Rigid framework only: flexibility and bonded MM terms are follow-ups."),
    "getaway": ("GETAWAY: molecular influence matrix + topology", [
        ("Centre", ["X = coordinates − centroid", "n × 3"]),
        ("Influence", ["H = X (XᵀX)⁺ Xᵀ", "pseudo-inverse keeps planar", "and linear molecules finite"]),
        ("Leverages", ["h_ii, h_max, h_mean", "I_H = −Σ p ln p"]),
        ("Autocorrelate", ["HAT_k = Σ √(h_ii h_jj)", "pairs at topological distance k"]),
    ], "Needs a 3D conformer; values depend on the geometry supplied."),
    "hapticity": ("Hapticity detection for metal–ring interactions", [
        ("Rings", ["DFS cycle detection", "over the bond list"]),
        ("Contacts", ["r < r_cov(M) + r_cov(C) + 0.8 Å", "per transition metal"]),
        ("Group", ["contiguous ring atoms", "η = group size"]),
        ("Classify", ["metallocene: one metal, two η⁵ rings", "centroid distance in Å"]),
    ], "Geometric screen from the graph and coordinates; no electronic structure."),
    "hybrid-dft": ("PBE0: PBE plus 25 % exact exchange (closed shell)", [
        ("Densities", ["P from the KS SCF", "closed shell only"]),
        ("Exact exchange", ["K from (μλ|νσ)", "E_x^HF = −¼ Σ P P (μλ|νσ)"]),
        ("XC mix", ["a E_x^HF + (1−a) E_x^PBE + E_c^PBE", "a = 0.25"]),
        ("Fock", ["F = H + J + V_xc − (a/2) K", "iterate to SCF"]),
    ], "Range-separated hybrids, unrestricted exact exchange and the ORCA/PySCF gate are pending."),
    "implicit-solvation": ("Implicit solvation: non-polar SASA + Generalized Born", [
        ("SASA", ["Shrake–Rupley", "probe 1.4 Å"]),
        ("Non-polar", ["ΔG_np = Σ σ_i A_i", "per-element ASP"]),
        ("Born radii", ["HCT/OBC analytic", "effective R_i per atom"]),
        ("GB", ["Still kernel f_ij", "ΔG_GB = −½(1/ε_in − 1/ε_out) Σ q q / f"]),
    ], "The GB term needs per-atom charges; without them only the surface term is reported."),
    "ir-peak-assignment": ("assign-peaks: wavenumbers → functional groups", [
        ("Frequencies", ["cm⁻¹ list", "< 150 cm⁻¹ skipped", "(lattice-like)"]),
        ("Candidates", ["group-frequency table", "range contains ν"]),
        ("Filter", ["required elements present", "mode atoms compatible", "(if displacements given)"]),
        ("Score", ["triangular match_quality", "1 at centre, 0 at edges", "confidence = best match"]),
    ], "A table lookup: it labels peaks, it does not predict intensities."),
    "kmc": ("Gillespie kinetic Monte Carlo for an explicit network", [
        ("Network", ["species counts", "elementary steps, rates k"]),
        ("Propensities", ["a_j = k_j Π C(n_r, ν_rj)", "a₀ = Σ a_j"]),
        ("Time step", ["τ = −ln(r₁) / a₀"]),
        ("Pick event", ["first j with Σ a ≥ r₂ a₀", "update integer counts"]),
        ("Trajectory", ["counts vs time", "until t_max or a₀ = 0"]),
    ], "Samples the master equation stochastically; surface kMC is pending."),
    "metal-topology": ("compute_topology: transition-metal coordination geometry", [
        ("Metals", ["find transition-metal atoms"]),
        ("Ligands", ["r ≤ 1.3 (r_M + r_L) + 0.25 Å", "hydrogen excluded"]),
        ("Directions", ["unit vectors M → L"]),
        ("Classify", ["best match: linear, trigonal, tetrahedral, square planar, TBP, octahedral + CN"]),
    ], "Geometric screen: no oxidation states, bond orders or full molecular graph."),
    "microkinetic-networks": ("Microkinetic networks: mass-action ODEs from HTST rates", [
        ("Network", ["species + steps", "stoichiometry (index, ν)", "inline JSON or file"]),
        ("Rates", ["k_f, k_r from HTST", "Eyring + ΔG_rxn"]),
        ("Integrate", ["dc/dt = Σ ν (k_f Π c − k_r Π c)", "n_steps frames, seconds"]),
        ("Analyse", ["steady state", "diagnostics, phase portrait"]),
    ], "Deterministic, well-mixed populations; use kMC when counts are small."),
    "mlip": ("MLIP contract: a user-supplied universal potential", [
        ("Manifest", ["elements, cutoff", "licence, units"]),
        ("Validate input", ["finite 3N geometry", "Z in 1..=118", "element coverage"]),
        ("Backend", ["callback or mlip-onnx", "user's own checkpoint"]),
        ("Validate output", ["finite energy", "N finite forces", "else error"]),
    ], "No weights are bundled; ANI-2x is the separate trained engine (see ML potentials)."),
    "molecular-dynamics": ("Exploratory MD: velocity Verlet on UFF", [
        ("Start", ["frame 0 = input geometry", "initial kinetic energy"]),
        ("Forces", ["a = −∇U_UFF / m"]),
        ("Verlet", ["x += v Δt + ½ a Δt²", "v += ½ (a + a′) Δt"]),
        ("Ensemble", ["NVE or Berendsen NVT"]),
        ("Trajectory", ["n_steps + 1 frames", "t = 0 … n_steps·Δt"]),
    ], "For short sanity trajectories and demos, not production thermodynamic sampling."),
    "mp2": ("Closed-shell MP2 on RHF/STO-3G orbitals", [
        ("RHF", ["C, ε from STO-3G"]),
        ("Quarter transforms", ["(μν|λσ) → (ia|jb)", "one index at a time", "memory O(N² N_occ N_vir)"]),
        ("Pair energies", ["[2(ia|jb) − (ib|ja)] (ia|jb)", "/ (ε_i + ε_j − ε_a − ε_b)"]),
        ("Total", ["E = E_RHF + E_MP2"]),
    ], "Conventional four-index MP2: RI, local PNO and the PySCF benchmark are pending."),
    "neb-paths": ("Reaction-path primitives: interpolate, relax with springs", [
        ("Endpoints", ["reactant, product", "fixed"]),
        ("Interpolate", ["n_images linear points"]),
        ("Relax", ["Δx = h(−∇E + k(x₊ − 2x + x₋))", "displacement clamped"]),
        ("Profile", ["E along the path", "uff … gfn2, hf3c"]),
    ], "Not a climbing-image NEB: no tangent projection, no transition state; do not report barriers."),
    "nmr-all": ("All-nucleus NMR: isotope registry + GIAO driver", [
        ("Registry", ["85 NMR-active isotopes", "active_isotopes(z)"]),
        ("Elements", ["active_elements()", "sorted, deduplicated"]),
        ("Coverage", ["can GIAO evaluate", "every element present?"]),
        ("Compute", ["shieldings per nucleus", "unsupported → reported"]),
    ], "Quantitative all-element GIAO still depends on basis and ECP coverage."),
    "open-shell-hf": ("Open-shell Hartree–Fock: UHF and ROHF", [
        ("UHF", ["separate α, β orbitals", "F^α, F^β SCF"]),
        ("Energy", ["½ Tr[P(H⁰+F^α) + P^β F^β]", "reported densities"]),
        ("Spin", ["⟨S²⟩ vs S(S+1)", "CH₃: 0.7586 (+0.0086)"]),
        ("ROHF", ["project to shared orbitals", "average Fock", "⟨S²⟩ = 0.75 exactly"]),
    ], "Energies in Hartree, HOMO–LUMO gap in eV."),
    "periodic-molecules": ("Space groups and periodic molecular graphs", [
        ("Catalogue", ["230 ITC space groups", "lookup by number or symbol"]),
        ("Symmetry", ["equivalent positions", "from generators"]),
        ("Cell", ["fractional coordinates", "lattice vectors"]),
        ("Bonds", ["minimum-image distances", "bonds across cell edges"]),
    ], "Unknown symbols return null; non-integer group numbers are input errors."),
    "property-ensemble": ("ensemble: transparent proxy models for drug-like properties", [
        ("Descriptors", ["2D graph features", "deterministic"]),
        ("Models", ["three LogP proxies, ESOL-like solubility, basic pKa (needs N), BBB"]),
        ("Combine", ["ensemble value", "confidence from LogP", "agreement + size"]),
        ("Report", ["per-property proxies", "JSON"]),
    ], "Not a trained GNN; pKa and BBB are group heuristics, the confidence is not calibrated."),
    "qmmm": ("QM/MM with mechanical embedding", [
        ("Partition", ["QM atoms", "MM point charges"]),
        ("QM in vacuum", ["SCF energy", "Mulliken charges"]),
        ("Couple", ["Coulomb: QM charges", "× MM charges"]),
        ("Total", ["E_QM + E_QM–MM + E_MM–MM"]),
    ], "Mechanical, not electrostatic, embedding: no link atoms, bonded MM or polarisation yet."),
    "quantum-validation-roadmap": ("Quantum methods validation: from implementation to benchmark", [
        ("Methods", ["PM3, GFN0/1/2", "HF-3c"]),
        ("References", ["literature data", "external codes (PySCF…)"]),
        ("Compare", ["energies, gradients", "heats of formation"]),
        ("Gate", ["tolerances in tests", "regressions block release"]),
    ], "GFN1/GFN2 are layered on GFN0, not independent literature parameterisations."),
    "raman": ("Raman activities for UFF normal modes", [
        ("Modes", ["UFF Hessian", "normal modes Q_k"]),
        ("Polarisability", ["HF/STO-3G uncoupled", "sum-over-states α"]),
        ("Differentiate", ["∂α/∂Q_k by finite", "difference along each mode"]),
        ("Activity", ["A_k = 45 α′² + 7 β′²", "per mode, broadened"]),
    ], "A screening prototype, not a calibrated Raman cross-section."),
    "rdf-descriptors": ("RDF descriptor: smoothed pair-distance distribution", [
        ("Pairs", ["r_ij for all i < j", "N(N−1)/2"]),
        ("Weights", ["unit, mass, charge…", "Gasteiger if no charges"]),
        ("Grid", ["r_k = (k + ½) r_max / N"]),
        ("Smooth", ["Σ w_i w_j exp(−β(r_k − r_ij)²)", "/ 4π r_k²"]),
    ], "Coarse grids miss short distances: use enough grid points for O–H near 1 Å."),
    "reaction-networks": ("Rule-based reaction network discovery", [
        ("Seed", ["canonical species"]),
        ("Apply rules", ["templates, SMARTS/SMIRKS", "mapped atom changes"]),
        ("Deduplicate", ["canonical SMILES", "directed edges"]),
        ("Refine", ["GSM barriers", "on selected edges"]),
        ("Simulate", ["→ kMC configuration", "Gillespie trajectories"]),
    ], "Multi-component SMIRKS products and MBH refinement are follow-ups."),
    "redox-pka": ("pKa and redox potentials from a thermodynamic cycle", [
        ("Two states", ["caller supplies HA / A⁻", "or Ox / Red", "charge from SMILES"]),
        ("Gas phase", ["closed-shell SCF energy", "per state"]),
        ("Solvation", ["ALPB ΔG_solv"]),
        ("Cycle", ["pKa = ΔG / (RT ln 10)", "relative to a reference acid", "(acetic acid, 4.76) or E°"]),
    ], "Alpha: small validation set; absolute values carry the UHF/STO-3G error."),
    "rings-stereo": ("Rings (SSSR) and stereochemistry analysis", [
        ("SSSR", ["shortest cycle per edge", "independent minimum basis", "naphthalene: two 6-rings"]),
        ("Tetrahedral", ["CIP priorities", "from substituent trees"]),
        ("Double bonds", ["E/Z from top priorities"]),
        ("Axes and more", ["atropisomers, prochiral", "and helical motifs"]),
    ], "Topology needs no 3D coordinates; empty or malformed SMILES are errors."),
    "rism": ("3D-RISM: Ornstein–Zernike on a periodic grid", [
        ("Inputs", ["u(r) solute–solvent", "χ(k) susceptibility", "(caller-supplied)"]),
        ("Closure", ["Kovalenko–Hirata", "c from h and u"]),
        ("OZ in k-space", ["h = c / (1 − χ c)", "3D FFT"]),
        ("Iterate", ["mix until converged"]),
        ("Output", ["g(r) = h + 1", "mean interaction energy"]),
    ], "Real solvent parameters and the excess chemical potential are follow-ups."),
    "surface-area": ("Solvent-accessible surface: Shrake–Rupley", [
        ("Inflate", ["R_i = r_vdW + r_probe", "probe 1.4 Å (water)"]),
        ("Sample", ["960 points per sphere"]),
        ("Occlusion", ["point buried if inside", "any other inflated sphere"]),
        ("Area", ["A_i = 4π R_i² N_acc / N", "total Å²"]),
    ], "Probe 0 gives the van der Waals surface; negative or non-finite radii are errors."),
    "transition-state-theory": ("Harmonic transition-state theory rate", [
        ("Inputs", ["ΔG‡ ≥ 0 (eV)", "ΔG_rxn, T > 0"]),
        ("Forward", ["k_f = (k_B T / h) exp(−ΔG‡/RT)", "κ = 1"]),
        ("Equilibrium", ["K = exp(−ΔG_rxn/RT)"]),
        ("Reverse", ["k_r = k_f / K"]),
    ], "CODATA constants; the rates feed microkinetic networks and kMC."),
    "tree-models": ("Deterministic tree regressors: random forest and gradient boosting", [
        ("Bootstrap", ["⌈n f⌉ rows per tree", "seeded"]),
        ("Grow trees", ["max_depth, min_samples", "max_features (√d)"]),
        ("Forest", ["mean of n_trees", "OOB error"]),
        ("Boosting", ["F_t = F_(t−1) + η h_t", "fit to residuals"]),
    ], "For small tabular property models; deterministic for a given seed."),
    "vcd-roa": ("VCD and ROA from UFF normal modes", [
        ("Modes", ["UFF normal modes", "displacements e_ik"]),
        ("Electric", ["μ′_k = Σ q_i e_ik"]),
        ("Magnetic", ["m_k = ½ Σ q_i R_i × e_ik", "nuclear charge current"]),
        ("Signals", ["rotational strength", "R_k = Im(μ′ · m)", "VCD / ROA signs"]),
    ], "Qualitative screening: relative signs and trends, not coupled-perturbed magnetic response."),
    "webgpu-validation": ("WebGPU validation harness", [
        ("Build", ["web WASM package", "experimental-gpu"]),
        ("Run", ["ESP and EHT HOMO grids", "water, benzene"]),
        ("Compare", ["CPU vs hybrid vs GPU", "numeric tolerance + timing"]),
        ("Report", ["window.__SCI_FORM_", "WEBGPU_REPORT__", "→ Playwright"]),
    ], "Without a WebGPU adapter the CPU reference runs and GPU comparisons report skip."),
    "whim": ("WHIM descriptors: weighted covariance of the conformer", [
        ("Weights", ["unit, mass, vdW volume, electronegativity, polarisability"]),
        ("Centre", ["r̄ = Σ w r / Σ w"]),
        ("Covariance", ["C_ab weighted", "λ₁ ≥ λ₂ ≥ λ₃"]),
        ("Descriptors", ["ν = λ / Σλ", "γ, η from 3rd, 4th moments"]),
    ], "Invariant to translation and rotation; depends on the 3D conformer supplied."),
    "xps": ("XPS core-level binding energies (Koopmans)", [
        ("UHF", ["STO-3G orbitals", "and energies"]),
        ("Core orbital", ["occupied s orbital with the", "largest weight on the atom"]),
        ("Koopmans", ["E_b ≈ −ε_c", "Hartree → eV"]),
        ("Report", ["E_b per atom"]),
    ], "No ΔSCF core hole, relaxation or XANES."),
}


WIDTH = 720


def wrap(value: str, size: float, max_px: float) -> list[str]:
    """Greedy word wrap with an average glyph width of 0.56 em (sans-serif)."""
    limit = max(8, int(max_px / (0.53 * size)))
    lines: list[str] = []
    cur = ""
    for word in value.split():
        if cur and len(cur) + 1 + len(word) > limit:
            lines.append(cur)
            cur = word
        else:
            cur = f"{cur} {word}" if cur else word
    if cur:
        lines.append(cur)
    return lines


CONTINUES = {"a", "an", "the", "of", "to", "with", "from", "under", "by", "and", "or", "in", "on",
             "for", "per", "at", "is", "are", "into", "than", "via", "as", "keep", "more"}


def sentences(fragments: list[str]) -> list[str]:
    """Rejoin caption fragments that were hand-wrapped mid-phrase.

    A fragment continues the previous one when that one ends in a comma, an
    operator or a function word, or when it opens with "(" or an operator;
    anything else starts a new caption line.
    """
    out: list[str] = []
    for frag in fragments:
        frag = frag.strip()
        prev = out[-1] if out else ""
        last = prev.split()[-1].lower() if prev else ""
        if prev and (prev.endswith((",", "+", "−", "=", "→", "(", "/")) or last in CONTINUES
                     or frag.startswith(("(", "+", "−", "→", "=", "× ", "/ ", "and ", "or "))):
            out[-1] = f"{prev} {frag}"
        else:
            out.append(frag)
    return out


def down_arrow(x: float, y1: float, y2: float, color: str) -> str:
    """A clearly visible downward arrow with a moving particle."""
    d = f"M{x},{y1} L{x},{y2 - 7}"
    head = f'<path d="M{x - 6},{y2 - 8} L{x + 6},{y2 - 8} L{x},{y2} Z" fill="{color}"/>'
    return g.path(d, stroke=color, sw=2.4, cls="sf-flow") + head + g.particle(d, fill=color, r=3)


def render_flow(slug: str, title: str, stages: list, note: str) -> None:
    """Vertical pipeline: one full-width card per stage, arrows pointing down.

    Each stage is (name, [key line, caption fragment, ...]); the caption
    fragments are joined into one sentence and wrapped to the card width.
    """
    g.begin(slug)
    x0, pad = 20, 18
    cw = WIDTH - 2 * x0
    name_w = 200                       # left column: badge + stage name
    body_x = x0 + name_w
    body_w = cw - name_w - pad
    b: list[str] = []
    y = 16
    for line in wrap(title, 19, cw):
        y += 26
        b.append(g.text(WIDTH / 2, y, line, size=19, weight=700))
    y += 20
    for i, (name, lines) in enumerate(stages):
        color = COLORS[i % len(COLORS)]
        joined = sentences(lines)          # a fragment may continue the key line
        key = wrap(joined[0], 16, body_w - 24)
        cap = [ln for s in joined[1:] for ln in wrap(s, 15, body_w)]
        nm = wrap(name, 16 * 1.15, name_w - 62)      # bold glyphs run wider
        h = max(16 + 14 + 22 * len(key) + 22 * len(cap) + 12, 22 + 21 * len(nm) + 12, 66)
        b.append(g.rect(x0, y, cw, h, rx=14, sw=1.3))
        b.append(g.rect(x0 + 1.5, y + 1.5, 5, h - 3, rx=2.5, fill=color, stroke="none"))
        b.append(g.circle(x0 + 34, y + 32, 15, fill=color))
        b.append(g.text(x0 + 34, y + 37.5, str(i + 1), size=15, fill="#fff", weight=700))
        for k, ln in enumerate(nm):
            b.append(g.text(x0 + 58, y + 38 + 21 * k, ln, size=16, weight=700, anchor="start"))
        ky = y + 14
        b.append(g.rect(body_x, ky, body_w, 10 + 22 * len(key), rx=7, fill="var(--sf-soft)", stroke=color, sw=0.9))
        for k, ln in enumerate(key):
            b.append(g.text(body_x + 12, ky + 21 + 22 * k, ln, size=16, fill=color, weight=700, anchor="start"))
        ky += 14 + 22 * len(key)
        for k, ln in enumerate(cap):
            b.append(g.text(body_x + 2, ky + 18 + 22 * k, ln, size=15, fill="var(--sf-muted)", weight=500, anchor="start"))
        y += h
        if i < len(stages) - 1:
            b.append(down_arrow(x0 + 34, y + 3, y + 31, color))
            y += 34
    if note:
        nl = wrap(note, 14.5, cw - 32)
        y += 14
        nh = 18 + 21 * len(nl)
        b.append(g.rect(x0, y, cw, nh, rx=10, fill="var(--sf-card2)", stroke="var(--sf-line)", sw=0.8))
        for k, ln in enumerate(nl):
            b.append(g.text(WIDTH / 2, y + 25 + 21 * k, ln, size=14.5, fill="var(--sf-muted)", weight=550))
        y += nh
    label = f"{title}. " + " → ".join(f"{name}: {lines[0]}" for name, lines in stages) + (f". {note}" if note else "")
    g.write(slug, WIDTH, int(y + 16), "".join(b), label=label)


def diagram_flow(page: str) -> None:
    title, stages, note = FLOWS[page]
    render_flow(f"{page}-flow", title, stages, note)


def main() -> None:
    from section_flows import SECTION_FLOWS

    for page in FLOWS:
        diagram_flow(page)
    for slug, (title, stages, note) in SECTION_FLOWS.items():
        render_flow(slug, title, stages, note)


if __name__ == "__main__":
    main()
