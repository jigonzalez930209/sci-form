# NMR Spectroscopy — Additivity Rules, HOSE Codes & Karplus Equation

sci-form predicts representative NMR chemical shifts from the molecular graph: ¹H and ¹³C with published substituent additivity rules, eight heteronuclei from measured parent compounds, metals from measured complexes, the rest with a relative estimate. It also estimates vicinal J-coupling constants via the Karplus equation for the ¹H path.

The most accurate nuclei are ¹H and ¹³C. ¹⁹F, ³¹P, ¹⁵N, ¹⁷O, ³³S, ¹¹B, ²⁹Si and ⁷⁷Se have their own [substituent tables](#heteronuclei). Metals and other elements use [measured parent complexes](#metals-and-other-elements) when the coordination shell matches one, and a relative value for screening when it does not.

> The reference, measured deviation, confidence region and limitations for this
> method are recorded in [Scientific validation](/validation/scientific-validation).
>
> **Coverage note.** The registry lists many NMR-active nuclides, but only ¹H
> and ¹³C have HOSE tables and the GIAO route is still restricted to
> closed-shell singlets with STO-3G. Quantitative shielding for every active
> isotope is a v2.x candidate in the [v2.x roadmap](/v2-roadmap).

sci-form also has a GIAO-style route that runs the crate's RHF SCF and evaluates isotropic shieldings for a requested nucleus. It is an **empirical estimator built on the SCF density**, not a GIAO calculation: it has no magnetic-field integrals and no coupled response. It is restricted to closed-shell singlets and by default rejects elements that only have the hydrogen-like fallback basis in STO-3G.

## Pipeline

<SvgDiagram src="/svg/nmr-pipeline.svg" alt="Ethanol 1H NMR from sci-form: substituent positions, shifts, couplings and the triplet/quintet/triplet spectrum." />

## Theory

### HOSE Codes — Chemical Environment Fingerprint

A **HOSE code** encodes the spherical chemical environment around each atom by performing a breadth-first traversal of the molecular graph out to radius $R$ (default 4 bonds for shift prediction; the Python `compute_hose_codes` helper defaults to 2):

1. Start at the central atom (sphere 0).
2. At each sphere $r = 1, 2, \ldots, R$, collect the unique `bond symbol + element symbol` entries of the frontier and sort them lexicographically.
3. Join the entries inside a sphere with `,` and separate spheres with `/`.

Bond symbols are empty for single, `=` for double, `#` for triple and `*` for
aromatic. Sphere 0 is the central element symbol.

Measured examples:

```text
Ethanol CCO, R=2:
  central carbon (atom 1): "C/C,H,O/H"
  oxygen (atom 2):         "O/C,H/C,H"

Acetone CC(=O)C, R=2:
  carbonyl carbon (atom 1): "C/=O,C/H"
```

The environment string is a compact fingerprint of the graph, not a full
Weisfeiler–Lehman or NMRShiftDB2 HOSE implementation: it records the unique
frontier symbols per sphere, not branch connectivity counts.

`max_radius` must be an integer in `1..=100`; empty or malformed SMILES are
rejected. Python raises `ValueError` and WASM returns `{"error": ...}` for zero,
negative, fractional, non-finite or oversized radii.

The built-in tables cover common organic environments. For larger coverage, `nmr::HoseDatabase` loads an external JSON/CSV/TSV export from NMRShiftDB2 or SDBS and `predict_chemical_shifts_with_hose_database` replaces the values of any nucleus on a longest-prefix match. The database data is not bundled; see [Use your own spectra](#use-your-own-spectra).

`HoseDatabase::from_json` accepts an array of `{hose, element, shift_ppm, count}`
records or an object with an `entries` array. `from_csv` accepts comma- or
tab-separated `hose,element,shift_ppm[,count]`, with `#` comments and an
optional header.
Both loaders reject empty HOSE codes, elements outside `1..=118`, non-finite
shifts, short data rows and unparseable counts. A hand-built database can call
`validate()`; `lookup` ignores malformed records pushed directly. An empty
database keeps the built-in shifts and adds a note.

### Per-nucleus lookup

`predict_nmr_shifts_for_nucleus` accepts any label from
`NmrNucleus::supported_labels`, case-insensitively and in either mass-number
order (`13C`, `C13`), plus element names (`carbon`) and aliases (`proton`).
The lookup filters atoms by atomic number, so a valid nucleus with no matching
atom returns an empty list rather than an error. Empty or malformed SMILES and
unknown nucleus labels are errors (`ValueError` in Python, `{"error": ...}` in
WASM). Isotope abundances are not modeled: `2H`, `13C`, `35Cl` and the other
isotope labels report shifts for every atom of that element. Isotopes of one
element get the same shift in ppm (real isotope effects are below 1 ppm).

### Chemical Shift Prediction

¹H and ¹³C shifts are sums of a base value for the type of atom and one increment per
substituent:

$$
\delta = \delta_0(\text{type}) + \sum_{s} Z_s(\text{position})
$$

| Atom | Base (ppm) | Increments by |
|---|---|---|
| sp³ carbon | −2.3 (methane) | position α, β, γ, δ, plus steric corrections |
| alkene carbon | 123.3 (ethylene) | C-1 or C-2 |
| aromatic carbon | 128.5 (benzene) | ipso, ortho, meta, para |
| CH₃, CH₂, CH | by degree of substitution | α and β substituents |
| alkene hydrogen | 5.25 (ethylene) | gem, cis, trans |
| aromatic hydrogen | 7.27 (benzene) | ortho, meta, para |

Carbonyl, nitrile, imine, isocyanate, allene and similar carbons, and O–H, N–H, S–H and
aldehyde hydrogens, have a typical value for each class. The tables are those of Pretsch,
Bühlmann and Badertscher, *Structure Determination of Organic Compounds*, 4th ed. (2009),
[doi:10.1007/978-3-540-93810-1](https://doi.org/10.1007/978-3-540-93810-1).

Against the CDCl₃ shifts of common solvents and reagents in Fulmer *et al.*,
[Organometallics 2010, 29, 2176](https://doi.org/10.1021/om100106e), the mean error is
1.28 ppm for ¹³C (66 signals) and 0.07 ppm for ¹H (57 signals); the test is
`crates/spectroscopy/tests/nmr_experimental_shifts.rs`. O–H and N–H shifts depend on
concentration and are not part of that comparison.

#### Heteronuclei

These shifts start from measured values of parent compounds and add increments for the
substituents. The table gives the mean and largest deviation over the compounds of
`crates/spectroscopy/tests/nmr_heteronuclei.rs`.

| Nucleus | Reference (0 ppm) | Source of the values | Signals | Mean error | Largest |
|---|---|---|---|---|---|
| ¹⁹F | CFCl₃ | Pretsch *et al.* 2009 | 44 | 1.3 | 13 |
| ³¹P | H₃PO₄ | Pretsch *et al.* 2009 | 57 | 1.0 | 7 |
| ¹⁵N | liquid NH₃ | de Oliveira *et al.*, Arkivoc 2020 ii; Bruker Almanac | 31 | 4.4 | 26 |
| ¹⁷O | water | Bernhardt *et al.*, [ChemCatChem 2018, 10, 1547](https://pmc.ncbi.nlm.nih.gov/articles/PMC5915748/) | 61 | 4.1 | 33 |
| ³³S | (NH₄)₂SO₄ | Gerothanassis and Krivdin, Molecules 2024, 29, 3301 | 25 | 0.8 | 7 |
| ¹¹B | BF₃·OEt₂ | T. Cole, SDSU table | 16 | 0.7 | 3 |
| ²⁹Si | TMS | Uhlig and Marsmann, Gelest | 41 | 1.9 | 10 |
| ⁷⁷Se | Me₂Se | few open values | – | not measured | – |

Most of those compounds are also the parents of the rules, so the errors tell how well the rules
reproduce the tables. Expect larger errors for groups that are not in them; the `confidence` of an
interpolated class is below 0.5. The next section measures that. Double bonds drawn as cis or trans
in the SMILES get the shift of that isomer.

Part of the class values are standard textbook figures that were not traced to an open source one by
one. ⁷⁷Se has no independent check: no open set of assigned ⁷⁷Se spectra was found.

#### Error on unseen compounds

The rules were compared with the measured spectra of nmrshiftdb2 (76 853 spectra). A hash of
the InChI key splits the compounds in two halves. Half A was used to find wrong or missing classes;
half B was only read once the rules were final. The figures below are for half B.

| Nucleus | Signals | Mean error (ppm) | Median | 90 % below | Mean with a database from half A |
|---|---|---|---|---|---|
| ¹H | 65 265 | 0.46 | 0.22 | 1.10 | 0.31 |
| ¹³C | 240 081 | 4.43 | 2.74 | 10.2 | 2.88 |
| ¹⁹F | 2 834 | 9.7 | 4.4 | 15.5 | 7.5 |
| ³¹P | 6 427 | 19.8 | 8.6 | 42 | 16.2 |
| ¹¹B | 160 | 6.4 | 2.9 | 17.7 | 6.3 |
| ²⁹Si | 26 | 6.9 | 4.2 | 18.3 | 5.6 |
| ¹⁷O | 57 | 20.6 | 13.2 | 51 | 14.2 |
| ¹⁹⁵Pt | 39 | 152 | 149 | 282 | 79 |
| ⁷³Ge | 9 | 9.7 | 10.4 | 11.1 | 1.2 |

¹⁵N (10 signals, on mixed reference scales) and ³³S (6 signals) are too few to judge. The set has
errors of its own, such as swapped assignments, which count as errors of the rules here. O–H and N–H
protons are 1.4 to 2.8 ppm off on average, because most spectra do not state the solvent. Every ⁷³Ge
signal is an aryltrimethylgermane, so that figure says little about other germanium compounds.

To repeat it, download the nmrshiftdb2 SD file and run
`scripts/validation/nmrshiftdb_to_tsv.py` and the `nmr_holdout` example of `sci-form-spectroscopy`.

#### Metals and other elements

A coordination shell with a measured parent (environment `measured_parent`) takes its shift:
halide, aqua, amine, alkoxide, carbonyl, cyanide, oxo and alkyl complexes of Ti, V, Cr, Mn, Fe, Co,
Ni, Zn, Zr, Nb, Mo, Ru, Rh, Pd, Cd, Sn, W, Re, Pt and Hg, plus aryl and alkyl chlorides for ³⁵Cl. A
mixed shell (`mean_of_parents`) takes the mean of its homoleptic parents. The values come from the
review of [Xue and Cook](https://par.nsf.gov/servlets/purl/10339832) and the other sources listed in
`crates/spectroscopy/src/nmr/parents.rs`.

Only ¹⁹⁵Pt and ⁷³Ge could be checked on unseen compounds; ¹⁹⁵Pt went from 717 to 130 ppm on half A.
Everything else, including covalent Br and I (whose lines are too broad to observe in solution),
keeps a relative value whose environment starts with `relative_`.

#### Solvent, pH and geometry

`predict_nmr_shifts_with_conditions` takes three conditions the graph does not hold:

- **Solvent** (`chloroform`, `dmso`, `water`) moves O–H, N–H and S–H protons. Protons on carbon and
  ¹³C hardly depend on it: no solvent shift was visible in the spectra above, so none is applied.
- **pH** averages each shift over the protonated and ionised forms with the Henderson–Hasselbalch
  equation. The pKa is that of the class (carboxylic acid 4.8, alkylamine 10.6, pyridine 5.2, …), good
  to about one unit; pass a measured one when the pH is near it.
- **Positions** add ring currents through space (point dipole, 27.6 ppm·Å³) and ±0.24 ppm for axial
  and equatorial protons of six-membered rings.

Geometry helps where the shape is known. On half B, in molecules whose embedded conformers agree, the
error of the protons beside an aromatic ring falls from 0.41 to 0.36 ppm (314 protons) and that of
axial protons from 0.57 to 0.46 (23). In flexible molecules three embedded conformers that place a
proton over a ring raise it from 0.35 to 0.44 ppm (125): average over the populated conformers, or
leave the positions out. The `nmr_geometry` example repeats this.

```rust
use sci_form::nmr::{NmrSolvent, ShiftConditions};
use sci_form::predict_nmr_shifts_with_conditions;

let glycine = "NCC(=O)O";
let conditions = ShiftConditions { ph: Some(7.4), ..Default::default() };
let shifts = predict_nmr_shifts_with_conditions(glycine, &conditions).unwrap();
println!("{}", shifts.notes.last().unwrap()); // pKa and share of each form

let dmso = ShiftConditions { solvent: NmrSolvent::Dmso, ..Default::default() };
predict_nmr_shifts_with_conditions("CCO", &dmso).unwrap();
```

#### Use your own spectra

`HoseDatabase::from_assigned_shifts` builds a database from molecules with assigned shifts, and
`to_csv` saves it. Each environment gets the median of its shifts for every number of spheres up to
five. The last column of the table above is what such a database gives on compounds it has not seen.
sci-form ships none, because the data keeps its own licence (nmrshiftdb2 states a share-alike one).

```rust
use sci_form::graph::Molecule;
use sci_form::nmr::HoseDatabase;
use sci_form::predict_nmr_shifts_with_hose_database;

let ethanol = Molecule::from_smiles("CCO").unwrap();
let measured: &[(usize, f64)] = &[(0, 18.41), (1, 58.28)];
let database = HoseDatabase::from_assigned_shifts([(&ethanol, measured)]);
let shifts = predict_nmr_shifts_with_hose_database("CCO", &database).unwrap();
assert_eq!(shifts.c_shifts[1].shift_ppm, 58.28);
```

The ¹⁹F increments for fluoroalkenes and fluoroazines are printed in the book with the opposite
sign. With the printed sign vinyl fluoride would be at −146 ppm (measured −114); sci-form uses the
sign that reproduces the measured compounds.

#### Reference Ranges

| Nucleus | Environment | δ range (ppm) |
|---------|-------------|----------------|
| ¹H | sp³ C–H (methyl) | 0.8–1.0 |
| ¹H | sp³ C–H (CH₂, CH) | 1.2–2.0 |
| ¹H | sp² C–H (alkene) | 4.8–6.5 |
| ¹H | aromatic C–H | 6.5–8.5 |
| ¹H | aldehyde C–H | 9.0–10.5 |
| ¹H | O–H (alcohol) | 1.0–5.0 |
| ¹H | O–H (carboxylic acid) | 10–13 |
| ¹³C | sp³ (alkyl) | 10–40 |
| ¹³C | sp³ with O/N | 40–90 |
| ¹³C | sp² alkene/aromatic | 100–160 |
| ¹³C | carbonyl C=O (ketone) | 195–215 |
| ¹³C | carboxylic COOH | 160–185 |

### Karplus Equation — ³J(H,H) Vicinal Coupling

Vicinal (three-bond) ¹H–¹H coupling constants are predicted using the Karplus equation:

$$
{}^3J(\phi) = A \cos^2\phi - B \cos\phi + C
$$

with parameters $A = 7.76$, $B = 1.10$, $C = 1.40$ Hz (Altona–Sundaralingam, JACS 1972).

<SvgDiagram src="/svg/nmr-karplus.svg" alt="Karplus curve with values at 0, 60, 90 and 180 degrees and the 5.28 Hz free-rotation average." />

### Boltzmann ensemble averaging

When several conformers are available, `compute_ensemble_j_couplings` averages
each coupling with Boltzmann weights:

$$
w_i = \frac{e^{-(E_i-E_{\min})/k_BT}}{\sum_j e^{-(E_j-E_{\min})/k_BT}},
\qquad
J = \sum_i w_i J_i.
$$

The lowest-energy conformer dominates at low temperature; all conformers
contribute as `T` grows. The public API rejects empty ensembles, mismatched coordinate/energy lengths,
non-finite energies **and coordinates**, non-positive temperatures, and every
conformer whose flat coordinate array is not exactly `3N` for the SMILES
molecule. A short or ragged conformer previously produced plausible but wrong
couplings because missing atoms looked like the Karplus fallback.

<SvgDiagram src="/svg/nmr-boltzmann-j.svg" alt="Boltzmann-averaged J-couplings" />


### Per-molecule J-couplings (`predict_nmr_couplings`)

`predict_nmr_couplings` accepts an optional flat 3D coordinate array. `&[]`
selects the documented topology-only free-rotation mode; any non-empty array
must contain exactly one finite `[x, y, z]` triplet per atom. Empty or malformed
SMILES and mismatched/non-finite coordinates are errors (`ValueError` in
Python, `{"error": ...}` in WASM). For ethanol, topology-only gives 15 couplings
(first geminal `12.0 Hz`, first vicinal `7.0 Hz`), while the embedded geometry
gives first vicinal couplings `2.2869886806` and `10.259108667554 Hz`.

When 3D coordinates are available, the actual H–C–C–H dihedral angle $\phi$ is computed from the positions. When only topology is available, a **free-rotation average** is used:

$$
\langle {}^3J \rangle = \int_0^{2\pi} (A\cos^2\phi - B\cos\phi + C) \frac{d\phi}{2\pi} = \frac{A}{2} + C \approx 5.3 \; \text{Hz}
$$

#### Geminal ²J and Long-Range ⁴J Couplings

- **²J(H,H)**: $-10$ to $+15$ Hz depending on hybridization and substituents; sci-form uses topology-based estimates (sp³ ~$-12$ Hz, sp² ~$+3$ Hz).
- **⁴J(H,H)**: typically < 3 Hz; included for zig-zag (W-shaped) paths.

### Spectrum Generation — Pascal's Triangle Splitting

For ¹H nuclei with adjacent vicinal couplings $J_1, J_2, \ldots$, the multiplet pattern is built by iteratively convolving the peak position with first-order splittings:

$$
\text{doublet}(\delta, J) : \left\{\delta - \frac{J}{2}, \delta + \frac{J}{2}\right\} \quad \text{relative heights} \; 1:1
$$

$$
\text{triplet}(\delta, J) : \left\{\delta - J, \delta, \delta + J\right\} \quad \text{relative heights} \; 1:2:1
$$

$$
\text{quartet}(\delta, J) : \left\{\delta - \frac{3J}{2}, \delta - \frac{J}{2}, \delta + \frac{J}{2}, \delta + \frac{3J}{2}\right\} \quad \text{relative heights} \; 1:3:3:1
$$

### Lorentzian Broadening

Each multiplet line is broadened by a Lorentzian:

$$
S(\delta) = \sum_k w_k \cdot \frac{\gamma/\pi}{(\delta - \delta_k)^2 + \gamma^2}
$$

where $w_k$ are Pascal's triangle weights and $\gamma$ is the half-width (default 0.01 ppm for ¹H, 0.5 ppm for ¹³C).

## Parameters

### `predict_nmr_shifts`

| Parameter | Type | Description |
|-----------|------|-------------|
| `smiles` | `&str` | SMILES string |

In Python the same function takes the optional `solvent`, `ph`, `pka` and `coords`; in Rust and WASM
they belong to `predict_nmr_shifts_with_conditions`.

Empty/whitespace or malformed SMILES are rejected (`ValueError` in Python,
`{"error": ...}` in WASM). Every returned shift must have a finite `shift_ppm`
and a confidence in `0..1`; the atom index must belong to the input molecule.
Ethanol returns 6 ¹H shifts (`1.11` ×3, `3.57` ×2, `2.5` ppm; measured in CDCl₃:
1.25 and 3.72) and 2 ¹³C shifts (`16.9`, `55.8` ppm; measured: 18.41 and 58.28).

### `predict_nmr_couplings`

| Parameter | Type | Description |
|-----------|------|-------------|
| `smiles` | `&str` | SMILES string |
| `positions` | `&[[f64;3]]` | 3D coordinates (Å); pass `&[]` for topological estimate |

### `compute_nmr_spectrum`

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `smiles` | `&str` | — | SMILES string |
| `nucleus` | `&str` | — | Any supported nucleus alias such as `"1H"`, `"13C"`, `"35Cl"`, `"79Br"`, or `"195Pt"` |
| `gamma` | `f64` | `0.01` | Lorentzian HWHM in ppm |
| `ppm_min` | `f64` | `-2.0` (`"1H"`) | Spectral window start |
| `ppm_max` | `f64` | `14.0` (`"1H"`) | Spectral window end |
| `n_points` | `usize` | `2000` | Grid resolution |

`gamma = 0` selects the nucleus-specific default linewidth. Negative or
non-finite `gamma`, a non-finite or reversed ppm window (`ppm_max <= ppm_min`)
and `n_points < 2` are rejected by the checked spectrum path. `n_points` must be
an integer: the WASM binding takes a number and rejects negative, fractional,
`NaN` and infinite values, and Python raises `ValueError` for negative values
instead of `OverflowError`. Empty or whitespace-only SMILES are parse errors.
Coordinate triplets must be finite and the flat array must be a multiple of
three; the former `chunks(3)` indexing panicked on a trailing partial triplet.

### `compute_giao_nmr`

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `elements` | `&[u8]` | — | Atomic numbers |
| `positions` | `&[[f64;3]]` | — | 3D coordinates in Å |
| `nucleus` | `&str` | — | Requested isotope label such as `"1H"`, `"13C"`, `"35Cl"`, or `"195Pt"` |

The configured variant additionally accepts `GiaoNmrConfig { charge, multiplicity, max_scf_iterations, use_parallel_eri, allow_basis_fallback }`.
Negative charges are valid when they leave an even closed-shell electron count; impossible
charges, zero multiplicity and zero iterations are rejected before the SCF.

The public GIAO wrapper requires exactly `3N` finite coordinates; malformed
arrays raise `ValueError` in Python and return `{"error": "..."}` in WASM.

## Output Types

### `NmrShiftResult`

| Field | Type | Description |
|-------|------|-------------|
| `h_shifts` | `Vec<ChemicalShift>` | Predicted ¹H shifts |
| `c_shifts` | `Vec<ChemicalShift>` | Predicted ¹³C shifts |
| `other_shifts` | `Vec<NucleusShiftSeries>` | Representative shifts for expanded nuclei |
| `notes` | `Vec<String>` | Caveats |

### `ChemicalShift`

| Field | Type | Description |
|-------|------|-------------|
| `atom_index` | `usize` | Atom index in molecule |
| `element` | `u8` | Atomic number |
| `shift_ppm` | `f64` | Predicted chemical shift (ppm) |
| `environment` | `String` | Environment classification |
| `confidence` | `f64` | Confidence 0.0–1.0 |

### `JCoupling`

| Field | Type | Description |
|-------|------|-------------|
| `h1_index` | `usize` | First H atom index |
| `h2_index` | `usize` | Second H atom index |
| `j_hz` | `f64` | Coupling constant (Hz) |
| `n_bonds` | `usize` | Number of bonds ($^2$J, $^3$J, $^4$J) |
| `coupling_type` | `String` | Type name (e.g., `"vicinal_3J"`) |

### `NmrSpectrum`

| Field | Type | Description |
|-------|------|-------------|
| `ppm_axis` | `Vec<f64>` | Chemical shift grid (ppm) |
| `intensities` | `Vec<f64>` | Broadened spectrum intensities |
| `peaks` | `Vec<NmrPeak>` | Discrete multiplet lines |
| `nucleus` | `String` | Requested nucleus label |
| `gamma` | `f64` | Broadening HWHM (ppm) |

### `NmrPeak`

| Field | Type | Description |
|-------|------|-------------|
| `shift_ppm` | `f64` | Peak position (ppm) |
| `intensity` | `f64` | Relative intensity |
| `atom_index` | `usize` | Source atom index |
| `multiplicity` | `String` | e.g., `"s"`, `"d"`, `"t"`, `"q"`, `"m"` |

### `GiaoNmrResult`

| Field | Type | Description |
|-------|------|-------------|
| `nucleus` | `String` | Requested isotope label |
| `chemical_shifts` | `Vec<f64>` | Isotope-specific chemical shifts for matching atoms |
| `shieldings` | `Vec<GiaoNmrEntry>` | Full tensor/isotropic entries for matching atoms |
| `scf_converged` | `bool` | Whether the public SCF route converged |
| `scf_iterations` | `usize` | Number of SCF iterations |
| `fallback_elements` | `Vec<u8>` | Elements that used the hydrogen-like fallback basis, if explicitly allowed |
| `notes` | `Vec<String>` | Support and calibration caveats |

## API

### Rust

```rust
use sci_form::{
    embed,
    compute_giao_nmr,
    predict_nmr_shifts,
    predict_nmr_shifts_for_nucleus,
    predict_nmr_couplings,
    compute_nmr_spectrum,
};

// Shifts only (no 3D needed)
let shifts = predict_nmr_shifts("CCO").unwrap();
for h in &shifts.h_shifts {
    println!("H#{}: {:.2} ppm  ({})", h.atom_index, h.shift_ppm, h.environment);
}

// With 3D coordinates for accurate Karplus coupling
let conf = embed("CC", 42);
let pos: Vec<[f64;3]> = conf.coords.chunks(3).map(|c| [c[0],c[1],c[2]]).collect();
let couplings = predict_nmr_couplings("CC", &pos).unwrap();
for j in &couplings {
    println!("{}J(H{},H{}): {:.2} Hz  ({})",
        j.n_bonds, j.h1_index, j.h2_index, j.j_hz, j.coupling_type);
}

// Full ¹H spectrum
let spec = compute_nmr_spectrum("CCO", "1H", 0.01, -2.0, 12.0, 2000).unwrap();
println!("{} ¹H peaks", spec.peaks.len());

// Fast relative halogen screening
let cl = predict_nmr_shifts_for_nucleus("[Cl]", "35Cl").unwrap();
println!("{} 35Cl shift(s)", cl.len());

// Public SCF-backed GIAO route
let water = [8, 1, 1];
let positions = [
    [0.0, 0.0, 0.1173],
    [0.0, 0.7572, -0.4692],
    [0.0, -0.7572, -0.4692],
];
let giao = compute_giao_nmr(&water, &positions, "1H").unwrap();
println!("{} proton GIAO shifts", giao.chemical_shifts.len());
```

### Python

```python
from sci_form import nmr_shifts, nmr_couplings, nmr_spectrum, embed

# Chemical shifts
shifts = nmr_shifts("CCO")
for h in shifts.h_shifts:
    print(f"H#{h.atom_index}: {h.shift_ppm:.2f} ppm  [{h.environment}]")
for c in shifts.c_shifts:
    print(f"C#{c.atom_index}: {c.shift_ppm:.2f} ppm  [{c.environment}]")

# Optional: accurate J with 3D
conf = embed("CC", seed=42)
couplings = nmr_couplings("CC", conf.coords)
for j in couplings:
    print(f"{j.n_bonds}J(H{j.h1_index},H{j.h2_index}) = {j.j_hz:.2f} Hz")

# Full ¹H spectrum
spec = nmr_spectrum("CCO", nucleus="1H", gamma=0.01, ppm_min=-2.0, ppm_max=12.0)

import matplotlib.pyplot as plt
plt.plot(spec.ppm_axis, spec.intensities)
plt.xlabel("δ (ppm)")
plt.gca().invert_xaxis()
plt.show()
```

### TypeScript/WASM

```typescript
import init, { predict_nmr_shifts, compute_nmr_spectrum } from 'sci-form-wasm';
await init();

const shifts = JSON.parse(predict_nmr_shifts('CCO'));
console.log('1H shifts:', shifts.h_shifts.map((h: any) =>
  `H#${h.atom_index}: ${h.shift_ppm.toFixed(2)} ppm`).join(', '));

const spec = JSON.parse(compute_nmr_spectrum('CCO', '1H', 0.01, -2.0, 12.0, 2000));
const maxI = Math.max(...spec.intensities);
const ppm  = spec.ppm_axis[spec.intensities.indexOf(maxI)];
console.log(`Most intense peak at δ ${ppm.toFixed(2)} ppm`);
```

## Limitations and Caveats

- Predictions are empirical; see the [error on unseen compounds](#error-on-unseen-compounds).
- Diastereotopic protons get the same shift unless positions tell them apart.
- Temperature and concentration are not modeled. A solvent only moves O–H, N–H and S–H protons.
- An environment that starts with `relative_` is for screening only. Quadrupolar linewidths and isotope abundances are not modeled quantitatively.
- Metals outside the named isotopes use the NMR catalog (Y, Tc, lanthanides except Ce, Hf, Ta, Re, Os, Ir, and actinides through Am). Cerium emits no shift: every natural isotope has spin 0.
- For HOSE code matching, the built-in table covers common environments; without an external `HoseDatabase`, rare environments fall back to hybridization-based defaults.
