//! Unit cell and framework assembly bindings.

use pyo3::prelude::*;
use pyo3::types::PyDict;

#[pyclass(name = "UnitCell")]
#[derive(Clone)]
pub(crate) struct UnitCellPy {
    #[pyo3(get)]
    a: f64,
    #[pyo3(get)]
    b: f64,
    #[pyo3(get)]
    c: f64,
    #[pyo3(get)]
    alpha: f64,
    #[pyo3(get)]
    beta: f64,
    #[pyo3(get)]
    gamma: f64,
    #[pyo3(get)]
    volume: f64,
    #[pyo3(get)]
    lattice: Vec<Vec<f64>>,
}

#[pyclass(name = "CrystalStructure")]
#[derive(Clone)]
pub(crate) struct CrystalStructurePy {
    #[pyo3(get)]
    num_atoms: usize,
    #[pyo3(get)]
    elements: Vec<u8>,
    #[pyo3(get)]
    frac_coords: Vec<Vec<f64>>,
    #[pyo3(get)]
    cart_coords: Vec<Vec<f64>>,
    #[pyo3(get)]
    labels: Vec<String>,
    #[pyo3(get)]
    lattice: Vec<Vec<f64>>,
}

#[pyclass(name = "SymmetryOp")]
#[derive(Clone)]
pub(crate) struct SymmetryOpPy {
    #[pyo3(get)]
    rotation: Vec<Vec<i8>>,
    #[pyo3(get)]
    translation: [f64; 3],
}

/// A single atom site of a CIF structure.
#[pyclass(name = "CifAtomSite")]
#[derive(Clone)]
pub(crate) struct CifAtomSitePy {
    /// Atom label (e.g. "Na1").
    #[pyo3(get)]
    label: String,
    /// Element symbol (e.g. "Na").
    #[pyo3(get)]
    type_symbol: String,
    /// Atomic number.
    #[pyo3(get)]
    atomic_number: u8,
    /// Fractional x coordinate.
    #[pyo3(get)]
    frac_x: f64,
    /// Fractional y coordinate.
    #[pyo3(get)]
    frac_y: f64,
    /// Fractional z coordinate.
    #[pyo3(get)]
    frac_z: f64,
    /// Site occupancy (0–1).
    #[pyo3(get)]
    occupancy: f64,
}

/// A crystal structure read from (or written to) a CIF file.
#[pyclass(name = "CifStructure")]
#[derive(Clone)]
pub(crate) struct CifStructurePy {
    /// Data block name (the part after `data_`).
    #[pyo3(get)]
    data_block: String,
    /// Lattice vectors, one row per vector (Å).
    #[pyo3(get)]
    lattice: Vec<Vec<f64>>,
    /// Lattice length **a** in Å.
    #[pyo3(get)]
    a: f64,
    /// Lattice length **b** in Å.
    #[pyo3(get)]
    b: f64,
    /// Lattice length **c** in Å.
    #[pyo3(get)]
    c: f64,
    /// Lattice angle **α** in degrees.
    #[pyo3(get)]
    alpha: f64,
    /// Lattice angle **β** in degrees.
    #[pyo3(get)]
    beta: f64,
    /// Lattice angle **γ** in degrees.
    #[pyo3(get)]
    gamma: f64,
    /// Hermann-Mauguin space-group symbol, if the file carried one.
    #[pyo3(get)]
    space_group_hm: Option<String>,
    /// International Tables space-group number, if the file carried one.
    #[pyo3(get)]
    space_group_number: Option<u16>,
    /// Atom sites with their fractional coordinates.
    #[pyo3(get)]
    atom_sites: Vec<CifAtomSitePy>,
}

#[pymethods]
impl CifStructurePy {
    /// Build a CIF structure from its parts.
    #[new]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (
        data_block,
        lattice,
        a, b, c, alpha, beta, gamma,
        space_group_hm=None,
        space_group_number=None,
        atom_sites=None,
    ))]
    fn new(
        data_block: String,
        lattice: Vec<Vec<f64>>,
        a: f64,
        b: f64,
        c: f64,
        alpha: f64,
        beta: f64,
        gamma: f64,
        space_group_hm: Option<String>,
        space_group_number: Option<u16>,
        atom_sites: Option<Vec<CifAtomSitePy>>,
    ) -> PyResult<Self> {
        if lattice.len() != 3 || lattice.iter().any(|row| row.len() != 3) {
            return Err(crate::errors::value_error(
                "Invalid 'lattice' shape. Expected 3 rows of 3 values.",
            ));
        }
        Ok(Self {
            data_block,
            lattice,
            a,
            b,
            c,
            alpha,
            beta,
            gamma,
            space_group_hm,
            space_group_number,
            atom_sites: atom_sites.unwrap_or_default(),
        })
    }
}

impl CifAtomSitePy {
    fn from_core(site: &sci_form_core::materials::CifAtomSite) -> Self {
        Self {
            label: site.label.clone(),
            type_symbol: site.type_symbol.clone(),
            atomic_number: site.atomic_number,
            frac_x: site.frac_x,
            frac_y: site.frac_y,
            frac_z: site.frac_z,
            occupancy: site.occupancy,
        }
    }

    fn to_core(&self) -> sci_form_core::materials::CifAtomSite {
        sci_form_core::materials::CifAtomSite {
            label: self.label.clone(),
            type_symbol: self.type_symbol.clone(),
            atomic_number: self.atomic_number,
            frac_x: self.frac_x,
            frac_y: self.frac_y,
            frac_z: self.frac_z,
            occupancy: self.occupancy,
        }
    }
}

impl CifStructurePy {
    fn from_core(s: &sci_form_core::materials::CifStructure) -> Self {
        let p = &s.cell_params;
        Self {
            data_block: s.data_block.clone(),
            lattice: s.cell.lattice.iter().map(|row| row.to_vec()).collect(),
            a: p.a,
            b: p.b,
            c: p.c,
            alpha: p.alpha,
            beta: p.beta,
            gamma: p.gamma,
            space_group_hm: s.space_group_hm.clone(),
            space_group_number: s.space_group_number,
            atom_sites: s.atom_sites.iter().map(CifAtomSitePy::from_core).collect(),
        }
    }

    fn to_core(&self) -> sci_form_core::materials::CifStructure {
        let mut lattice = [[0.0f64; 3]; 3];
        for (i, row) in self.lattice.iter().enumerate().take(3) {
            for (j, v) in row.iter().enumerate().take(3) {
                lattice[i][j] = *v;
            }
        }
        sci_form_core::materials::CifStructure {
            data_block: self.data_block.clone(),
            cell: sci_form_core::materials::UnitCell::new(lattice),
            cell_params: sci_form_core::materials::CellParameters {
                a: self.a,
                b: self.b,
                c: self.c,
                alpha: self.alpha,
                beta: self.beta,
                gamma: self.gamma,
            },
            space_group_hm: self.space_group_hm.clone(),
            space_group_number: self.space_group_number,
            atom_sites: self.atom_sites.iter().map(CifAtomSitePy::to_core).collect(),
        }
    }
}

/// Parse a CIF-format string into a crystal structure.
///
/// The cell lengths are in Å and the cell angles in degrees; the atom sites
/// carry fractional (dimensionless) coordinates.
///
/// The sites are those listed in the file, usually only the symmetry-independent ones.
/// With `expand_symmetry=True` they are all the atoms of the unit cell.
#[pyfunction]
#[pyo3(signature = (cif_text, expand_symmetry=false))]
fn parse_cif(cif_text: &str, expand_symmetry: bool) -> PyResult<CifStructurePy> {
    let parse = if expand_symmetry {
        sci_form_core::parse_cif_expanded
    } else {
        sci_form_core::parse_cif
    };
    parse(cif_text)
        .map(|s| CifStructurePy::from_core(&s))
        .map_err(crate::errors::value_error)
}

/// Write a crystal structure as a CIF-format string.
#[pyfunction]
fn write_cif(structure: &CifStructurePy) -> PyResult<String> {
    let core = structure.to_core();
    core.validate().map_err(crate::errors::value_error)?;
    Ok(sci_form_core::write_cif(&core))
}

#[pyclass(name = "SpaceGroup")]
#[derive(Clone)]
pub(crate) struct SpaceGroupPy {
    #[pyo3(get)]
    number: u16,
    #[pyo3(get)]
    symbol: String,
    #[pyo3(get)]
    crystal_system: String,
    #[pyo3(get)]
    lattice_type: String,
    #[pyo3(get)]
    point_group: String,
    #[pyo3(get)]
    operations: Vec<SymmetryOpPy>,
}
#[pymethods]
impl SpaceGroupPy {
    fn __repr__(&self) -> String {
        format!(
            "SpaceGroup(number={}, symbol='{}', n_ops={})",
            self.number,
            self.symbol,
            self.operations.len()
        )
    }
}

#[pyclass(name = "PeriodicBond")]
#[derive(Clone)]
pub(crate) struct PeriodicBondPy {
    #[pyo3(get)]
    atom_i: usize,
    #[pyo3(get)]
    atom_j: usize,
    #[pyo3(get)]
    order: String,
    #[pyo3(get)]
    image: [i32; 3],
    #[pyo3(get)]
    distance: f64,
}

#[pyclass(name = "PeriodicMolecule")]
#[derive(Clone)]
pub(crate) struct PeriodicMoleculePy {
    #[pyo3(get)]
    n_atoms: usize,
    #[pyo3(get)]
    elements: Vec<u8>,
    #[pyo3(get)]
    frac_coords: Vec<[f64; 3]>,
    #[pyo3(get)]
    cart_coords: Vec<[f64; 3]>,
    #[pyo3(get)]
    bonds: Vec<PeriodicBondPy>,
    #[pyo3(get)]
    cell: UnitCellPy,
}
#[pymethods]
impl PeriodicMoleculePy {
    fn __repr__(&self) -> String {
        format!(
            "PeriodicMolecule(n_atoms={}, n_bonds={})",
            self.n_atoms,
            self.bonds.len()
        )
    }
}

#[pyclass(name = "HapticInteraction")]
#[derive(Clone)]
pub(crate) struct HapticInteractionPy {
    #[pyo3(get)]
    metal_index: usize,
    #[pyo3(get)]
    metal_element: u8,
    #[pyo3(get)]
    ring_atoms: Vec<usize>,
    #[pyo3(get)]
    hapticity: usize,
    #[pyo3(get)]
    centroid: [f64; 3],
    #[pyo3(get)]
    metal_centroid_distance: f64,
}

#[pyclass(name = "HapticityAnalysis")]
#[derive(Clone)]
pub(crate) struct HapticityAnalysisPy {
    #[pyo3(get)]
    interactions: Vec<HapticInteractionPy>,
    #[pyo3(get)]
    is_metallocene: bool,
    #[pyo3(get)]
    n_interactions: usize,
}
#[pymethods]
impl HapticityAnalysisPy {
    fn __repr__(&self) -> String {
        format!(
            "HapticityAnalysis(n_interactions={}, is_metallocene={})",
            self.n_interactions, self.is_metallocene
        )
    }
}

#[pyclass(name = "FrameworkOptResult")]
#[derive(Clone)]
pub(crate) struct FrameworkOptResultPy {
    #[pyo3(get)]
    positions: Vec<[f64; 3]>,
    #[pyo3(get)]
    energy: f64,
    #[pyo3(get)]
    forces: Vec<[f64; 3]>,
    #[pyo3(get)]
    max_force: f64,
    #[pyo3(get)]
    n_iterations: usize,
    #[pyo3(get)]
    converged: bool,
    #[pyo3(get)]
    energy_history: Vec<f64>,
}
#[pymethods]
impl FrameworkOptResultPy {
    fn __repr__(&self) -> String {
        format!(
            "FrameworkOptResult(n_atoms={}, iterations={}, converged={}, E={:.4} eV)",
            self.positions.len(),
            self.n_iterations,
            self.converged,
            self.energy
        )
    }
}

/// Convert a list of `[i, j]` atom-index pairs into bond tuples.
fn parse_bond_pairs(bonds: &[Vec<usize>]) -> PyResult<Vec<(usize, usize)>> {
    let mut out = Vec::with_capacity(bonds.len());
    for (k, b) in bonds.iter().enumerate() {
        if b.len() != 2 {
            return Err(crate::errors::value_error(format!(
                "bonds[{}] must have exactly 2 atom indices, got {}",
                k,
                b.len()
            )));
        }
        out.push((b[0], b[1]));
    }
    Ok(out)
}

fn map_space_group(sg: sci_form_core::materials::space_groups::SpaceGroup) -> SpaceGroupPy {
    SpaceGroupPy {
        number: sg.number,
        symbol: sg.symbol.clone(),
        crystal_system: format!("{:?}", sg.crystal_system),
        lattice_type: format!("{:?}", sg.lattice_type),
        point_group: sg.point_group.clone(),
        operations: sg
            .operations
            .iter()
            .map(|op| SymmetryOpPy {
                rotation: op.rotation.iter().map(|r| r.to_vec()).collect(),
                translation: op.translation,
            })
            .collect(),
    }
}

#[pyfunction]
#[pyo3(signature = (a, b, c, alpha=90.0, beta=90.0, gamma=90.0))]
fn create_unit_cell(
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
) -> PyResult<UnitCellPy> {
    let params = sci_form_core::materials::CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    };
    params.validate().map_err(crate::errors::value_error)?;
    let cell = sci_form_core::materials::UnitCell::from_parameters(&params);
    let p = cell.parameters();
    let vol = cell.volume();
    Ok(UnitCellPy {
        a: p.a,
        b: p.b,
        c: p.c,
        alpha: p.alpha,
        beta: p.beta,
        gamma: p.gamma,
        volume: vol,
        lattice: cell.lattice.iter().map(|r| r.to_vec()).collect(),
    })
}

#[pyfunction]
#[pyo3(signature = (topology="pcu", metal=30.0, geometry="octahedral", lattice_a=10.0, supercell=1.0))]
fn assemble_framework(
    topology: &str,
    metal: f64,
    geometry: &str,
    lattice_a: f64,
    supercell: f64,
) -> PyResult<CrystalStructurePy> {
    if !metal.is_finite() || metal.fract() != 0.0 || !(1.0..=118.0).contains(&metal) {
        return Err(crate::errors::value_error(format!(
            "Invalid 'metal' atomic number {metal}. Supported: 1..=118."
        )));
    }
    if !lattice_a.is_finite() || lattice_a <= 0.0 {
        return Err(crate::errors::value_error(
            "lattice_a must be finite and > 0",
        ));
    }
    if !supercell.is_finite() || supercell < 1.0 || supercell.fract() != 0.0 {
        return Err(crate::errors::value_error(
            "supercell must be a finite integer >= 1",
        ));
    }
    let metal = metal as u8;
    let supercell = supercell as usize;
    let geom = match geometry {
        "linear" => sci_form_core::materials::CoordinationGeometry::Linear,
        "trigonal" => sci_form_core::materials::CoordinationGeometry::Trigonal,
        "tetrahedral" => sci_form_core::materials::CoordinationGeometry::Tetrahedral,
        "square_planar" => sci_form_core::materials::CoordinationGeometry::SquarePlanar,
        "octahedral" => sci_form_core::materials::CoordinationGeometry::Octahedral,
        _ => {
            return Err(crate::errors::value_error(format!(
                "Invalid 'geometry' '{}'. Supported: 'linear', 'trigonal', 'tetrahedral', 'square_planar', 'octahedral'.",
                geometry
            )))
        }
    };
    let topo = sci_form_core::materials::Topology::from_name(topology)
        .map_err(crate::errors::value_error)?;
    let node = sci_form_core::materials::Sbu::metal_node(metal, 0.0, geom);
    let linker = sci_form_core::materials::Sbu::linear_linker(&[6, 6], 1.4, "carboxylate");
    let cell = sci_form_core::materials::UnitCell::cubic(lattice_a);
    let mut structure = sci_form_core::materials::assemble_framework_with_linkers_checked(
        &node,
        std::slice::from_ref(&linker),
        &topo,
        &cell,
    )
    .map_err(|error| crate::errors::core_error(error.into()))?;
    if supercell > 1 {
        let cells = supercell
            .checked_pow(3)
            .ok_or_else(|| crate::errors::value_error("supercell is too large"))?;
        let atoms = structure
            .num_atoms()
            .checked_mul(cells)
            .ok_or_else(|| crate::errors::value_error("supercell is too large"))?;
        if atoms > sci_form_core::materials::MAX_FRAMEWORK_ATOMS {
            return Err(crate::errors::value_error(format!(
                "supercell {supercell} would contain {atoms} atoms; maximum is {}",
                sci_form_core::materials::MAX_FRAMEWORK_ATOMS
            )));
        }
        structure = structure.make_supercell(supercell, supercell, supercell);
    }
    let cart = structure.cartesian_coords();
    Ok(CrystalStructurePy {
        num_atoms: structure.num_atoms(),
        elements: structure.elements(),
        frac_coords: structure
            .atoms
            .iter()
            .map(|a| a.frac_coords.to_vec())
            .collect(),
        cart_coords: cart.iter().map(|c| c.to_vec()).collect(),
        labels: structure.labels,
        lattice: structure.cell.lattice.iter().map(|r| r.to_vec()).collect(),
    })
}

/// Look up a crystallographic space group by ITC number (1–230).
#[pyfunction]
fn space_group_by_number(number: f64) -> PyResult<Option<SpaceGroupPy>> {
    if !number.is_finite() || number.fract() != 0.0 {
        return Err(crate::errors::value_error(
            "number must be a finite integer between 1 and 230",
        ));
    }
    if !(1.0..=230.0).contains(&number) {
        return Ok(None);
    }
    Ok(
        sci_form_core::materials::space_groups::space_group_by_number(number as u16)
            .map(map_space_group),
    )
}

/// Look up a crystallographic space group by Hermann-Mauguin symbol.
#[pyfunction]
fn space_group_by_symbol(symbol: &str) -> Option<SpaceGroupPy> {
    sci_form_core::materials::space_groups::space_group_by_symbol(symbol).map(map_space_group)
}

#[pyclass(name = "SpaceGroupEntry")]
#[derive(Clone)]
pub(crate) struct SpaceGroupEntryPy {
    #[pyo3(get)]
    number: u16,
    #[pyo3(get)]
    symbol: String,
}
#[pymethods]
impl SpaceGroupEntryPy {
    fn __repr__(&self) -> String {
        format!(
            "SpaceGroupEntry(number={}, symbol='{}')",
            self.number, self.symbol
        )
    }
}

/// List all 230 space groups with their ITC number and Hermann-Mauguin symbol.
#[pyfunction]
fn all_space_groups() -> Vec<SpaceGroupEntryPy> {
    sci_form_core::materials::space_groups::all_space_groups()
        .into_iter()
        .map(|(number, symbol)| SpaceGroupEntryPy {
            number,
            symbol: symbol.to_string(),
        })
        .collect()
}

/// Build a periodic molecular graph from fractional coordinates and a unit cell.
///
/// `frac_coords` is a list of `[x, y, z]` fractional triples; the cell uses
/// the same `(a, b, c, alpha, beta, gamma)` parameters as [`create_unit_cell`].
/// `bond_tolerance` is the extra bonding tolerance in Å: `None` uses the
/// engine default of 0.3 Å, while `0.0` disables the extra tolerance.
#[pyfunction]
#[pyo3(signature = (elements, frac_coords, a, b, c, alpha=90.0, beta=90.0, gamma=90.0, bond_tolerance=None, options=None))]
fn build_periodic_molecule(
    elements: Vec<i64>,
    frac_coords: Vec<Vec<f64>>,
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
    bond_tolerance: Option<f64>,
    options: Option<&Bound<'_, PyDict>>,
) -> PyResult<PeriodicMoleculePy> {
    if let Some(&element) = elements
        .iter()
        .find(|&&element| !(1..=118).contains(&element))
    {
        return Err(crate::errors::value_error(format!(
            "Invalid 'elements' value {element}. Supported atomic numbers: 1..=118."
        )));
    }
    let elements: Vec<u8> = elements.into_iter().map(|element| element as u8).collect();
    // The optional `options` mapping overrides the positional arguments
    // (blocker C-M3).
    const KEYS: &[&str] = &["a", "b", "c", "alpha", "beta", "gamma", "bond_tolerance"];
    crate::options::reject_unknown(options, KEYS)?;
    let a = crate::options::f64_from(options, "a", a)?;
    let b = crate::options::f64_from(options, "b", b)?;
    let c = crate::options::f64_from(options, "c", c)?;
    let alpha = crate::options::f64_from(options, "alpha", alpha)?;
    let beta = crate::options::f64_from(options, "beta", beta)?;
    let gamma = crate::options::f64_from(options, "gamma", gamma)?;
    let bond_tolerance = crate::options::opt_f64_from(options, "bond_tolerance", bond_tolerance)?;
    let mut frac: Vec<[f64; 3]> = Vec::with_capacity(frac_coords.len());
    for (i, f) in frac_coords.iter().enumerate() {
        if f.len() != 3 {
            return Err(crate::errors::value_error(format!(
                "frac_coords[{}] must have 3 components, got {}",
                i,
                f.len()
            )));
        }
        frac.push([f[0], f[1], f[2]]);
    }
    let params = sci_form_core::materials::CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    };
    params.validate().map_err(crate::errors::value_error)?;
    let unit = sci_form_core::materials::UnitCell::from_parameters(&params);
    let pm = sci_form_core::periodic::build_periodic_molecule_checked(
        &elements,
        &frac,
        &unit,
        bond_tolerance,
    )
    .map_err(crate::errors::value_error)?;
    let p = unit.parameters();
    Ok(PeriodicMoleculePy {
        n_atoms: pm.n_atoms,
        elements: pm.elements,
        frac_coords: pm.frac_coords.clone(),
        cart_coords: pm.cart_coords.clone(),
        bonds: pm
            .bonds
            .iter()
            .map(|b| PeriodicBondPy {
                atom_i: b.atom_i,
                atom_j: b.atom_j,
                order: b.order.clone(),
                image: b.image,
                distance: b.distance,
            })
            .collect(),
        cell: UnitCellPy {
            a: p.a,
            b: p.b,
            c: p.c,
            alpha: p.alpha,
            beta: p.beta,
            gamma: p.gamma,
            volume: unit.volume(),
            lattice: unit.lattice.iter().map(|r| r.to_vec()).collect(),
        },
    })
}

/// Detect haptic (η) metal–ring interactions and metallocene motifs.
///
/// `bonds` is an optional list of `[atom_i, atom_j]` index pairs; when
/// omitted the bonds are perceived from the geometry.
#[pyfunction]
#[pyo3(signature = (elements, coords, bonds=None))]
fn detect_hapticity(
    elements: Vec<u8>,
    coords: Vec<f64>,
    bonds: Option<Vec<Vec<usize>>>,
) -> PyResult<HapticityAnalysisPy> {
    crate::errors::check_coords_len(&coords, elements.len())?;
    if coords.iter().any(|value| !value.is_finite()) {
        return Err(crate::errors::value_error("coordinates must be finite"));
    }
    let positions = crate::system::coords_to_positions(&coords);
    let bond_list = match bonds {
        Some(b) => parse_bond_pairs(&b)?,
        None => crate::system::perceive_bonds(&elements, &positions, 0.3),
    };
    let analysis =
        sci_form_core::periodic::detect_hapticity_checked(&elements, &positions, &bond_list)
            .map_err(crate::errors::value_error)?;
    Ok(HapticityAnalysisPy {
        interactions: analysis
            .interactions
            .iter()
            .map(|h| HapticInteractionPy {
                metal_index: h.metal_index,
                metal_element: h.metal_element,
                ring_atoms: h.ring_atoms.clone(),
                hapticity: h.hapticity,
                centroid: h.centroid,
                metal_centroid_distance: h.metal_centroid_distance,
            })
            .collect(),
        is_metallocene: analysis.is_metallocene,
        n_interactions: analysis.n_interactions,
    })
}

/// Optimize a molecular/framework geometry with the shared BFGS engine.
///
/// The energy/force backend is the UFF force field built from `smiles`;
/// energies are reported in eV and forces in eV/Å (UFF kcal/mol converted
/// with 1 eV = 23.0605 kcal/mol). Supplying `cell_a`/`cell_b`/`cell_c`
/// enables periodic (minimum-image) optimization using the given
/// `(a, b, c, alpha, beta, gamma)` unit cell.
#[pyfunction]
#[pyo3(signature = (smiles, coords, method="bfgs", max_iter=200.0, force_tol=0.05, energy_tol=1e-6, max_step=0.2, fixed_atoms=None, cell_a=None, cell_b=None, cell_c=None, cell_alpha=90.0, cell_beta=90.0, cell_gamma=90.0, options=None))]
fn optimize_framework(
    smiles: &str,
    coords: Vec<f64>,
    method: &str,
    max_iter: f64,
    force_tol: f64,
    energy_tol: f64,
    max_step: f64,
    fixed_atoms: Option<Vec<i64>>,
    cell_a: Option<f64>,
    cell_b: Option<f64>,
    cell_c: Option<f64>,
    cell_alpha: f64,
    cell_beta: f64,
    cell_gamma: f64,
    options: Option<&Bound<'_, PyDict>>,
) -> PyResult<FrameworkOptResultPy> {
    // The optional `options` mapping overrides the positional arguments
    // (blocker C-M3); the positional form keeps working unchanged.
    const KEYS: &[&str] = &[
        "method",
        "max_iter",
        "force_tol",
        "energy_tol",
        "max_step",
        "fixed_atoms",
        "cell_a",
        "cell_b",
        "cell_c",
        "cell_alpha",
        "cell_beta",
        "cell_gamma",
    ];
    crate::options::reject_unknown(options, KEYS)?;
    let method = &crate::options::str_from(options, "method", method)?;
    let method = method.as_str();
    let max_iter = crate::options::usize_from(
        options,
        "max_iter",
        crate::options::nonnegative_usize(max_iter, "max_iter")?,
    )?;
    let force_tol = crate::options::f64_from(options, "force_tol", force_tol)?;
    let energy_tol = crate::options::f64_from(options, "energy_tol", energy_tol)?;
    let max_step = crate::options::f64_from(options, "max_step", max_step)?;
    let fixed_atoms = fixed_atoms.unwrap_or_default();
    if let Some(&index) = fixed_atoms.iter().find(|&&index| index < 0) {
        return Err(crate::errors::value_error(format!(
            "fixed atom index {index} must be non-negative"
        )));
    }
    let fixed_atoms: Vec<usize> = fixed_atoms
        .into_iter()
        .map(|index| index as usize)
        .collect();
    let fixed_atoms = crate::options::usize_list_from(options, "fixed_atoms", Some(fixed_atoms))?;
    let cell_a = crate::options::opt_f64_from(options, "cell_a", cell_a)?;
    let cell_b = crate::options::opt_f64_from(options, "cell_b", cell_b)?;
    let cell_c = crate::options::opt_f64_from(options, "cell_c", cell_c)?;
    let cell_alpha = crate::options::f64_from(options, "cell_alpha", cell_alpha)?;
    let cell_beta = crate::options::f64_from(options, "cell_beta", cell_beta)?;
    let cell_gamma = crate::options::f64_from(options, "cell_gamma", cell_gamma)?;
    let mol = sci_form_core::parse(smiles)
        .map_err(|e| crate::errors::value_error(crate::errors::smiles_error(&e, smiles)))?;
    let n = mol.graph.node_count();
    if coords.len() != n * 3 {
        return Err(crate::errors::value_error(format!(
            "coords length {} != 3 * atoms {}",
            coords.len(),
            n
        )));
    }
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[sci_form_core::graph::NodeIndex::new(i)].element)
        .collect();
    let initial_positions = crate::system::coords_to_positions(&coords);

    let opt_method: sci_form_core::materials::geometry_opt::OptMethod =
        method.parse().map_err(crate::errors::value_error)?;

    let lattice = match (cell_a, cell_b, cell_c) {
        (Some(a), Some(b), Some(c)) => {
            let params = sci_form_core::materials::CellParameters {
                a,
                b,
                c,
                alpha: cell_alpha,
                beta: cell_beta,
                gamma: cell_gamma,
            };
            params.validate().map_err(crate::errors::value_error)?;
            Some(sci_form_core::materials::UnitCell::from_parameters(&params).lattice)
        }
        (None, None, None) => None,
        _ => {
            return Err(crate::errors::value_error(
                "cell_a, cell_b and cell_c must be supplied together",
            ))
        }
    };

    let config = sci_form_core::materials::geometry_opt::FrameworkOptConfig {
        method: opt_method,
        max_iter,
        force_tol,
        energy_tol,
        max_step,
        fixed_atoms: fixed_atoms.unwrap_or_default(),
        lattice,
    };
    config.validate(n).map_err(crate::errors::value_error)?;

    // UFF-backed energy/force closure (UFF works in kcal/mol and kcal/mol/Å).
    let ff = sci_form_core::forcefield::builder::build_uff_force_field(&mol);
    const KCAL_PER_EV: f64 = 23.0605;
    let energy_force = |_els: &[u8], pos: &[[f64; 3]]| -> Result<(f64, Vec<[f64; 3]>), String> {
        let flat: Vec<f64> = pos.iter().flat_map(|p| p.iter().copied()).collect();
        let mut grad = vec![0.0f64; flat.len()];
        let energy_kcal = ff.compute_system_energy_and_gradients(&flat, &mut grad);
        let mut forces = vec![[0.0f64; 3]; pos.len()];
        for (i, f) in forces.iter_mut().enumerate() {
            f[0] = -grad[3 * i] / KCAL_PER_EV;
            f[1] = -grad[3 * i + 1] / KCAL_PER_EV;
            f[2] = -grad[3 * i + 2] / KCAL_PER_EV;
        }
        Ok((energy_kcal / KCAL_PER_EV, forces))
    };

    let result = sci_form_core::materials::geometry_opt::optimize_framework(
        &elements,
        &initial_positions,
        &energy_force,
        &config,
    )
    .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))?;

    Ok(FrameworkOptResultPy {
        positions: result.positions.clone(),
        energy: result.energy,
        forces: result.forces.clone(),
        max_force: result.max_force,
        n_iterations: result.n_iterations,
        converged: result.converged,
        energy_history: result.energy_history,
    })
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(create_unit_cell, m)?)?;
    m.add_function(wrap_pyfunction!(assemble_framework, m)?)?;
    m.add_function(wrap_pyfunction!(space_group_by_number, m)?)?;
    m.add_function(wrap_pyfunction!(space_group_by_symbol, m)?)?;
    m.add_function(wrap_pyfunction!(all_space_groups, m)?)?;
    m.add_function(wrap_pyfunction!(build_periodic_molecule, m)?)?;
    m.add_function(wrap_pyfunction!(detect_hapticity, m)?)?;
    m.add_function(wrap_pyfunction!(optimize_framework, m)?)?;
    m.add_function(wrap_pyfunction!(parse_cif, m)?)?;
    m.add_function(wrap_pyfunction!(write_cif, m)?)?;
    m.add_class::<UnitCellPy>()?;
    m.add_class::<CrystalStructurePy>()?;
    m.add_class::<CifStructurePy>()?;
    m.add_class::<CifAtomSitePy>()?;
    m.add_class::<SymmetryOpPy>()?;
    m.add_class::<SpaceGroupPy>()?;
    m.add_class::<SpaceGroupEntryPy>()?;
    m.add_class::<PeriodicBondPy>()?;
    m.add_class::<PeriodicMoleculePy>()?;
    m.add_class::<HapticInteractionPy>()?;
    m.add_class::<HapticityAnalysisPy>()?;
    m.add_class::<FrameworkOptResultPy>()?;
    Ok(())
}
