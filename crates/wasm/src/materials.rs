//! Materials assembly WASM bindings: unit cell, framework, space groups,
//! periodic molecules, hapticity and framework optimization.

use crate::helpers::{bad_json, json_error, perceive_bonds, serialize_or_error, smiles_error};
use wasm_bindgen::prelude::*;

/// Create a unit cell and return parameters + volume as JSON.
#[wasm_bindgen]
pub fn create_unit_cell(a: f64, b: f64, c: f64, alpha: f64, beta: f64, gamma: f64) -> String {
    let params = sci_form::materials::CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    };
    if let Err(error) = params.validate() {
        return json_error(&error);
    }
    let cell = sci_form::materials::UnitCell::from_parameters(&params);
    let vol = cell.volume();
    let p = cell.parameters();
    format!(
        "{{\"a\":{:.4},\"b\":{:.4},\"c\":{:.4},\"alpha\":{:.2},\"beta\":{:.2},\"gamma\":{:.2},\"volume\":{:.4}}}",
        p.a, p.b, p.c, p.alpha, p.beta, p.gamma, vol
    )
}

/// Assemble a framework crystal structure.
///
/// `topology`: "pcu", "dia", or "sql".
/// `metal`: atomic number of the metal center.
/// `geometry`: "linear", "tetrahedral", "octahedral", "square_planar", "trigonal".
/// `lattice_a`: cubic lattice parameter in Å.
/// `supercell`: replication factor (1 = no replication).
#[wasm_bindgen]
pub fn assemble_framework(
    topology: &str,
    metal: f64,
    geometry: &str,
    lattice_a: f64,
    supercell: f64,
) -> String {
    if !metal.is_finite() || metal.fract() != 0.0 || !(1.0..=118.0).contains(&metal) {
        return crate::helpers::json_error(&format!(
            "Invalid 'metal' atomic number {metal}. Supported: 1..=118."
        ));
    }
    if !lattice_a.is_finite() || lattice_a <= 0.0 {
        return crate::helpers::json_error("lattice_a must be finite and > 0");
    }
    if !supercell.is_finite() || supercell < 1.0 || supercell.fract() != 0.0 {
        return crate::helpers::json_error("supercell must be a finite integer >= 1");
    }
    let metal = metal as u8;
    let supercell = supercell as usize;
    let geom = match geometry {
        "linear" => sci_form::materials::CoordinationGeometry::Linear,
        "trigonal" => sci_form::materials::CoordinationGeometry::Trigonal,
        "tetrahedral" => sci_form::materials::CoordinationGeometry::Tetrahedral,
        "square_planar" => sci_form::materials::CoordinationGeometry::SquarePlanar,
        "octahedral" => sci_form::materials::CoordinationGeometry::Octahedral,
        _ => {
            return crate::helpers::json_error(&crate::helpers::invalid_value(
                "'geometry'",
                geometry,
                &[
                    "linear",
                    "trigonal",
                    "tetrahedral",
                    "square_planar",
                    "octahedral",
                ],
            ))
        }
    };
    let topo = match sci_form::materials::Topology::from_name(topology) {
        Ok(t) => t,
        Err(e) => return crate::helpers::json_error(&e),
    };
    let node = sci_form::materials::Sbu::metal_node(metal, 0.0, geom);
    let linker = sci_form::materials::Sbu::linear_linker(&[6, 6], 1.4, "carboxylate");
    let cell = sci_form::materials::UnitCell::cubic(lattice_a);
    let mut structure = match sci_form::materials::assemble_framework_with_linkers_checked(
        &node,
        std::slice::from_ref(&linker),
        &topo,
        &cell,
    ) {
        Ok(structure) => structure,
        Err(error) => return crate::helpers::json_error(&error),
    };
    if supercell > 1 {
        let cells = match supercell.checked_pow(3) {
            Some(cells) => cells,
            None => return crate::helpers::json_error("supercell is too large"),
        };
        let atoms = match structure.num_atoms().checked_mul(cells) {
            Some(atoms) => atoms,
            None => return crate::helpers::json_error("supercell is too large"),
        };
        if atoms > sci_form::materials::MAX_FRAMEWORK_ATOMS {
            return crate::helpers::json_error(&format!(
                "supercell {supercell} would contain {atoms} atoms; maximum is {}",
                sci_form::materials::MAX_FRAMEWORK_ATOMS
            ));
        }
        structure = structure.make_supercell(supercell, supercell, supercell);
    }
    crate::helpers::serialize_or_error(&structure)
}

/// Look up a crystallographic space group by ITC number (1–230).
#[wasm_bindgen]
pub fn space_group_by_number(number: f64) -> String {
    if !number.is_finite() || number.fract() != 0.0 {
        return json_error("number must be a finite integer between 1 and 230");
    }
    if !(1.0..=230.0).contains(&number) {
        return "null".to_string();
    }
    match sci_form::materials::space_groups::space_group_by_number(number as u16) {
        Some(sg) => serialize_or_error(&sg),
        None => "null".to_string(),
    }
}

/// Look up a crystallographic space group by Hermann-Mauguin symbol.
#[wasm_bindgen]
pub fn space_group_by_symbol(symbol: &str) -> String {
    match sci_form::materials::space_groups::space_group_by_symbol(symbol) {
        Some(sg) => serialize_or_error(&sg),
        None => "null".to_string(),
    }
}

/// List all 230 space groups as `[number, symbol]` pairs.
#[wasm_bindgen]
pub fn all_space_groups() -> String {
    let groups: Vec<(u16, String)> = sci_form::materials::space_groups::all_space_groups()
        .into_iter()
        .map(|(n, s)| (n, s.to_string()))
        .collect();
    serialize_or_error(&groups)
}

/// Build a periodic molecular graph from fractional coordinates and a unit cell.
///
/// `cell_json`: JSON array `[a, b, c, alpha, beta, gamma]` (Å, degrees).
/// `bond_tolerance`: extra bonding tolerance in Å; `0` disables the extra
/// tolerance (the Rust default of 0.3 Å is not applied on this surface).
#[wasm_bindgen]
pub fn build_periodic_molecule(
    elements_json: &str,
    frac_coords_json: &str,
    cell_json: &str,
    bond_tolerance: f64,
) -> String {
    let elements: Vec<i64> = match serde_json::from_str(elements_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'elements'", elements_json, &e)),
    };
    if let Some(&element) = elements
        .iter()
        .find(|&&element| !(1..=118).contains(&element))
    {
        return json_error(&format!(
            "Invalid 'elements' value {element}. Supported atomic numbers: 1..=118."
        ));
    }
    let elements: Vec<u8> = elements.into_iter().map(|element| element as u8).collect();
    let frac_coords: Vec<[f64; 3]> = match serde_json::from_str(frac_coords_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'fractional coords'", frac_coords_json, &e)),
    };
    let cell: [f64; 6] = match serde_json::from_str(cell_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'cell'", cell_json, &e)),
    };
    let params = sci_form::materials::CellParameters {
        a: cell[0],
        b: cell[1],
        c: cell[2],
        alpha: cell[3],
        beta: cell[4],
        gamma: cell[5],
    };
    if let Err(error) = params.validate() {
        return json_error(&error);
    }
    let unit = sci_form::materials::UnitCell::from_parameters(&params);
    if !bond_tolerance.is_finite() || bond_tolerance < 0.0 {
        return json_error(&format!(
            "bond_tolerance must be finite and >= 0 Å (got {bond_tolerance})"
        ));
    }
    // An explicit 0 means "no extra tolerance", matching the Python wrapper
    // and the CLI's `--bond-tolerance 0`; the Rust `None` default (0.3 Å) is
    // not reachable through this JSON surface.
    let tolerance = Some(bond_tolerance);
    match sci_form::periodic::build_periodic_molecule_checked(
        &elements,
        &frac_coords,
        &unit,
        tolerance,
    ) {
        Ok(pm) => serialize_or_error(&pm),
        Err(error) => json_error(&error),
    }
}

/// Detect haptic (η) metal–ring interactions and metallocene motifs.
///
/// `bonds_json`: JSON array of `[i, j]` atom-index pairs; pass `""` to
/// perceive the bonds from the geometry.
#[wasm_bindgen]
pub fn detect_hapticity(elements_json: &str, coords_flat_json: &str, bonds_json: &str) -> String {
    let (elements, positions) =
        match crate::helpers::parse_elements_and_positions(elements_json, coords_flat_json) {
            Ok(v) => v,
            Err(e) => return json_error(&e),
        };
    let bonds = if bonds_json.is_empty() {
        perceive_bonds(&elements, &positions, 0.3)
    } else {
        match serde_json::from_str::<Vec<(usize, usize)>>(bonds_json) {
            Ok(v) => v,
            Err(e) => return json_error(&bad_json("'bonds'", bonds_json, &e)),
        }
    };
    serialize_or_error(&sci_form::periodic::detect_hapticity(
        &elements, &positions, &bonds,
    ))
}

/// Optimize a molecular/framework geometry with the shared BFGS engine.
///
/// The energy/force backend is the UFF force field built from `smiles`;
/// energies are reported in eV and forces in eV/Å. `cell_json` optionally
/// enables periodic (minimum-image) optimization and is the JSON array
/// `[a, b, c, alpha, beta, gamma]`.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)]
pub fn optimize_framework(
    smiles: &str,
    coords_flat_json: &str,
    method: &str,
    max_iter: f64,
    force_tol: f64,
    energy_tol: f64,
    max_step: f64,
    fixed_atoms_json: &str,
    cell_json: &str,
) -> String {
    let mol = match sci_form::parse(smiles) {
        Ok(m) => m,
        Err(e) => return json_error(&smiles_error(&e, smiles)),
    };
    let n = mol.graph.node_count();
    let flat: Vec<f64> = match serde_json::from_str(coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'coords'", coords_flat_json, &e)),
    };
    if flat.len() != n * 3 {
        return json_error(&format!("coords length {} != 3 * atoms {}", flat.len(), n));
    }
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[sci_form::graph::NodeIndex::new(i)].element)
        .collect();
    let initial_positions: Vec<[f64; 3]> = flat
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();

    let opt_method: sci_form::materials::geometry_opt::OptMethod = match method.parse() {
        Ok(m) => m,
        Err(e) => return json_error(&e),
    };
    let max_iter = match crate::helpers::nonnegative_count(max_iter, "max_iter") {
        Ok(value) => value,
        Err(error) => return json_error(&error),
    };

    let fixed_atoms: Vec<usize> = if fixed_atoms_json.is_empty() {
        Vec::new()
    } else {
        let values: Vec<i64> = match serde_json::from_str(fixed_atoms_json) {
            Ok(v) => v,
            Err(e) => return json_error(&bad_json("'fixed atoms'", fixed_atoms_json, &e)),
        };
        if let Some(&index) = values.iter().find(|&&index| index < 0) {
            return json_error(&format!("fixed atom index {index} must be non-negative"));
        }
        values.into_iter().map(|index| index as usize).collect()
    };

    let lattice = if cell_json.is_empty() {
        None
    } else {
        let cell: [f64; 6] = match serde_json::from_str(cell_json) {
            Ok(v) => v,
            Err(e) => return json_error(&bad_json("'cell'", cell_json, &e)),
        };
        let params = sci_form::materials::CellParameters {
            a: cell[0],
            b: cell[1],
            c: cell[2],
            alpha: cell[3],
            beta: cell[4],
            gamma: cell[5],
        };
        if let Err(error) = params.validate() {
            return json_error(&error);
        }
        Some(sci_form::materials::UnitCell::from_parameters(&params).lattice)
    };

    let config = sci_form::materials::geometry_opt::FrameworkOptConfig {
        method: opt_method,
        max_iter,
        force_tol,
        energy_tol,
        max_step,
        fixed_atoms,
        lattice,
    };

    let ff = sci_form::forcefield::builder::build_uff_force_field(&mol);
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

    match sci_form::materials::geometry_opt::optimize_framework(
        &elements,
        &initial_positions,
        &energy_force,
        &config,
    ) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Parse a CIF-format string into a crystal structure.
///
/// Returns the structure as JSON: `data_block`, `cell`, `cell_params`,
/// `space_group_hm`, `space_group_number` and `atom_sites`. The cell
/// lengths are in Å and the cell angles in degrees.
///
/// The sites are those listed in the file, usually only the symmetry-independent ones.
/// With `expand_symmetry` (optional) they are all the atoms of the unit cell.
#[wasm_bindgen]
pub fn parse_cif(cif_text: &str, expand_symmetry: Option<bool>) -> String {
    let parse = if expand_symmetry.unwrap_or(false) {
        sci_form::parse_cif_expanded
    } else {
        sci_form::parse_cif
    };
    match parse(cif_text) {
        Ok(structure) => crate::helpers::serialize_or_error(&structure),
        Err(e) => crate::helpers::json_error(&e),
    }
}

/// Write a crystal structure as a CIF-format string.
///
/// The structure is the JSON produced by `parse_cif`.
#[wasm_bindgen]
pub fn write_cif(cif_json: &str) -> String {
    let structure: sci_form::materials::CifStructure = match serde_json::from_str(cif_json) {
        Ok(v) => v,
        Err(e) => {
            return crate::helpers::json_error(&crate::helpers::bad_json("'cif'", cif_json, &e))
        }
    };
    if let Err(error) = structure.validate() {
        return json_error(&error);
    }
    sci_form::write_cif(&structure)
}
