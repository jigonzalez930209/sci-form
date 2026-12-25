//! ML property prediction WASM bindings.

use wasm_bindgen::prelude::*;

/// Element, bond, aromatic-atom and Gasteiger-charge arrays used by the
/// descriptor models.
type MlMolecule = (Vec<u8>, Vec<(usize, usize, u8)>, Vec<bool>, Vec<f64>);

/// Parse a SMILES string into the arrays used by the descriptor models.
fn parse_ml_molecule(smiles: &str) -> Result<MlMolecule, String> {
    if smiles.trim().is_empty() {
        return Err("empty SMILES: at least one atom is required".to_string());
    }
    let mol = sci_form::parse(smiles).map_err(|e| crate::helpers::smiles_error(&e, smiles))?;
    let n = mol.graph.node_count();
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[sci_form::graph::NodeIndex::new(i)].element)
        .collect();
    let bonds: Vec<(usize, usize, u8)> = mol
        .graph
        .edge_indices()
        .map(|e| {
            let (a, b) = mol.graph.edge_endpoints(e).unwrap();
            let order = match mol.graph[e].order {
                sci_form::graph::BondOrder::Single => 1u8,
                sci_form::graph::BondOrder::Double => 2,
                sci_form::graph::BondOrder::Triple => 3,
                sci_form::graph::BondOrder::Aromatic => 4,
                sci_form::graph::BondOrder::Unknown => 1,
                _ => 1,
            };
            (a.index(), b.index(), order)
        })
        .collect();
    let mut aromatic_atoms = vec![false; n];
    for edge in mol.graph.edge_indices() {
        if matches!(mol.graph[edge].order, sci_form::graph::BondOrder::Aromatic) {
            let (a, b) = mol.graph.edge_endpoints(edge).unwrap();
            aromatic_atoms[a.index()] = true;
            aromatic_atoms[b.index()] = true;
        }
    }
    let charges = sci_form::compute_charges(smiles)
        .map(|result| result.charges)
        .unwrap_or_default();
    Ok((elements, bonds, aromatic_atoms, charges))
}

/// Predict molecular properties using ML proxy models.
///
/// Canonical name matching the Rust root (`sci_form::predict_ml_properties`).
/// Returns JSON:
/// `{"logp":…, "molar_refractivity":…, "log_solubility":…, "lipinski_violations":…,
/// "lipinski_passes":…, "druglikeness":…}`
#[wasm_bindgen]
pub fn predict_ml_properties(smiles: &str) -> String {
    let (elements, bonds, aromatic_atoms, charges) = match parse_ml_molecule(smiles) {
        Ok(value) => value,
        Err(error) => return crate::helpers::json_error(&error),
    };
    let desc = sci_form::compute_ml_descriptors(&elements, &bonds, &charges, &aromatic_atoms);
    let result = sci_form::predict_ml_properties(&desc);
    let json = serde_json::json!({
        "logp": result.logp,
        "molar_refractivity": result.molar_refractivity,
        "log_solubility": result.log_solubility,
        "lipinski_violations": result.lipinski.violations,
        "lipinski_passes": result.lipinski.passes,
        "druglikeness": result.druglikeness,
    })
    .to_string();
    crate::helpers::with_fragment_warning(smiles, json)
}

/// Predict molecular properties using ML proxy models.
///
/// **Deprecated alias** of [`predict_ml_properties`]; kept so existing JS
/// callers keep working.  Use `predict_ml_properties`, the name of the Rust
/// root function.
#[wasm_bindgen]
pub fn compute_ml_properties(smiles: &str) -> String {
    predict_ml_properties(smiles)
}

/// Descriptors plus the two hydrogen-suppressed counts, which the Rust struct
/// cannot hold without breaking code that builds it.
#[derive(serde::Serialize)]
struct DescriptorsJson {
    #[serde(flatten)]
    descriptors: sci_form::ml::MolecularDescriptors,
    n_rotatable_bonds_heavy: usize,
    wiener_index_heavy: f64,
}

/// Compute molecular descriptors from SMILES.
///
/// Canonical name matching the Rust root (`sci_form::compute_ml_descriptors`).
#[wasm_bindgen]
pub fn compute_ml_descriptors(smiles: &str) -> String {
    let (elements, bonds, aromatic_atoms, charges) = match parse_ml_molecule(smiles) {
        Ok(value) => value,
        Err(error) => return crate::helpers::json_error(&error),
    };
    let desc = sci_form::compute_ml_descriptors(&elements, &bonds, &charges, &aromatic_atoms);
    crate::helpers::serialize_for_smiles(
        smiles,
        &DescriptorsJson {
            descriptors: desc,
            n_rotatable_bonds_heavy: sci_form::ml::rotatable_bonds_heavy(&elements, &bonds),
            wiener_index_heavy: sci_form::ml::wiener_index_heavy(&elements, &bonds),
        },
    )
}

/// Compute molecular descriptors from SMILES.
///
/// **Deprecated alias** of [`compute_ml_descriptors`]; kept so existing JS
/// callers keep working.  Use `compute_ml_descriptors`, the name of the Rust
/// root function.
#[wasm_bindgen]
pub fn compute_molecular_descriptors(smiles: &str) -> String {
    compute_ml_descriptors(smiles)
}

/// Compute WHIM 3D molecular descriptors.
///
/// `weighting`: `unit`, `mass`, `volume`, `electronegativity` or `polarizability`.
#[wasm_bindgen]
pub fn compute_whim(elements_json: &str, coords_flat_json: &str, weighting: &str) -> String {
    let (elements, positions) =
        match crate::helpers::parse_elements_and_positions(elements_json, coords_flat_json) {
            Ok(v) => v,
            Err(e) => return crate::helpers::json_error(&e),
        };
    let w: sci_form::ml::whim::WhimWeighting = match weighting.parse() {
        Ok(w) => w,
        Err(e) => return crate::helpers::json_error(&e),
    };
    match sci_form::ml::whim::compute_whim_checked(&elements, &positions, w) {
        Ok(result) => crate::helpers::serialize_or_error(&result),
        Err(error) => crate::helpers::json_error(&error),
    }
}

/// Compute radial distribution function (RDF) descriptors.
///
/// `charges_json`: JSON array of partial charges; pass `""` to derive the
/// charges with the Gasteiger solver from geometry-perceived bonds.
#[wasm_bindgen]
pub fn compute_rdf(
    elements_json: &str,
    coords_flat_json: &str,
    charges_json: &str,
    beta: f64,
    r_max: f64,
    n_points: usize,
) -> String {
    let (elements, positions) =
        match crate::helpers::parse_elements_and_positions(elements_json, coords_flat_json) {
            Ok(v) => v,
            Err(e) => return crate::helpers::json_error(&e),
        };
    let charges = if charges_json.is_empty() {
        match crate::helpers::gasteiger_charges_from_geometry(&elements, &positions) {
            Ok(q) => q,
            Err(e) => return crate::helpers::json_error(&e),
        }
    } else {
        match serde_json::from_str::<Vec<f64>>(charges_json) {
            Ok(v) => v,
            Err(e) => {
                return crate::helpers::json_error(&crate::helpers::bad_json(
                    "'charges'",
                    charges_json,
                    &e,
                ))
            }
        }
    };
    match sci_form::ml::rdf_descriptors::compute_rdf_checked(
        &elements, &positions, &charges, beta, r_max, n_points,
    ) {
        Ok(result) => crate::helpers::serialize_or_error(&result),
        Err(error) => crate::helpers::json_error(&error),
    }
}

/// Compute GETAWAY 3D molecular descriptors.
///
/// `bonds_json`: JSON array of `[i, j]` atom-index pairs; pass `""` to
/// perceive the bonds from the geometry.
#[wasm_bindgen]
pub fn compute_getaway(
    elements_json: &str,
    coords_flat_json: &str,
    bonds_json: &str,
    max_lag: f64,
) -> String {
    if !max_lag.is_finite() || max_lag < 1.0 || max_lag.fract() != 0.0 {
        return crate::helpers::json_error("max_lag must be an integer >= 1");
    }
    let max_lag = max_lag as usize;
    let (elements, positions) =
        match crate::helpers::parse_elements_and_positions(elements_json, coords_flat_json) {
            Ok(v) => v,
            Err(e) => return crate::helpers::json_error(&e),
        };
    let bonds = if bonds_json.is_empty() {
        crate::helpers::perceive_bonds(&elements, &positions, 0.3)
    } else {
        match serde_json::from_str::<Vec<(usize, usize)>>(bonds_json) {
            Ok(v) => v,
            Err(e) => {
                return crate::helpers::json_error(&crate::helpers::bad_json(
                    "'bonds'", bonds_json, &e,
                ))
            }
        }
    };
    match sci_form::ml::getaway::compute_getaway_checked(&elements, &positions, &bonds, max_lag) {
        Ok(result) => crate::helpers::serialize_or_error(&result),
        Err(error) => crate::helpers::json_error(&error),
    }
}

fn rmse(predictions: &[f64], targets: &[f64]) -> f64 {
    if predictions.is_empty() {
        return 0.0;
    }
    let sum: f64 = predictions
        .iter()
        .zip(targets.iter())
        .map(|(p, t)| (p - t) * (p - t))
        .sum();
    (sum / predictions.len() as f64).sqrt()
}

/// Train a Random Forest regressor and return its training-set predictions.
///
/// `features_json`: JSON array of feature vectors; `targets_json`: JSON array
/// of target values.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)]
pub fn train_random_forest(
    features_json: &str,
    targets_json: &str,
    n_trees: f64,
    max_depth: f64,
    min_samples_split: f64,
    min_samples_leaf: f64,
    sample_fraction: f64,
    seed: u64,
) -> String {
    let features: Vec<Vec<f64>> = match serde_json::from_str(features_json) {
        Ok(v) => v,
        Err(e) => {
            return crate::helpers::json_error(&crate::helpers::bad_json(
                "'features'",
                features_json,
                &e,
            ))
        }
    };
    let targets: Vec<f64> = match serde_json::from_str(targets_json) {
        Ok(v) => v,
        Err(e) => {
            return crate::helpers::json_error(&crate::helpers::bad_json(
                "'targets'",
                targets_json,
                &e,
            ))
        }
    };
    if features.len() != targets.len() {
        return crate::helpers::json_error(&format!(
            "features length {} != targets length {}",
            features.len(),
            targets.len()
        ));
    }
    let (n_trees, max_depth, min_samples_split, min_samples_leaf) = match (
        crate::helpers::nonnegative_count(n_trees, "n_trees"),
        crate::helpers::nonnegative_count(max_depth, "max_depth"),
        crate::helpers::nonnegative_count(min_samples_split, "min_samples_split"),
        crate::helpers::nonnegative_count(min_samples_leaf, "min_samples_leaf"),
    ) {
        (Ok(n_trees), Ok(max_depth), Ok(min_samples_split), Ok(min_samples_leaf)) => {
            (n_trees, max_depth, min_samples_split, min_samples_leaf)
        }
        (Err(error), _, _, _)
        | (_, Err(error), _, _)
        | (_, _, Err(error), _)
        | (_, _, _, Err(error)) => return crate::helpers::json_error(&error),
    };
    let config = sci_form::ml::advanced_models::RandomForestConfig {
        n_trees,
        tree_config: sci_form::ml::advanced_models::TreeConfig {
            max_depth,
            min_samples_split,
            min_samples_leaf,
            max_features: 0,
        },
        sample_fraction,
        seed,
    };
    let model = match sci_form::ml::advanced_models::train_random_forest_checked(
        &features, &targets, &config,
    ) {
        Ok(model) => model,
        Err(error) => return crate::helpers::json_error(&error),
    };
    let predictions: Vec<f64> = features.iter().map(|f| model.predict(f)).collect();
    crate::helpers::serialize_or_error(&serde_json::json!({
        "model_type": "random_forest",
        "n_estimators": model.n_trees,
        "n_samples": targets.len(),
        "train_rmse": rmse(&predictions, &targets),
        "predictions": predictions,
    }))
}

/// Train a Gradient Boosting regressor and return its training-set predictions.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)]
pub fn train_gradient_boosting(
    features_json: &str,
    targets_json: &str,
    n_estimators: f64,
    learning_rate: f64,
    max_depth: f64,
    min_samples_split: f64,
    min_samples_leaf: f64,
    subsample: f64,
    seed: u64,
) -> String {
    let features: Vec<Vec<f64>> = match serde_json::from_str(features_json) {
        Ok(v) => v,
        Err(e) => {
            return crate::helpers::json_error(&crate::helpers::bad_json(
                "'features'",
                features_json,
                &e,
            ))
        }
    };
    let targets: Vec<f64> = match serde_json::from_str(targets_json) {
        Ok(v) => v,
        Err(e) => {
            return crate::helpers::json_error(&crate::helpers::bad_json(
                "'targets'",
                targets_json,
                &e,
            ))
        }
    };
    if features.len() != targets.len() {
        return crate::helpers::json_error(&format!(
            "features length {} != targets length {}",
            features.len(),
            targets.len()
        ));
    }
    let (n_estimators, max_depth, min_samples_split, min_samples_leaf) = match (
        crate::helpers::nonnegative_count(n_estimators, "n_estimators"),
        crate::helpers::nonnegative_count(max_depth, "max_depth"),
        crate::helpers::nonnegative_count(min_samples_split, "min_samples_split"),
        crate::helpers::nonnegative_count(min_samples_leaf, "min_samples_leaf"),
    ) {
        (Ok(n_estimators), Ok(max_depth), Ok(min_samples_split), Ok(min_samples_leaf)) => {
            (n_estimators, max_depth, min_samples_split, min_samples_leaf)
        }
        (Err(error), _, _, _)
        | (_, Err(error), _, _)
        | (_, _, Err(error), _)
        | (_, _, _, Err(error)) => return crate::helpers::json_error(&error),
    };
    let config = sci_form::ml::advanced_models::GradientBoostingConfig {
        n_estimators,
        learning_rate,
        tree_config: sci_form::ml::advanced_models::TreeConfig {
            max_depth,
            min_samples_split,
            min_samples_leaf,
            max_features: 0,
        },
        subsample,
        seed,
    };
    let model = match sci_form::ml::advanced_models::train_gradient_boosting_checked(
        &features, &targets, &config,
    ) {
        Ok(model) => model,
        Err(error) => return crate::helpers::json_error(&error),
    };
    let predictions: Vec<f64> = features.iter().map(|f| model.predict(f)).collect();
    crate::helpers::serialize_or_error(&serde_json::json!({
        "model_type": "gradient_boosting",
        "n_estimators": model.n_estimators,
        "n_samples": targets.len(),
        "train_rmse": rmse(&predictions, &targets),
        "predictions": predictions,
    }))
}

/// Compute the Topological Polar Surface Area (TPSA) in Å².
///
/// The Ertl fragment-contribution TPSA is a topological property: it does
/// not depend on a 3D geometry.
#[wasm_bindgen]
pub fn compute_tpsa(smiles: &str) -> String {
    match sci_form::compute_tpsa_from_smiles(smiles) {
        Ok(tpsa) => crate::helpers::with_fragment_warning(
            smiles,
            format!("{{\"tpsa\":{tpsa:.6},\"unit\":\"Å²\"}}"),
        ),
        Err(e) => crate::helpers::json_error(&crate::helpers::smiles_error(&e, smiles)),
    }
}

/// Predict molecular properties with the ensemble of ML models.
///
/// Returns the consensus LogP with its uncertainty, the solubility, the
/// TPSA, the pKa estimates, the Veber rules, the BBB permeability and an
/// overall confidence score.
#[wasm_bindgen]
pub fn predict_ensemble(smiles: &str) -> String {
    match sci_form::predict_ensemble_from_smiles(smiles) {
        Ok(result) => crate::helpers::serialize_for_smiles(smiles, &result),
        Err(e) => crate::helpers::json_error(&crate::helpers::smiles_error(&e, smiles)),
    }
}
