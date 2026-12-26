//! Whether the geometry terms of the ¹H shifts lower the error, with embedded
//! conformers.
//!
//! ```text
//! cargo run --example nmr_geometry -- shifts.tsv half spectra conformers
//! ```
//!
//! `shifts.tsv` is the table of `nmr_holdout`. Only small ring compounds are
//! used. A proton counts as rigid when all conformers give it the same shift
//! within 0.06 ppm.

use petgraph::graph::NodeIndex;
use rayon::prelude::*;
use sci_form_spectroscopy::graph::{BondOrder, Molecule};
use sci_form_spectroscopy::nmr::{predict_chemical_shifts_with_conditions, ShiftConditions};
use std::collections::BTreeMap;

struct Row {
    aromatic: bool,
    rigid: bool,
    /// Error of the graph rules alone.
    graph: f64,
    /// Error with the geometry terms, averaged over the conformers.
    geometry: f64,
}

fn compare(smiles: &str, pairs: &str, conformers: u64) -> Option<Vec<Row>> {
    let mol = Molecule::from_smiles(smiles).ok()?;
    let perceived = sci_form_core::rings::perceived_aromaticity(&mol);
    let bonds = &perceived.as_ref().unwrap_or(&mol).graph;
    let aromatic = bonds.edge_weights().any(|b| b.order == BondOrder::Aromatic);

    let shifts = |conditions: &ShiftConditions| {
        let result = predict_chemical_shifts_with_conditions(&mol, conditions).ok()?;
        let pairs = result.h_shifts.iter().map(|s| (s.atom_index, s.shift_ppm));
        Some(pairs.collect::<BTreeMap<usize, f64>>())
    };
    let plain = shifts(&ShiftConditions::default())?;
    let shaped: Vec<BTreeMap<usize, f64>> = (0..conformers)
        .map(|seed| sci_form_conformer::embed(smiles, seed))
        .filter(|shape| shape.error.is_none())
        .filter_map(|shape| {
            let positions = shape.coords.chunks(3).map(|c| [c[0], c[1], c[2]]);
            shifts(&ShiftConditions {
                positions: Some(positions.collect()),
                ..Default::default()
            })
        })
        .collect();
    if shaped.is_empty() {
        return None;
    }

    let mut measured: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for (atom, ppm) in pairs.split(',').filter_map(|p| p.split_once(':')) {
        let ppm = ppm.parse().ok()?;
        measured.entry(atom.parse().ok()?).or_default().push(ppm);
    }
    let mut rows = Vec::new();
    for (atom, values) in measured {
        let atom = NodeIndex::new(atom);
        let own: Vec<usize> = mol
            .graph
            .neighbors(atom)
            .filter(|&n| mol.graph[n].element == 1)
            .map(|n| n.index())
            .collect();
        if mol.graph[atom].element != 6 || own.is_empty() {
            continue;
        }
        let mean =
            |of: &BTreeMap<usize, f64>| own.iter().map(|h| of[h]).sum::<f64>() / own.len() as f64;
        let same = |h: &usize| shaped.iter().all(|s| (s[h] - shaped[0][h]).abs() < 0.06);
        let reference = values.iter().sum::<f64>() / values.len() as f64;
        let average = shaped.iter().map(mean).sum::<f64>() / shaped.len() as f64;
        rows.push(Row {
            aromatic,
            rigid: own.iter().all(same),
            graph: mean(&plain) - reference,
            geometry: average - reference,
        });
    }
    Some(rows)
}

fn report(name: &str, rows: &[Row], keep: impl Fn(&Row) -> bool) {
    let kept: Vec<&Row> = rows.iter().filter(|r| keep(r)).collect();
    let mean = |pick: fn(&Row) -> f64| {
        kept.iter().map(|r| pick(r).abs()).sum::<f64>() / kept.len().max(1) as f64
    };
    println!(
        "{name:34} n {:6}  graph {:.3}  with geometry {:.3}",
        kept.len(),
        mean(|r| r.graph),
        mean(|r| r.geometry)
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path, half, spectra, conformers] = &args[..] else {
        panic!("usage: nmr_geometry shifts.tsv half spectra conformers");
    };
    let spectra: usize = spectra.parse().expect("number of spectra");
    let conformers: u64 = conformers.parse().expect("number of conformers");
    let text = std::fs::read_to_string(path).expect("readable TSV");
    let records: Vec<(&str, &str)> = text
        .lines()
        .filter_map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let [set, _, "1H", _, smiles, pairs] = fields[..] else {
                return None;
            };
            let small_ring = !smiles.contains('.') && smiles.contains('1') && smiles.len() < 45;
            (set == half && small_ring).then_some((smiles, pairs))
        })
        .collect();
    let rows: Vec<Row> = records
        .par_iter()
        .step_by((records.len() / spectra).max(1))
        .flat_map_iter(|(smiles, pairs)| compare(smiles, pairs, conformers).unwrap_or_default())
        .collect();

    report("all C-H", &rows, |_| true);
    for rigid in [true, false] {
        println!("rigid: {rigid}");
        for (aromatic, kind) in [(false, "no aromatic ring"), (true, "aromatic ring")] {
            let group = |r: &Row| r.aromatic == aromatic && r.rigid == rigid;
            report(&format!("{kind}, shielded"), &rows, |r| {
                group(r) && r.geometry - r.graph < -0.05
            });
            report(&format!("{kind}, deshielded"), &rows, |r| {
                group(r) && r.geometry - r.graph > 0.05
            });
        }
    }
}
