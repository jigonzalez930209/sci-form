//! Error of the graph-based NMR shifts against an external set of spectra.
//!
//! ```text
//! cargo run --example nmr_holdout -- shifts.tsv [half] [nucleus] [worst N] [database half]
//! ```
//!
//! With a database half, those spectra become a `HoseDatabase` that is used on
//! the other ones.
//!
//! `shifts.tsv` is written by `scripts/validation/nmrshiftdb_to_tsv.py`. Each
//! line holds: half (`A` or `B`), record id, nucleus, solvent, SMILES and
//! `atom:ppm` pairs, with atoms counted in SMILES order. ¹H shifts are listed
//! on the atom that carries the hydrogens and compared with their mean.

use petgraph::graph::NodeIndex;
use sci_form_spectroscopy::graph::Molecule;
use sci_form_spectroscopy::nmr::{
    hose::generate_hose_codes, predict_chemical_shifts_for_nucleus, HoseDatabase, NmrNucleus,
};
use std::collections::BTreeMap;

struct Spectrum<'a> {
    set: &'a str,
    id: &'a str,
    label: &'a str,
    smiles: &'a str,
    nucleus: NmrNucleus,
    mol: Molecule,
    /// Observed atoms (for ¹H, all hydrogens of the listed atom) and mean shift.
    signals: Vec<(usize, Vec<usize>, f64)>,
}

fn parse(line: &str) -> Option<Spectrum<'_>> {
    let fields: Vec<&str> = line.split('\t').collect();
    let [set, id, label, _solvent, smiles, pairs] = fields[..] else {
        return None;
    };
    // Only the largest fragment would be kept, and with it other atom numbers.
    if smiles.contains('.') {
        return None;
    }
    let nucleus = NmrNucleus::parse(label).ok()?;
    let mol = Molecule::from_smiles(smiles).ok()?;
    let mut measured: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    for (atom, ppm) in pairs.split(',').filter_map(|p| p.split_once(':')) {
        if let (Ok(atom), Ok(ppm)) = (atom.parse(), ppm.parse()) {
            measured.entry(atom).or_default().push(ppm);
        }
    }
    let element = |a: NodeIndex| mol.graph[a].element;
    let signals = measured
        .into_iter()
        .filter(|&(atom, _)| atom < mol.graph.node_count())
        .filter_map(|(atom, values)| {
            let index = NodeIndex::new(atom);
            let atoms: Vec<usize> = if element(index) == nucleus.atomic_number() {
                vec![atom]
            } else if nucleus == NmrNucleus::H1 {
                mol.graph
                    .neighbors(index)
                    .filter(|&n| element(n) == 1)
                    .map(|n| n.index())
                    .collect()
            } else {
                Vec::new()
            };
            let mean = values.iter().sum::<f64>() / values.len() as f64;
            (!atoms.is_empty()).then_some((atom, atoms, mean))
        })
        .collect();
    Some(Spectrum {
        set,
        id,
        label,
        smiles,
        nucleus,
        mol,
        signals,
    })
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let path = args
        .first()
        .expect("usage: nmr_holdout shifts.tsv [half] [nucleus] [worst N] [database half]");
    let half = args.get(1).map_or("AB", String::as_str);
    let only = args.get(2).map_or("all", String::as_str);
    let worst: usize = args
        .get(3)
        .map_or(0, |n| n.parse().expect("worst N is a number"));
    let database_half = args.get(4).map(String::as_str);

    let text = std::fs::read_to_string(path).expect("readable TSV");
    let wanted = |line: &&str| only == "all" || line.split('\t').nth(2) == Some(only);
    let lines = text.lines().filter(wanted).count();
    let spectra: Vec<Spectrum> = text.lines().filter(wanted).filter_map(parse).collect();

    let database = database_half.map(|half| {
        let assigned: Vec<(&Molecule, Vec<(usize, f64)>)> = spectra
            .iter()
            .filter(|s| half.contains(s.set))
            .map(|s| {
                let pairs = s.signals.iter();
                let pairs = pairs.flat_map(|(_, atoms, ppm)| atoms.iter().map(move |&a| (a, *ppm)));
                (&s.mol, pairs.collect())
            })
            .collect();
        HoseDatabase::from_assigned_shifts(assigned.iter().map(|(m, v)| (*m, v.as_slice())))
    });

    let mut errors: BTreeMap<(&str, String), Vec<f64>> = BTreeMap::new();
    let mut misses: Vec<(f64, String)> = Vec::new();
    for s in spectra.iter().filter(|s| half.contains(s.set)) {
        let shifts = predict_chemical_shifts_for_nucleus(&s.mol, s.nucleus);
        let codes = (database.is_some() || worst > 0).then(|| {
            let perceived = sci_form_core::rings::perceived_aromaticity(&s.mol);
            generate_hose_codes(perceived.as_ref().unwrap_or(&s.mol), 5)
        });
        for (atom, atoms, reference) in &s.signals {
            let mut sum = 0.0;
            let mut environment = String::new();
            for shift in shifts.iter().filter(|p| atoms.contains(&p.atom_index)) {
                let hit = database
                    .as_ref()
                    .zip(codes.as_ref())
                    .and_then(|(db, codes)| {
                        db.lookup(&codes[shift.atom_index], s.nucleus.atomic_number())
                    });
                (sum, environment) = match hit {
                    Some(hit) => (sum + hit.shift_ppm, format!("spheres_{}", hit.match_radius)),
                    None => (sum + shift.shift_ppm, shift.environment.clone()),
                };
            }
            let value = sum / atoms.len() as f64;
            let error = value - reference;
            errors
                .entry((s.label, "(all)".into()))
                .or_default()
                .push(error);
            errors
                .entry((s.label, environment.clone()))
                .or_default()
                .push(error);
            if worst > 0 {
                misses.push((
                    error,
                    format!(
                        "{error:8.1}  pred {value:8.1}  exp {reference:8.1}  {environment:22} {} atom {atom:3} id {} {}",
                        codes.as_ref().map_or("", |c| c[atoms[0]].full_code.as_str()),
                        s.id, s.smiles
                    ),
                ));
            }
        }
    }
    println!(
        "{:5} {:28} {:>7} {:>8} {:>8} {:>8} {:>8}",
        "", "environment", "n", "bias", "median", "mean", "p90"
    );
    for ((label, environment), list) in &errors {
        let mut size: Vec<f64> = list.iter().map(|e| e.abs()).collect();
        size.sort_by(f64::total_cmp);
        let n = size.len();
        println!(
            "{label:5} {environment:28} {n:7} {:8.2} {:8.2} {:8.2} {:8.2}",
            list.iter().sum::<f64>() / n as f64,
            size[n / 2],
            size.iter().sum::<f64>() / n as f64,
            size[(n * 9 / 10).min(n - 1)],
        );
    }
    println!(
        "skipped {} spectra (several fragments, or not parsed)",
        lines - spectra.len()
    );
    misses.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
    for (_, line) in misses.iter().take(worst) {
        println!("{line}");
    }
}
