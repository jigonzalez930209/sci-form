//! Embed, batch, parse, info, charges, uff, rmsd command handlers.

use crate::format::{fail, format_sdf, format_xyz};
use std::io::{self, BufRead, BufReader, Write};
use std::time::Instant;

/// Molecules per streaming batch (bounded memory for large inputs).
const BATCH_CHUNK: usize = 512;

pub fn cmd_embed(smiles: &str, seed: u64, format: &str) {
    let result = sci_form::embed(smiles, seed);
    // A failed embed exits with a non-zero status and prints the reason on
    // stderr; it never prints a result object that looks successful
    // (blocker C-M4).
    if let Some(ref e) = result.error {
        fail(format!(
            "Embedding failed for SMILES '{}': {}",
            crate::format::truncate(smiles, 120),
            e
        ));
    }
    match format {
        "xyz" => print!("{}", format_xyz(&result)),
        "sdf" => print!("{}", format_sdf(&result)),
        _ => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
    }
}

/// Batch-process SMILES in fixed-size chunks, streaming results as they are
/// produced instead of materializing the whole input and output first.
pub fn cmd_batch(
    input: Option<String>,
    output: Option<String>,
    seed: u64,
    threads: usize,
    format: &str,
) {
    let source_label = input.as_deref().unwrap_or("stdin").to_string();
    let reader: Box<dyn BufRead> = match input {
        Some(path) => {
            let file = std::fs::File::open(&path).unwrap_or_else(|e| {
                eprintln!("Error reading {}: {}", path, e);
                std::process::exit(1);
            });
            Box::new(BufReader::new(file))
        }
        None => Box::new(io::stdin().lock()),
    };

    #[cfg(not(feature = "parallel"))]
    if threads > 1 {
        eprintln!(
            "Warning: --threads {} requested but binary was compiled without 'parallel' feature. \
             Running single-threaded.",
            threads
        );
    }

    eprintln!(
        "Processing molecules from {} ({} threads)...",
        source_label,
        if threads == 0 {
            "auto".to_string()
        } else {
            threads.to_string()
        }
    );

    let mut writer: Box<dyn Write> = match output {
        Some(path) => Box::new(std::fs::File::create(&path).unwrap_or_else(|e| {
            eprintln!("Error creating {}: {}", path, e);
            std::process::exit(1);
        })),
        None => Box::new(io::stdout().lock()),
    };

    let config = sci_form::ConformerConfig {
        seed,
        num_threads: threads,
    };
    let start = Instant::now();
    let json = !matches!(format, "xyz" | "sdf");
    let mut first_json = true;
    if json {
        writer.write_all(b"[").unwrap();
    }

    let mut total = 0usize;
    let mut ok = 0usize;
    let mut fail = 0usize;
    let mut chunk: Vec<String> = Vec::with_capacity(BATCH_CHUNK);

    let flush_chunk = |chunk: &mut Vec<String>,
                       writer: &mut dyn Write,
                       total: &mut usize,
                       ok: &mut usize,
                       fail: &mut usize,
                       first_json: &mut bool| {
        if chunk.is_empty() {
            return;
        }
        let smiles_refs: Vec<&str> = chunk.iter().map(|s| s.as_str()).collect();
        crate::print_fragment_warnings(smiles_refs.iter().copied());
        let results = match sci_form::embed_batch(&smiles_refs, &config) {
            Ok(v) => v,
            Err(e) => {
                eprintln!("batch failed: {e}");
                *fail += chunk.len();
                return;
            }
        };
        for r in &results {
            if r.error.is_none() {
                *ok += 1;
            } else {
                *fail += 1;
            }
        }
        *total += results.len();
        match format {
            "xyz" => {
                for r in &results {
                    write!(writer, "{}", format_xyz(r)).unwrap();
                }
            }
            "sdf" => {
                for r in &results {
                    write!(writer, "{}", format_sdf(r)).unwrap();
                }
            }
            _ => {
                for r in &results {
                    if !*first_json {
                        writer.write_all(b",").unwrap();
                    }
                    *first_json = false;
                    write!(writer, "{}", serde_json::to_string(r).unwrap()).unwrap();
                }
            }
        }
        writer.flush().unwrap();
        chunk.clear();
    };

    for line in reader.lines() {
        let line = match line {
            Ok(l) => l,
            Err(e) => {
                eprintln!("Error reading input: {}", e);
                break;
            }
        };
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        chunk.push(trimmed.to_string());
        if chunk.len() >= BATCH_CHUNK {
            flush_chunk(
                &mut chunk,
                &mut *writer,
                &mut total,
                &mut ok,
                &mut fail,
                &mut first_json,
            );
        }
    }
    flush_chunk(
        &mut chunk,
        &mut *writer,
        &mut total,
        &mut ok,
        &mut fail,
        &mut first_json,
    );
    if json {
        writer.write_all(b"]\n").unwrap();
        writer.flush().unwrap();
    }

    let elapsed = start.elapsed();
    let avg_ms = if total > 0 {
        elapsed.as_secs_f64() * 1000.0 / total as f64
    } else {
        0.0
    };
    eprintln!(
        "Done: {}/{} OK, {} failed, {:.1}s total ({:.1} ms/mol)",
        ok,
        total,
        fail,
        elapsed.as_secs_f64(),
        avg_ms
    );
    if fail > 0 {
        std::process::exit(1);
    }
}

pub fn cmd_parse(smiles: &str) {
    match sci_form::parse(smiles) {
        Ok(mol) => {
            let n = mol.graph.node_count();
            let nb = mol.graph.edge_count();
            println!("Atoms: {}, Bonds: {}", n, nb);
            for i in 0..n {
                let idx = sci_form::graph::NodeIndex::new(i);
                let atom = &mol.graph[idx];
                println!(
                    "  {:3}: elem={:2} hyb={:?} charge={} h={}",
                    i, atom.element, atom.hybridization, atom.formal_charge, atom.explicit_h
                );
            }
        }
        Err(e) => {
            eprintln!("Parse error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_info() {
    println!("{}", sci_form::version());
    println!("Features: ETKDG distance geometry, CSD torsion patterns, SMARTS matching");
    println!(
        "  EHT, PM3, xTB, GFN1, GFN2, HF-3c, ANI, PBE0 DFT, MP2, QM/MM,\n   charges, SASA, ESP, DOS, MMFF94, UFF, stereochemistry, solvation, SSSR,\n   ECFP, Tanimoto, NMR, IR, UV-Vis, Raman, VCD, ROA, XPS, EPR, cells, MOFs,\n   GCMC adsorption, reaction networks, kMC, metadynamics, OPES, replica exchange,\n   active learning"
    );
    println!("Formats: JSON, XYZ, SDF");
    println!("Bindings: CLI, Python (PyO3), TypeScript (WASM)");
}

pub fn cmd_charges(smiles: &str) {
    match sci_form::compute_charges(smiles) {
        Ok(result) => println!("{}", serde_json::to_string_pretty(&result).unwrap()),
        Err(e) => {
            eprintln!("Charges error: {}", e);
            std::process::exit(1);
        }
    }
}

pub fn cmd_uff(smiles: &str, coords: &str) {
    let flat: Vec<f64> = serde_json::from_str(coords).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'coords'", coords, &e));
    });
    match sci_form::compute_uff_energy(smiles, &flat) {
        Ok(energy) => println!("{{\"energy\":{:.6},\"unit\":\"kcal/mol\"}}", energy),
        Err(e) => {
            eprintln!("UFF error: {}", e);
            std::process::exit(1);
        }
    }
}

/// Compute the RMSD between two coordinate sets after a Kabsch alignment.
///
/// A length mismatch (or a length that is not a multiple of 3) is an error:
/// the command prints a message on stderr and exits with a non-zero status.
/// A `NaN` RMSD is never printed, because it is not valid JSON
/// (blocker C-C4).
pub fn cmd_rmsd(coords: &str, reference: &str) {
    let c: Vec<f64> = serde_json::from_str(coords).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'coords'", coords, &e));
    });
    let r: Vec<f64> = serde_json::from_str(reference).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'reference'", reference, &e));
    });
    match sci_form::alignment::try_align_coordinates(&c, &r) {
        Ok(result) => println!(
            "{{\"rmsd\":{:.6},\"rotation\":{:?}}}",
            result.rmsd, result.rotation
        ),
        Err(e) => fail(e),
    }
}

/// Generate a diverse conformer ensemble and cluster it by Butina RMSD.
pub fn cmd_embed_diverse(smiles: &str, n_conformers: usize, rmsd_cutoff: f64, base_seed: u64) {
    if n_conformers == 0 {
        fail("--n-conformers must be >= 1");
    }
    if !rmsd_cutoff.is_finite() || rmsd_cutoff <= 0.0 {
        fail("--rmsd-cutoff must be finite and > 0");
    }
    let results = sci_form::embed_diverse(smiles, n_conformers, rmsd_cutoff, base_seed);
    if results.is_empty() {
        fail("embed-diverse produced no conformers");
    }
    if results.iter().all(|result| result.error.is_some()) {
        let error = results[0]
            .error
            .clone()
            .unwrap_or_else(|| "unknown embedding error".to_string());
        fail(format!("Embed-diverse error: {error}"));
    }
    println!("{}", serde_json::to_string_pretty(&results).unwrap());
}

/// Print the canonical SMILES representation of a molecule.
pub fn cmd_canonical_smiles(smiles: &str) {
    match sci_form::to_canonical_smiles(smiles) {
        Ok(s) => println!("{}", s),
        Err(e) => {
            eprintln!("Canonical SMILES error: {}", e);
            std::process::exit(1);
        }
    }
}

/// Filter a conformer ensemble to keep only the diverse cluster centroids.
pub fn cmd_filter_diverse(conformers: &str, rmsd_cutoff: f64) {
    let list: Vec<Vec<f64>> = serde_json::from_str(conformers).unwrap_or_else(|e| {
        fail(crate::format::bad_json("'conformers'", conformers, &e));
    });
    if list.is_empty() {
        fail("filter-diverse requires at least one conformer");
    }
    if !rmsd_cutoff.is_finite() || rmsd_cutoff <= 0.0 {
        fail("--rmsd-cutoff must be finite and > 0");
    }
    let length = list[0].len();
    if length == 0 || !length.is_multiple_of(3) {
        fail("each conformer must be a non-empty flat xyz array (length multiple of 3)");
    }
    if list.iter().any(|conformer| conformer.len() != length) {
        fail("all conformers must have the same number of coordinates");
    }
    let indices = sci_form::clustering::filter_diverse_conformers(&list, rmsd_cutoff);
    println!("{}", serde_json::to_string_pretty(&indices).unwrap());
}
