# Conformer ensembles and diversity

`embed_diverse` runs several independent embeddings with consecutive seeds and
keeps one representative per Butina RMSD cluster. It is the cheapest way to
answer "what conformers exist?" without a full force-field search.

## Pipeline

```mermaid
flowchart LR
    A[SMILES] --> B[Seed base..base+n-1]
    B --> C[N independent embeddings]
    C --> D{Any success?}
    D -- no --> E[Return error records]
    D -- yes --> F[Pairwise Kabsch RMSD]
    F --> G[Butina neighbour lists]
    G --> H[Cluster centroids]
    H --> I[Diverse ensemble]
```

## Seeds and attempts

`n_conformers` is the number of attempts, not a promise of that many output
conformers. Seeds are `base_seed .. base_seed + n_conformers - 1`, so the same
`(smiles, n_conformers, rmsd_cutoff, base_seed)` is reproducible.

If every attempt fails (invalid SMILES, unsupported element), the error
records are returned instead of an empty vector. The CLI turns an all-error
result into exit code 1.

## Butina clustering

1. Compute the Kabsch RMSD between every pair of successful conformers.
2. Build each conformer's neighbour list with `RMSD <= cutoff` (self included).
3. Select the conformer with the most neighbours as a centroid, remove its
   neighbours, and repeat.
4. Return the centroid coordinates in cluster order.

The cutoff is a real distance in Å and must be finite and positive. `0` would
make every conformer its own singleton cluster and is rejected by the CLI.

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `sci-form embed-diverse "<SMILES>" --n-conformers 10 --rmsd-cutoff 1.0 --base-seed 42` |
| CLI | `sci-form filter-diverse '<coords-json>' --rmsd-cutoff 1.0` |
| Rust | `sci_form::embed_diverse(smiles, n, cutoff, seed)` |
| Python | `sci_form.embed_diverse(smiles, n_conformers, rmsd_cutoff, base_seed)` |
| WASM | `embed_diverse(smiles, n_conformers, rmsd_cutoff, base_seed)` |

## Validation

- Same base seed reproduces the same coordinates; a different base seed
  changes them.
- Ethanol with two attempts returns one or two centroids, each with nine atoms
  and no error.
- An invalid SMILES returns one error record per attempt; the CLI exits 1.
- `n_conformers = 0` and non-positive cutoffs are rejected by the CLI.
