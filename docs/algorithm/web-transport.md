# Web Data Transport and Parallelism

sci-form includes a transport layer for efficient data transfer between WASM modules and the browser, avoiding JSON serialization overhead for large datasets.

## Arrow Columnar Layout

<SvgDiagram src="/svg/transport-arrow.svg" alt="One water ConformerResult as JSON versus the five typed columns of a RecordBatch." />

### Why Columnar?

| Approach | Serialization | Memory Layout | GPU Transfer |
|----------|---------------|---------------|-------------|
| JSON rows | Parse each field | Scattered | Requires copy+repack |
| Arrow columns | Zero-copy possible | Contiguous typed arrays | Direct `Float32Array` handoff |

### RecordBatch Structure

A `RecordBatch` organizes data into typed columns:

```rust
pub struct RecordBatch {
    pub num_rows: usize,
    pub schema: Vec<ColumnSchema>,      // name, dtype, shape
    pub float_columns: Vec<Float64Column>,
    pub int_columns: Vec<Int32Column>,
    pub uint8_columns: Vec<Uint8Column>,
}

pub struct Float64Column { pub name: String, pub values: Vec<f64>, pub shape: Vec<usize> }
pub struct Int32Column   { pub name: String, pub values: Vec<i32>, pub shape: Vec<usize> }
pub struct Uint8Column   { pub name: String, pub values: Vec<u8>,  pub shape: Vec<usize> }
```

`num_rows` counts the batch's primary rows (conformers, energy points, or grid
cells depending on the pack function). Flattened payload columns record their
own leading dimension in `shape`; for `pack_conformers` that dimension is the
total number of atoms.

### Pack Functions

**Conformer data**:
```rust
let batch = pack_conformers(&conformer_results)?;
// num_rows = number of conformers (one row each, success = 0 on failure)
// success (i32), num_atoms (i32), time_ms (f64)
// coords (f64, shape [total_atoms, 3]), elements (u8, shape [total_atoms])
```

A result whose `num_atoms` disagrees with `coords.len() / 3` or
`elements.len()` returns `SciFormError::Validation`; the packer never drops
rows silently.

**ESP grid**:
```rust
let batch = pack_esp_grid(&esp_grid);
// num_rows = nx * ny * nz (one row per voxel)
// values (f64, shape [nx, ny, nz]), origin (f64, [3]), dims (i32, [3])
```

**DOS data**:
```rust
let batch = pack_dos(&dos_result);
// num_rows = number of energy points
// energies (f64), total_dos (f64), pdos (f64, shape [n_atoms, n_points])
```

## Chunked Streaming

<SvgDiagram src="/svg/transport-chunked.svg" alt="A 2912-value ESP grid streamed in three chunks, and 200 SMILES split into two contiguous 100-item chunks then merged by task id." />

### ChunkedIterator

For large datasets that shouldn't be sent as a single allocation, `ChunkedIterator` lazily yields fixed-size slices:

```rust
pub struct ChunkedIterator {
    data: Vec<f64>,
    chunk_size: usize,
    position: usize,
    total_chunks: usize,
    kind: ChunkKind,
}

impl Iterator for ChunkedIterator {
    type Item = DataChunk;
    // yields DataChunk { index, total, kind, values, count }
}
```

The chunking helpers are currently **Rust-only**; they are not exported by
the Python or WASM bindings.

### Chunk Functions

**ESP grid chunking**:
$$
N_{\text{chunks}} = \lceil N_{\text{values}} / \text{chunk\_size} \rceil
$$

```rust
let chunks = chunk_esp_grid(&esp_grid, 10000);
for chunk in chunks {
    // Send chunk.values to GPU or Web Worker
}
```

**Coordinate chunking** (3 values per atom):
```rust
let chunks = chunk_coordinates(&positions, 1000);
// Each chunk has up to 1000 atoms (3000 f64 values)
```

## Web Worker Split/Merge

### Task Distribution

`split_batch` divides the SMILES list into contiguous chunks:

```rust
let tasks = split_batch(&smiles_list, n_workers, seed);
// Each WorkerTask has: id, kind, smiles subset, params
```

Each task is capped at 10,000 SMILES, so the effective worker count is
`min(n, max(n_workers, ceil(n / 10_000), 1))`; the chunk size is
`ceil(n / effective_workers)`.

### Worker Estimation

The heuristic worker count is:

$$
n_{\text{workers}} = \min\left(8, \; \text{max\_workers}, \; \max\left(1, \left\lfloor \frac{n_{\text{items}}}{100} \right\rfloor\right)\right)
$$

At least 1 worker, never more than 8 or `max_workers` (typically
`navigator.hardwareConcurrency`). `estimate_workers(200, 8)` therefore returns
2, not 4.

### Result Merging

After workers complete, merge results ordered by task ID:

```rust
let merged = merge_results(worker_results);
// Sorted by task_id, preserves original ordering
```

## API

### WASM

```typescript
import { embed, pack_batch_arrow, split_worker_tasks, estimate_workers } from 'sci-form';

// `embed` returns a JSON conformer result; pack an array of those results.
const batch = JSON.parse(pack_batch_arrow(JSON.stringify([JSON.parse(embed('CCO', 42))])));

// Distribute work across Web Workers
const nWorkers = estimate_workers(smiles.length, navigator.hardwareConcurrency);
const tasks = JSON.parse(split_worker_tasks(JSON.stringify(smiles), nWorkers, 42));

// Each worker processes its task subset
for (const task of tasks) {
    worker.postMessage(task);
}
```

### Python

```python
import sci_form

# Embed first, then pack the results.
results = [sci_form.embed(smiles, seed=42) for smiles in ["CCO", "c1ccccc1"]]
batch = sci_form.pack_conformers(results)
print(batch.num_columns)  # 5
print(batch.num_rows)     # 2 conformers
print(len(batch.float_data["coords"]))  # 3 * total atoms

# Estimate parallelism
n = sci_form.estimate_workers(10000, 8)  # -> 8

# Split work
tasks = sci_form.split_worker_tasks(smiles_list, n, 42)
```

## Performance Considerations

| Data Size | Recommended Approach |
|-----------|---------------------|
| < 1 MB | Direct JSON or single RecordBatch |
| 1–50 MB | Chunked streaming (avoid single allocation) |
| > 50 MB | Web Workers + chunked streaming |

The Rust layout uses contiguous typed buffers. The WASM `pack_conformers` /
`pack_batch_arrow` binding currently serialises the batch as JSON, so browser
callers pay JSON encoding for that call; use the chunking helpers from Rust
when a typed handoff is required.
