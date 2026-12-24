# Electrostatic Potential (ESP) Maps

The electrostatic potential (ESP) describes the electric potential energy a unit positive test charge would experience at each point in space around a molecule. sci-form generates ESP maps on 3D voxel grids.

## ESP Grid Generation

<SvgDiagram src="/svg/esp-grid.svg" alt="Electrostatic potential of water from sci-form Mulliken charges on one slice of its grid, red negative and blue positive." />

### Coulomb Potential Formula

At each grid point $\vec{r}$, the ESP is the sum of Coulomb contributions from all atoms:

$$
\Phi(\vec{r}) = \sum_A \frac{q_A}{|\vec{r} - \vec{R}_A|}
$$

where:
- $q_A$ is the **Mulliken valence charge** of atom $A$ from EHT population
  analysis (not the full nuclear charge plus all electrons)
- $\vec{R}_A$ is the position of atom $A$
- $|\vec{r} - \vec{R}_A|$ is the distance from the grid point to atom $A$

This is a point-charge approximation to the density-based ESP. It is exact for
the point-charge model and agrees with a PySCF density ESP in the far field
(F78), but it is not a near-nucleus density-parity method. The `1/r`
singularity is clamped at a minimum distance of 0.1 Å.

### Grid Construction

The 3D grid is built from the molecular bounding box:

1. **Bounding box**: Find min/max atomic coordinates along each axis
2. **Padding**: Extend by a padding distance (default 3.0 Å) in all directions
3. **Spacing**: Place grid points at regular intervals (default 0.5 Å)
4. **Dimensions**: $N_x \times N_y \times N_z$ grid points

$$
N_i = \left\lceil \frac{(\text{max}_i - \text{min}_i) + 2 \cdot \text{padding}}{\text{spacing}} \right\rceil + 1
$$

Configurations whose `Nx × Ny × Nz` exceeds `2^30` points are rejected instead
of exhausting memory.

### ESP Data Structure

```rust
pub struct EspGrid {
    pub origin: [f64; 3],  // grid corner (Å)
    pub spacing: f64,      // grid spacing (Å)
    pub dims: [usize; 3],  // (Nx, Ny, Nz)
    pub values: Vec<f64>,  // Nx × Ny × Nz ESP values (Hartree/e)
}
```

## Explicit grid configuration

The Rust entry point `compute_esp_with_config(elements, positions, config)` takes
an explicit `EspGridConfig`:

```rust
use sci_form::esp::{EspGridConfig, DEFAULT_ESP_MIN_DISTANCE};

let grid = sci_form::compute_esp_with_config(
    &elements,
    &positions,
    EspGridConfig {
        spacing: 0.5,
        padding: 2.0,
        min_distance: DEFAULT_ESP_MIN_DISTANCE,
    },
)?;
```

- `spacing` must be finite and > 0 Å;
- `padding` must be finite and >= 0 Å;
- `min_distance` must be finite and > 0 Å; it clamps the `1/r` singularity at
  each nucleus.

`compute_esp` is the convenience wrapper with the default `min_distance`. The
CLI and Python/WASM grid wrappers expose `spacing`/`padding` but not the
`min_distance` field; use the Rust config for that control. Config metadata is
validated before the EHT population solve, and the grid size is capped at
`2^30` points.

## Parallel Grid Evaluation

The full 3D grid can involve millions of points. sci-form evaluates grid points in parallel using **Rayon** when the `parallel` feature is enabled:

```rust
// Serial (default)
let grid = compute_esp_grid(&elements, &positions, &charges, 0.5, 3.0);

// Parallel (requires feature = "parallel")
let grid = compute_esp_grid_parallel(&elements, &positions, &charges, 0.5, 3.0);
```

The parallel version partitions grid points into chunks across all available threads, giving near-linear speedup on multi-core systems.

## Color Mapping

ESP values are mapped to an RGB color scale using `esp_color_map(value, range)`:

$$
t = \text{clamp}\!\left(\frac{\Phi}{R}, -1, +1\right)
$$

$$
\text{RGB} = \begin{cases}
(255,\ (1+t)\cdot 255,\ (1+t)\cdot 255) & \text{if } t < 0 \quad (\text{red, nucleophilic}) \\
((1-t)\cdot 255,\ (1-t)\cdot 255,\ 255) & \text{if } t \geq 0 \quad (\text{blue, electrophilic}) \\
\end{cases}
$$

where $R$ is the saturation range (values beyond ±$R$ map to full red or full blue).

| ESP Value | Color | Chemical Meaning |
|-----------|-------|------------------|
| $\Phi \ll 0$ | Deep red | Strongly electron-rich, nucleophilic site |
| $\Phi < 0$ | Light red → white | Mildly electron-rich |
| $\Phi \approx 0$ | White | Neutral region |
| $\Phi > 0$ | Light blue → white | Mildly electron-poor |
| $\Phi \gg 0$ | Deep blue | Strongly electron-poor, electrophilic site |

The full grid can be converted to an RGB byte array:

```rust
use sci_form::esp::esp_grid_to_colors;

let colors = esp_grid_to_colors(&grid, 0.05); // range = 0.05 Hartree/e
// returns Vec<u8> of length 3 × Nx × Ny × Nz  (r,g,b per point)
```

## Gaussian Cube Format

sci-form supports import/export of the `.cube` file format for interoperability with Gaussian, PySCF, and visualization tools.

### Cube File Structure

```
Title line 1
Title line 2
N_atoms  origin_x  origin_y  origin_z
N_x  dx_x  dx_y  dx_z
N_y  dy_x  dy_y  dy_z
N_z  dz_x  dz_y  dz_z
Z_1  charge_1  x_1  y_1  z_1
...
value_1  value_2  value_3  ...  (Nx × Ny × Nz float values)
```

Units in cube files are **Bohr** (1 Bohr = 0.529177 Å).

## API

### Rust

```rust
use sci_form::compute_esp;
use sci_form::esp::export_cube;

let grid = compute_esp(&elements, &positions, 0.5, 3.0)?;
// grid.values: Vec<f64> — ESP at each grid point (Hartree/e)
// grid.dims: [usize; 3] — grid dimensions

let mut cube = Vec::new();
export_cube(&mut cube, &elements, &positions, &grid)?;
```

### CLI

```bash
sci-form esp "[8,1,1]" "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]" --spacing 0.5 --padding 3.0
# JSON with grid metadata and values
```

### Python

```python
import sci_form
grid = sci_form.compute_esp_grid([8, 1, 1], coords, spacing=0.5, padding=3.0)
print(grid.dims)        # (Nx, Ny, Nz)
print(len(grid.values)) # Nx * Ny * Nz
# `.cube` export lives on the Rust side (`export_cube`), not on this object.
```

### WASM

```typescript
const grid = JSON.parse(compute_esp(elementsJson, coordsJson, 0.5, 3.0));
// grid.values, grid.dims, grid.origin, grid.spacing

const info = JSON.parse(compute_esp_grid_info(elementsJson, coordsJson, 0.5, 3.0));
// {origin, spacing, dims} — same validated metadata, without values

const values = compute_esp_grid_typed(elementsJson, coordsJson, 0.5, 3.0);
// Float64Array; length 0 when the arguments are invalid
```

`compute_esp`, `compute_esp_grid_info` and the Python wrappers reject the same
invalid spacing, padding, geometry, atomic numbers (`1..=118`) and
oversized-grid configurations. The
typed WASM entry point cannot return an error object: it returns an empty
`Float64Array` on failure, so call `compute_esp_grid_info` first when the
reason matters.

## Measured example

Water (`[8,1,1]`, `spacing=0.5 Å`, `padding=2.0 Å`) gives:

```text
dims = [12, 11, 9]  (1188 points)
origin = [-2.239987, -2.0, -2.0] Å
first value = -0.01732937014880641 Hartree/e
minimum = -1.4954640777633044 Hartree/e
maximum =  2.0254684020148606 Hartree/e
```

The Python default padding (3.0 Å) gives `[16, 15, 13]` (3120 points) and
origin `[-3.239987, -3.0, -3.0]`.

## Validation

- **Consistency**: $N_x \times N_y \times N_z$ = `len(values)`; the WASM
  metadata probe and the evaluator share `esp_grid_metadata`, so their
  dimensions and origin cannot drift.
- **Configuration**: non-finite/non-positive `spacing`, negative/non-finite
  `padding` and non-finite coordinates are rejected rather than sanitized.
- **Size**: grids above $2^{30}$ points are rejected before the EHT
  population analysis runs.
- **Finiteness**: all ESP values are finite (the `1/r` singularity is clamped).
- **Point-charge formula**: grid values reproduce the analytic Mulliken
  point-charge sum to `1e-12` Hartree/e (F78).
- **PySCF parity**: far-field (> 8 Å from every atom) agreement with the
  PySCF density ESP is 4.39e-3 Hartree/e; the relative tolerance is 3.2 %.
  Near-field values are not a density-parity test.
- **Polarity**: polar molecules have both positive and negative regions.
- **Cube roundtrip**: `export_cube` followed by `read_cube` preserves the grid.
- **Resolution**: finer spacing produces more grid points.
