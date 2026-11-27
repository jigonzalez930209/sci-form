# Dipole Moments

The molecular dipole moment $\vec{\mu}$ measures the overall polarity of a molecule. sci-form computes it from the EHT density matrix (Mulliken partitioning) and the atomic positions.

## Dipole Calculation

<SvgDiagram src="/svg/dipole-vector.svg" alt="Water dipole from Mulliken charges and coordinates: −0.675 e·Å, i.e. 3.24 D (EHT overestimates the 1.85 D experiment)." />

### Formula

The dipole is split into nuclear and electronic contributions:

$$
\vec{\mu}_{\mathrm{nuc}} = \sum_A Z_A^{\mathrm{val}} \vec{R}_A,
\qquad
\vec{\mu}_{\mathrm{el}} = -\sum_A P_A \vec{R}_A,
$$

where $Z_A^{\mathrm{val}}$ is the valence-electron count, $P_A = \sum_{\mu \in A}(PS)_{\mu\mu}$ is the Mulliken population of atom $A$, and $\vec{R}_A$ is its Cartesian position. The total is

$$
\vec{\mu} = \vec{\mu}_{\mathrm{nuc}} + \vec{\mu}_{\mathrm{el}} = \sum_A q_A \vec{R}_A,
\qquad
q_A = Z_A^{\mathrm{val}} - P_A.
$$

The high-level `compute_dipole` path uses **Mulliken** populations. The lower-level `dipole::compute_dipole` accepts any per-atom charge array (Mulliken or Löwdin). The sign convention is the one above: the vector points from the centre of negative charge toward the centre of positive charge. `nuclear_dipole` and `electronic_dipole` are reported separately.

### Unit Conversion

The raw dipole is in atomic units (e·Å). Conversion to **Debye** (the standard unit for molecular dipoles):

$$
|\vec{\mu}|_{\text{Debye}} = |\vec{\mu}|_{\text{a.u.}} \times 4.80321
$$

### Component Form

The dipole has three Cartesian components:

$$
\mu_x = \sum_A q_A \, x_A, \quad
\mu_y = \sum_A q_A \, y_A, \quad
\mu_z = \sum_A q_A \, z_A
$$

The magnitude is:

$$
|\vec{\mu}| = \sqrt{\mu_x^2 + \mu_y^2 + \mu_z^2}
$$

## Physical Interpretation

- **Nonpolar molecules**: $|\vec{\mu}| \approx 0$ D — symmetric charge distribution (CO₂, CH₄, H₂)
- **Polar molecules**: $|\vec{\mu}| > 0$ — asymmetric charge distribution
  - H₂O experiment ≈ 1.85 D; EHT/Mulliken gives ≈ 3.30 D for the
    standard geometry because the minimal basis overestimates the moment
  - HF ≈ 1.83 D experiment
  - NH₃ ≈ 1.47 D experiment
- **Direction**: Points from the center of negative charge toward the center of positive charge

## Conformer Dependence

The dipole moment depends on the 3D geometry. Different conformers of the same molecule can have different dipole magnitudes and orientations. sci-form computes the dipole for whatever conformer geometry is provided.

## API

### Rust

```rust
use sci_form::compute_dipole;

let result = compute_dipole(&elements, &positions)?;
// result.vector: [f64; 3]          (Debye)
// result.magnitude: f64            (Debye)
// result.nuclear_dipole: Option<[f64; 3]>
// result.electronic_dipole: Option<[f64; 3]>
```

### CLI

```bash
sci-form dipole "[8,1,1]" "[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]"
# JSON with vector, magnitude, nuclear_dipole, electronic_dipole
```

### Python

`coords` must be exactly `3 × len(elements)` finite values; a short, long or
non-finite array raises `ValueError` (extra values used to be silently
dropped).

```python
import sci_form
result = sci_form.compute_dipole([8, 1, 1], coords)
print(result.magnitude)          # 3.30 D for this EHT water geometry
print(result.vector)             # [μx, μy, μz]
print(result.nuclear_dipole)
print(result.electronic_dipole)
```

### WASM

```typescript
const result = JSON.parse(compute_dipole("[8,1,1]", coordsJson));
// result.vector, result.magnitude, result.nuclear_dipole, result.electronic_dipole
```

## Validation

- **H₂O**: sanity gate 0.3–10 D; EHT/Mulliken gives 3.30 D for the
  standard geometry, overestimating the 1.85 D experiment.
- **H₂**: magnitude ≈ 0 D (symmetric).
- **CH₄**: magnitude ≈ 0 D (tetrahedral symmetry).
- **HF**: dipole points from H toward F (more electronegative).
- **Consistency**: $|\vec{\mu}| = \sqrt{\mu_x^2 + \mu_y^2 + \mu_z^2}$ and
  $\vec{\mu} = \vec{\mu}_{\mathrm{nuc}} + \vec{\mu}_{\mathrm{el}}`.
- **SCF parity**: the STO-3G SCF dipole is separately validated against
  PySCF (1.83e-7 D over 11 molecules); that gate does not cover the EHT path.
