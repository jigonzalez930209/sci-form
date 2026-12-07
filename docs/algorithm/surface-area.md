# Solvent-accessible surface area (SASA)

The solvent-accessible surface is the surface traced by the centre of a probe
sphere rolled over the molecule. `sci-form sasa` computes it with the
Shrake-Rupley point-sampling algorithm.

```mermaid
flowchart LR
    A[Elements + coordinates] --> B[vdW radius + probe]
    B --> C[Sphere of 960 points per atom]
    C --> D{Point buried by another atom?}
    D -- yes --> E[Discard]
    D -- no --> F[Accessible area]
    F --> G[Per-atom and total SASA]
```

<SvgDiagram src="/svg/surface-area-flow.svg" alt="Solvent-accessible surface: Shrake–Rupley" />

## Method

For each atom $i$ with van der Waals radius $r_i$ and probe radius $r_p$, the
algorithm samples $N$ points on the sphere of radius $R_i = r_i + r_p$. A
point is accessible when it lies outside every other atom's inflated sphere:

$$
|\mathbf{p} - \mathbf{R}_j| \geq R_j \quad \forall j \neq i.
$$

The atom's area is

$$
A_i = 4\pi R_i^2 \frac{N_{\mathrm{acc}}}{N},
$$

and the total is $A = \sum_i A_i$. The implementation uses $N = 960$ points
(the same point set as the FreeSASA/RDKit comparison) and a default probe
radius of 1.4 Å (water).

## Radii

| Element | Radius (Å) | Source |
|---|---|---|
| H | 1.20 | Bondi |
| C | 1.70 | Bondi |
| N | 1.55 | Bondi |
| O | 1.52 | Bondi |
| F | 1.47 | Bondi |
| Si | 2.10 | Bondi |
| P, S | 1.80 | Bondi |
| Cl | 1.75 | Bondi |
| Se | 1.90 | Bondi |
| Br | 1.85 | Bondi |
| I | 1.98 | Bondi |
| other elements | 1.70 | generic fallback |

`vdw_radius_source(z)` reports whether an element uses an explicit Bondi radius
or the fallback.

## Output

```json
{
  "total_sasa": 121.68973804445778,
  "atom_sasa": [53.90778214815562, 33.802489755074966, 33.97946614122719],
  "probe_radius": 1.4,
  "num_points": 960
}
```

Areas are in Å²; `atom_sasa` is in input atom order. A probe radius of 0 is
allowed (van der Waals surface); negative or non-finite values are rejected.
Atomic numbers must be in `1..=118`; `Z=0` or `Z>118` is rejected instead of
silently using the generic 1.70 Å fallback radius.

## Validation

- **F28**: total SASA against RDKit/FreeSASA for 60 molecules with the same
  Bondi radii, probe radius and 960-point sphere; the maximum relative error
  is 1.53 % against a 2 % tolerance.
- **Single atom**: a lone carbon reproduces $4\pi(r_\mathrm{vdw}+r_p)^2$.
- **Invariance**: the result does not depend on atom order.
- **Probe dependence**: a larger probe produces a larger area.
- **Elements**: `Z=0` and `Z>118` are input errors; the fallback radius is only
  for real elements without an explicit Bondi entry.

## Limitations

- This is the solvent-accessible surface (SAS, probe-centre surface), not the
  Connolly solvent-excluded surface (SES). The SES reentrant region is not
  meshed.
- Point sampling has a finite angular resolution; 960 points are sufficient
  for the F28 gate but very small or highly concave pockets can be
  under-sampled.
- The generic 1.70 Å fallback is a rough radius, not a fitted value for
  transition metals, lanthanides or actinides.
- No periodic boundary conditions.

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `sci-form sasa "<elements>" "<coords>" [--probe-radius 1.4]` |
| Rust | `compute_sasa(elements, coords, probe_radius)` |
| Python | `compute_sasa(elements, coords, probe_radius=1.4)` |
| WASM | `compute_sasa(elements_json, coords_json, probe_radius)` |
