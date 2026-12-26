# Solvent-accessible surface area (SASA)

The solvent-accessible surface is the surface traced by the centre of a probe
sphere rolled over the molecule. `sci-form sasa` integrates it exactly, so the
area does not depend on the orientation of the molecule.

<SvgDiagram src="/svg/surface-area-flow.svg" alt="Solvent-accessible surface: exact area" />

## Method

For each atom $i$ with van der Waals radius $r_i$ and probe radius $r_p$, the
area is the part of the sphere of radius $R_i = r_i + r_p$ that lies outside
every other atom's inflated sphere:

$$
|\mathbf{p} - \mathbf{R}_j| \geq R_j \quad \forall j \neq i.
$$

A slice of a sphere has the same area at any height, so the area is an
integral over the height $z \in [-1, 1]$ of the angle $\varphi_i(z)$ of the
parallel that no neighbour covers:

$$
A_i = R_i^2 \int_{-1}^{1} \varphi_i(z)\,dz.
$$

Each neighbour covers one arc of the parallel, so $\varphi_i(z)$ follows from
the union of the arcs. It is smooth except where a circle of intersection
starts or ends and where two of them cross; the integral is split at those
heights and each piece takes 20 Gauss-Legendre nodes. Lee and Richards used
the same integral with a fixed number of slices. The total is
$A = \sum_i A_i$ and the default probe radius is 1.4 Å (water).

In Rust, `sci_form::surface::sasa::compute_sasa` also takes a number of points
per sphere and then uses the Shrake-Rupley algorithm,
$A_i = 4\pi R_i^2 N_{\mathrm{acc}} / N$. This was the only method up to 3.5,
with 960 points; the area then changed by about 1 % with the orientation.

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
  "total_sasa": 121.64001197180393,
  "atom_sasa": [53.829863993260176, 33.90507398927188, 33.905073989271884],
  "probe_radius": 1.4,
  "num_points": 0
}
```

Areas are in Å²; `atom_sasa` is in input atom order and `num_points` is 0
because the area is exact. A probe radius of 0 is
allowed (van der Waals surface); negative or non-finite values are rejected.
Atomic numbers must be in `1..=118`; `Z=0` or `Z>118` is rejected instead of
silently using the generic 1.70 Å fallback radius.

## Validation

- **F28**: total SASA against FreeSASA (Lee-Richards with 100 000 slices, through
  RDKit) for 60 molecules with the same Bondi radii and probe radius; the
  maximum relative error is 7.3e-7 against a tolerance of 1e-5.
- **Two spheres**: the area equals the closed formula of two spherical caps.
- **Single atom**: a lone carbon reproduces $4\pi(r_\mathrm{vdw}+r_p)^2$.
- **Invariance**: the result does not depend on atom order, and rotating a
  molecule changes it by less than one part in a million.
- **Probe dependence**: a larger probe produces a larger area.
- **Elements**: `Z=0` and `Z>118` are input errors; the fallback radius is only
  for real elements without an explicit Bondi entry.

## Limitations

- This is the solvent-accessible surface (SAS, probe-centre surface), not the
  Connolly solvent-excluded surface (SES). The SES reentrant region is not
  meshed.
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
