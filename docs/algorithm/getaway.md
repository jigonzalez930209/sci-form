# GETAWAY descriptors

GETAWAY (GEometry, Topology and Atom-Weight AssemblY) descriptors combine the
molecular influence matrix with the molecular graph. They describe how each
atom contributes to the overall shape and how that influence decays with
topological distance.

```mermaid
flowchart LR
    A[Coordinates] --> B[Centered X]
    B --> C[Leverages from X X+]
    D[Bonds] --> E[Topological distances]
    C --> F[HAT and R autocorrelations]
    E --> F
    F --> G[Totals and information]
```

## Influence matrix and leverages

With the centered coordinate matrix $X$ ($n \times 3$),

$$
H = X\,(X^\top X)^{+}X^\top,
\qquad
h_{ii} = H_{ii},
$$

where $(X^\top X)^{+}$ is the Moore-Penrose pseudo-inverse. Planar molecules
make $X^\top X$ singular (rank 2) and linear molecules rank 1; the
pseudo-inverse keeps their leverages finite instead of returning all zeros.
The leverages are reported as `leverages`, with `h_max`, `h_mean` and the
Shannon information content

$$
I_H = -\sum_i p_i \ln p_i,
\qquad
p_i = \frac{h_{ii}}{\sum_j h_{jj}}.
$$

## Autocorrelations

For each pair of atoms with topological distance $d_{ij}=k$:

$$
\mathrm{HAT}_k = \sum_{d_{ij}=k}\sqrt{h_{ii}h_{jj}},
\qquad
R_k = \sum_{d_{ij}=k}\frac{\sqrt{h_{ii}h_{jj}}}{r_{ij}}.
$$

`hat_total` and `r_total` are the corresponding sums over all bonded pairs
of $|H_{ij}|$ and $|H_{ij}|/r_{ij}$. Topological distances come from a BFS over
the bond list; when `--bonds` is omitted the CLI perceives bonds from the
geometry.

## Example

```bash
$ sci-form getaway "[8,1,1]" "$WATER"
{
  "leverages": [0.6666666666666666, 0.6666666666666666, 0.6666666666666666],
  "hat_autocorrelation": [1.3333333333333333, 0.6666666666666666, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
  "r_autocorrelation": [1.3921145418283023, 0.4402183483007572, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
  "hat_total": 1.0,
  "r_total": 0.9161664450645297,
  "h_information": 1.0986122886681096,
  "h_max": 0.6666666666666666,
  "h_mean": 0.6666666666666666,
  "max_lag": 8
}
```

Water is planar; all three atoms lie on the rank-2 influence matrix and share
the same leverage. Lags beyond the largest topological distance are zero.

## Validation and limits

- At least two atoms are required; coordinates must be finite and match the
  element count.
- `max_lag >= 1`; bond indices must lie in `0..n_atoms` and cannot be
  self-bonds.
- Empty geometries and mismatches are rejected by `compute_getaway_checked`
  in the CLI, Python and WASM surfaces.
- The descriptor is a shape/topology summary, not an experimental observable.
  No external GETAWAY gate is in-tree; compare within the same bond perception
  and `max_lag`.
- Bond perception is distance-based; supply `--bonds` for unusual valences or
  non-standard connectivity.

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `sci-form getaway "<elements>" "<coords>" [--bonds JSON] [--max-lag 8]` |
| Rust | `ml::getaway::compute_getaway`, `compute_getaway_checked` |
| Python | `compute_getaway(elements, coords, bonds=None, max_lag=8)` |
| WASM | `compute_getaway(elements_json, coords_json, bonds_json, max_lag)` |
