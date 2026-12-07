# Implicit solvation (SASA + Generalized Born)

`sci-form solvation` estimates a solvation free energy from two continuum
terms: a non-polar surface term and, when per-atom charges are supplied, a
Generalized Born (GB) electrostatic term.

```mermaid
flowchart LR
    A[Geometry] --> B[SASA per atom]
    B --> C[Non-polar: sum sigma_i A_i]
    A --> D[Born radii HCT/OBC]
    C --> E[Total]
    D --> F[GB electrostatic]
    F --> E
```

<SvgDiagram src="/svg/implicit-solvation-flow.svg" alt="Implicit solvation: non-polar SASA + Generalized Born" />

## Non-polar term

The non-polar contribution uses the solvent-accessible surface and per-element
atomic solvation parameters (ASP):

$$
\Delta G_{\mathrm{np}} = \sum_i \sigma_i A_i,
$$

with $A_i$ from the [SASA](/algorithm/surface-area) calculation (probe radius
1.4 Å by default) and $\sigma_i$ the ASP of element $i$ in kcal/(mol·Å²).
`atom_contributions` reports each $\sigma_i A_i$.

## Generalized Born term

The electrostatic term uses the Still GB kernel:

$$
f_{ij} = \sqrt{r_{ij}^2 + R_i R_j \exp\!\left(-\frac{r_{ij}^2}{4R_iR_j}\right)},
$$

$$
\Delta G_{\mathrm{GB}} = -\frac{1}{2}\left(\frac{1}{\varepsilon_{\mathrm{in}}}-\frac{1}{\varepsilon_{\mathrm{out}}}\right)
\sum_{i,j} \frac{q_i q_j}{f_{ij}},
$$

where $R_i$ are effective Born radii. The radii use the HCT/OBC analytical
descreening integral shared with the ALPB path (not a 50 Å fallback). The CLI
uses $\varepsilon_{\mathrm{out}} = 78.5$ (water) and
$\varepsilon_{\mathrm{in}} = 1.0$.

Charges must be supplied explicitly (`--charges` / `charges=`). The command
does not run a charge model for you.

## Output

Non-polar only:

```json
{
  "energy_kcal_mol": -8.474218145319718,
  "atom_contributions": [-8.948691836593833, 0.23661742828552476, 0.23785626298859033],
  "atom_sasa": [53.90778214815562, 33.802489755074966, 33.97946614122719],
  "total_sasa": 121.68973804445778
}
```

With charges:

```json
{
  "electrostatic_energy_kcal_mol": -2.5785634795135834,
  "nonpolar_energy_kcal_mol": -8.474218145319718,
  "total_energy_kcal_mol": -11.052781624833301,
  "born_radii": [1.7556277223840924, 1.7116973225275922, 1.7116973225275922],
  "charges": [-0.5460852203904293, 0.2730426101952145, 0.2730426101952145],
  "solvent_dielectric": 78.5,
  "solute_dielectric": 1.0
}
```

All energies are in kcal/mol; radii are in Å and charges in e.

## ALPB variant

The `alpb` command (feature `experimental-alpb`) uses the same HCT/OBC Born
radii plus the ALPB correction factor and a cavity/non-polar term based on the
surface tension. With the EEQ water charges above:

```json
{
  "alpb_factor": 0.9870459347975585,
  "born_radii": [1.7555611083229967, 1.7117601396189632, 1.7117601396189632],
  "electrostatic_energy": -2.5748203526184126,
  "nonpolar_energy": 0.6060052641760819,
  "total_energy": -1.9688150884423306
}
```

The default solvent dielectric is 78.5; values below 1, non-finite
dielectrics, negative/non-finite probe radii, negative/non-finite surface
tensions and atomic numbers outside `1..=118` are rejected. Without charges
the electrostatic term is zero and only the non-polar term is reported.

## Validation and limits

- The non-polar term is the same SASA/ASP decomposition used by the ALPB path
  (F28 SASA gate: 60 molecules, 1.53 % maximum relative error).
- ALPB solvation (which uses the same Born-radii machinery) is gated against
  tblite/experiment in the scientific validation table; the plain GB command
  has no separate external energy gate.
- Born radii are effective continuum quantities, not atomic sizes.
- No salt (Debye-Hückel) term, no periodic boundary conditions, no
  temperature-dependent dielectric and no explicit solvent.
- Charges are user input; GB is sensitive to their scale and distribution.

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `sci-form solvation "<elements>" "<coords>" [--charges JSON] [--probe-radius 1.4]` |
| Rust | `compute_nonpolar_solvation`, `compute_gb_solvation`, `compute_born_radii` |
| Python | `compute_gb_solvation`, `compute_born_radii` |
| WASM | `compute_gb_solvation` |
