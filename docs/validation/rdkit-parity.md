# RDKit parity

sci-form is checked against RDKit on the surface listed here. It is not a
drop-in replacement for RDKit and does not claim full parity.

## Method

A throw-away harness feeds the same SMILES to sci-form and RDKit and compares:
atom and hydrogen counts, formal charges, aromatic atom counts, ring sizes,
ECFP4 bits, TPSA, canonical SMILES (read back by RDKit and compared as a
molecule, stereo and isotopes included), independence of the canonical string
from the input atom order, and the stereochemistry of embedded 3D geometries.
Corpora: 10,000 flat SMILES, 2,000 with stereo marks, 62 hard cases. The
committed fixtures in `tests/fixtures/validation` (made by
`scripts/validation/oracle_*.py`) remain the permanent gate.

## Matches (3.3.0)

| Check | Result |
|---|---|
| Aromatic atoms (10,000 flat) | 0 differences (279 before 3.2.0) |
| Canonical SMILES describes another molecule | 0 (162 before) |
| Canonical SMILES loses stereo (2,000) | 0 (1,985 before) |
| Canonical SMILES depends on input order | 0 of 6,000 |
| Isotopes in canonical SMILES | kept |
| Sanitized bond orders of the parse fixture (159 molecules) | match |

## Known gaps

| Area | Gap |
|---|---|
| TPSA | Differs on about 7 % of flat and 11 % of stereo molecules: sulfur and phosphorus (RDKit leaves them out by default), nitrogen in three-membered rings, charged atoms. |
| ECFP | Bits are not those of RDKit's Morgan fingerprint (differ on every molecule). Use them only for sci-form's own comparisons. |
| 3D embedding | About 4.5 % of the stereo corpus gets a wrong centre, mostly nitrogen in small or bridged rings (the volume test needs four neighbours); 0.2–0.6 % fail to embed. |
| Isotopes | Parsed and written, but molecular weight, SMIRKS products and force fields use natural-abundance masses. `Atom` has no mass-number field until a major release. |
| SMILES syntax | `->` and `<-` dative bonds, `$` quadruple bonds and `@SP1` / `@TB` / `@OH` chirality are rejected. `c1cccc[cH-]1` is accepted, RDKit rejects it. |
| Canonical strings | Valid and stable, but not byte-identical to RDKit's (`CC([O-])=O` against `CC(=O)[O-]`). |
| SMARTS | Chirality ignores the neighbour order of the pattern. |
| Not compared | Descriptors other than TPSA beyond the committed fixtures, the Python and WASM bindings, SMARTS matching beyond the fixtures. |
