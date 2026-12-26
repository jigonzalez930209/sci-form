# CIF input and output

`parse-cif` reads a crystallographic information file into the JSON structure
used by the materials tools; `write-cif` serialises that JSON back to CIF.
The path `-` reads standard input.

<SvgDiagram src="/svg/cif-io-flow.svg" alt="CIF round trip: parse-cif → JSON structure → write-cif" />

## Parsed fields

| Field | Meaning |
|---|---|
| `data_block` | name after `data_` |
| `cell` | lattice matrix (Å) |
| `cell_params` | `a`, `b`, `c` (Å), `alpha`, `beta`, `gamma` (degrees) |
| `space_group_hm`, `space_group_number` | optional space-group metadata |
| `atom_sites` | `label`, `type_symbol`, `atomic_number`, fractional coordinates, occupancy |

Fractional coordinates are wrapped into `[0, 1)`. Cartesian
(`_atom_site_Cartn_*`) sites are converted to fractional coordinates. Values
such as `5.640(1)` are accepted, with the parenthetical uncertainty stripped.

## The whole cell

A CIF usually lists only the symmetry-independent atoms, and `atom_sites` holds
them as listed. With `--expand-symmetry` (`expand_symmetry=True` in Python) it
holds every atom of the unit cell:

- The operations are those in the file (`_space_group_symop_operation_xyz` or
  `_symmetry_equiv_pos_as_xyz`), in any setting.
- If the file lists none, they come from the Hermann-Mauguin symbol, or else from
  the number, in any of the 564 settings of the tables: `P 1 21/n 1`, `P 21/n`,
  `P 1 1 21/b`, `R -3 m:R`, `F d -3 m:2`…
- A name can leave the origin or the axes open: `F d -3 m`, `R -3 m`, or only the
  number 14. Settings are then discarded if they do not fit the cell, if they put
  two atoms closer than 0.6 Å, or if they do not give the atoms of
  `_chemical_formula_sum` × `_cell_formula_units_Z`. If more than one is left, the
  error lists them.
- Images closer than 0.05 Å are one atom on a special position.
- The first image keeps the label; the others get `_2`, `_3`…
- A file that already lists the whole cell gives no duplicates. Atoms that share
  a position with partial occupancies are kept.
- An operation that does not keep the lengths and angles of the cell is an error.

Checked against gemmi in its 564 space-group settings, with one general and
three special sites each: the same atoms in all of them, from the listed
operations and from the symbol alone.

```bash
sci-form parse-cif --expand-symmetry NaCl.cif    # 8 atoms instead of 2
```

## Example

```bash
$ printf 'data_test
_cell_length_a 5.0
_cell_length_b 5.0
_cell_length_c 5.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 Na 0.0 0.0 0.0 1.0
' | sci-form parse-cif -
{
  "data_block": "test",
  "cell_params": {"a": 5.0, "b": 5.0, "c": 5.0, "alpha": 90.0, "beta": 90.0, "gamma": 90.0},
  "space_group_hm": null,
  "space_group_number": null,
  "atom_sites": [
    {
      "label": "Na1",
      "type_symbol": "Na",
      "atomic_number": 11,
      "frac_x": 0.0,
      "frac_y": 0.0,
      "frac_z": 0.0,
      "occupancy": 1.0
    }
  ]
}
```

`parse-cif ... | sci-form write-cif -` performs a round trip.

## Validation and limits

- `_cell_length_a/b/c` are required; angles default to 90°.
- Cell lengths must be finite and > 0, angles in (0°, 180°), and the cell
  volume must be positive.
- The data block name and every atom label must be non-empty and unique; the
  element symbol must agree with the atomic number.
- At least one atom site is required. Each site needs a known element symbol
  and a finite fractional/Cartesian coordinate.
- Occupancy must be finite and in `(0, 1]`.
- Atom rows with fewer fields than the loop declares are rejected instead of
  being skipped.
- The parser handles a single data block and the common atom-site loop; it is
  not a full CIF dictionary implementation (no disorder groups, anisotropic displacement parameters or multi-block structures).
- `write-cif` validates the JSON structure before writing. The Rust
  `write_cif` helper is the historical unchecked writer; use
  `write_cif_checked` (or `CifStructure::validate`) for untrusted input.

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `parse-cif [--expand-symmetry] <path|->`, `write-cif <path|->` |
| Rust | `parse_cif`, `parse_cif_expanded`, `CifStructure::validate`, `write_cif`, `write_cif_checked` |
| Python | `parse_cif(text, expand_symmetry=False)`, `write_cif(structure)` |
| WASM | `parse_cif(cif_text, expand_symmetry?)`, `write_cif(cif_json)` |
