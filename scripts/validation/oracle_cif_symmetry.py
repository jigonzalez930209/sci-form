#!/usr/bin/env python3
"""gemmi oracle for the symmetry expansion of CIF files (ficha F65).

Writes one CIF per space-group setting, with one general and three special sites, and
the atoms of the whole cell that gemmi finds in it.

Usage:
    python scripts/validation/oracle_cif_symmetry.py            # the repository fixture
    python scripts/validation/oracle_cif_symmetry.py all.json   # all 564 settings
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import gemmi

FIXTURE = Path(__file__).resolve().parents[2] / "tests/fixtures/validation/gemmi_cif_symmetry.json"
SETTINGS = [
    "P -1", "P 1 21/c 1", "P 1 21/n 1", "C 1 2/c 1", "P 1 1 21/b", "P b c a", "P n m a",
    "P 41 21 2", "I 41/a:2", "R -3 m:H", "R -3 m:R", "P 63/m m c", "P a -3", "F d -3 m:1",
    "F d -3 m:2", "F m -3 m",
]  # fmt: skip
# gemmi merges images closer than 0.4 Å and sci-form those closer than 0.05 Å: no site of
# this oracle has images between both distances.
MERGED, APART = 0.02, 0.6


def cell_of(group: gemmi.SpaceGroup) -> gemmi.UnitCell:
    a, b, c = 7.3, 9.1, 11.7
    system = group.crystal_system_str()
    if system == "triclinic":
        return gemmi.UnitCell(a, b, c, 83, 97, 105)
    if system == "monoclinic":
        axis = group.monoclinic_unique_axis()
        return gemmi.UnitCell(a, b, c, *(104 if k == axis else 90 for k in "abc"))
    if system == "orthorhombic":
        return gemmi.UnitCell(a, b, c, 90, 90, 90)
    if system == "tetragonal":
        return gemmi.UnitCell(a, a, c, 90, 90, 90)
    if system in ("trigonal", "hexagonal"):
        if group.ext == "R":
            return gemmi.UnitCell(a, a, a, 77, 77, 77)
        return gemmi.UnitCell(a, a, c, 90, 90, 120)
    return gemmi.UnitCell(a, a, a, 90, 90, 90)


def clear_cut(position, group, cell) -> bool:
    """Whether every image of the site is either the same atom or clearly another one."""
    origin = gemmi.Fractional(*position)
    for operation in group.operations():
        image = gemmi.Fractional(*operation.apply_to_xyz(list(position)))
        delta = [x - y - round(x - y) for x, y in zip(image, origin)]
        if MERGED < cell.orthogonalize(gemmi.Fractional(*delta)).length() < APART:
            return False
    return True


def case(group: gemmi.SpaceGroup, rng: random.Random) -> dict:
    cell = cell_of(group)
    while True:
        x, y, z = (round(rng.random(), 4) for _ in range(3))
        sites = [
            ("C1", "C", (x, y, z)),
            ("O1", "O", (0, 0, 0)),
            ("N1", "N", (x, 0.25, 0.5)),
            ("S1", "S", (0.3333, 0.6667, 0.25)),
        ]
        if all(clear_cut(site[2], group, cell) for site in sites):
            break
    lines = ["data_x"]
    names = ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")
    lines += [f"_cell_{name} {value:g}" for name, value in zip(names, cell.parameters)]
    lines += ["loop_", "_space_group_symop_operation_xyz"]
    lines += [f"'{operation.triplet()}'" for operation in group.operations()]
    lines += ["loop_", "_atom_site_label", "_atom_site_type_symbol"]
    lines += [f"_atom_site_fract_{axis}" for axis in "xyz"]
    lines += [f"{label} {symbol} {p[0]} {p[1]} {p[2]}" for label, symbol, p in sites]
    text = "\n".join(lines) + "\n"
    structure = gemmi.make_small_structure_from_block(gemmi.cif.read_string(text).sole_block())
    return {
        "name": group.xhm(),
        "cif": text,
        "atoms": [
            [site.type_symbol, *(round(v % 1, 6) for v in site.fract.tolist())]
            for site in structure.get_all_unit_cell_sites()
        ],
    }


def main() -> None:
    rng = random.Random(7)
    if len(sys.argv) > 1:
        groups, path = list(gemmi.spacegroup_table()), Path(sys.argv[1])
    else:
        groups, path = [gemmi.find_spacegroup_by_name(name) for name in SETTINGS], FIXTURE
    payload = {
        "reference": f"gemmi {gemmi.__version__}",
        "cases": [case(group, rng) for group in groups],
    }
    path.write_text(json.dumps(payload, separators=(",", ":")) + "\n")
    print(f"{path}: {len(payload['cases'])} settings")


if __name__ == "__main__":
    main()
