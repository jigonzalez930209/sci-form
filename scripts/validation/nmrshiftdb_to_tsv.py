#!/usr/bin/env python3
"""Convert an nmrshiftdb2 SD file into the table read by the `nmr_holdout` example.

    python3 -I scripts/validation/nmrshiftdb_to_tsv.py nmrshiftdb2withsignals.sd shifts.tsv

The data is not part of this repository: it has its own licence (see
https://nmrshiftdb.nmr.uni-koeln.de) and is only used to measure errors. Each
output line holds: half (A or B), record id, nucleus, solvent, SMILES and
`atom:ppm` pairs, with atoms counted in SMILES order. The half comes from a
hash of the InChI key, so all spectra of a compound are in the same one.
Calculated spectra, radicals and records with undefined atoms are left out.
"""

import hashlib
import re
import sys

ORGANIC = {"B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"}
CHARGE_CODES = {0: 0, 1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3}
VALENCE = {
    "N": 3, "P": 3, "B": 3, "O": 2, "S": 2, "C": 4, "Se": 2,
    "Si": 4, "H": 1, "Ge": 4, "As": 3, "Te": 2,
}  # fmt: skip


class Graph:
    """Connection table of a V2000 mol block."""

    def __init__(self, lines):
        n_atoms, n_bonds = int(lines[3][:3]), int(lines[3][3:6])
        if n_atoms == 0:
            raise ValueError("no atoms")
        self.xy, self.symbol, self.charge = [], [], []
        for line in lines[4 : 4 + n_atoms]:
            self.xy.append((float(line[:10]), float(line[10:20])))
            self.symbol.append(line[31:34].strip())
            self.charge.append(CHARGE_CODES.get(int(line[36:39] or 0), 0))
        self.neighbors = [[] for _ in range(n_atoms)]
        self.bonds = {}
        for line in lines[4 + n_atoms : 4 + n_atoms + n_bonds]:
            a, b, order = int(line[:3]) - 1, int(line[3:6]) - 1, int(line[6:9])
            if order not in (1, 2, 3):
                raise ValueError("query bond")
            self.neighbors[a].append(b)
            self.neighbors[b].append(a)
            self.bonds[a, b] = self.bonds[b, a] = (order, int(line[9:12] or 0))
        for line in lines[4 + n_atoms + n_bonds :]:
            if line.startswith("M  CHG"):
                values = list(map(int, line[9:].split()))
                for atom, charge in zip(values[::2], values[1::2]):
                    self.charge[atom - 1] = charge
            elif line.startswith("M  RAD"):
                raise ValueError("radical")

    def in_ring(self, a, b):
        """Whether `b` can be reached from `a` without their bond."""
        queue, seen = [a], {a}
        while queue:
            u = queue.pop()
            for v in self.neighbors[u]:
                if (u, v) == (a, b):
                    continue
                if v == b:
                    return True
                if v not in seen:
                    seen.add(v)
                    queue.append(v)
        return False

    def cis(self, a, b, x, y):
        """Whether x (on a) and y (on b) are on one side of a=b in the drawing."""
        (ax, ay), (bx, by) = self.xy[a], self.xy[b]

        def side(p):
            return (bx - ax) * (p[1] - ay) - (by - ay) * (p[0] - ax)

        s, t = side(self.xy[x]), side(self.xy[y])
        return None if abs(s) < 1e-3 or abs(t) < 1e-3 else (s > 0) == (t > 0)


def smiles(graph):
    """SMILES of the graph and the position of every atom in it."""
    n_atoms = len(graph.symbol)
    children = [[] for _ in range(n_atoms)]
    closures = [[] for _ in range(n_atoms)]
    visited, used, order, roots = [False] * n_atoms, set(), [], []
    n_closures = 0
    for root in range(n_atoms):
        if visited[root]:
            continue
        roots.append(root)
        visited[root] = True
        order.append(root)
        stack = [(root, iter(graph.neighbors[root]))]
        while stack:
            u, pending = stack[-1]
            for v in pending:
                if (u, v) in used:
                    continue
                used.update({(u, v), (v, u)})
                if visited[v]:
                    n_closures += 1
                    closures[u].append((n_closures, v))
                    closures[v].append((n_closures, u))
                else:
                    visited[v] = True
                    order.append(v)
                    children[u].append(v)
                    stack.append((v, iter(graph.neighbors[v])))
                    break
            else:
                stack.pop()
    if n_closures > 99:
        raise ValueError("too many ring closures")
    position = {u: i for i, u in enumerate(order)}
    closing = {frozenset((u, v)) for u in range(n_atoms) for _, v in closures[u]}
    marks = double_bond_marks(graph, position, closing)

    def bond(u, v):
        bond_order = graph.bonds[u, v][0]
        mark = marks.get(frozenset((u, v)))
        if mark is not None and bond_order == 1:
            return "/" if mark else "\\"
        return {1: "", 2: "=", 3: "#"}[bond_order]

    def token(u):
        element, charge = graph.symbol[u], graph.charge[u]
        if charge == 0 and element in ORGANIC:
            text = element
        else:
            hydrogens = 0
            if element in VALENCE:
                if element in ("N", "P", "O", "S", "Se", "As", "Te"):
                    gain = charge
                else:
                    gain = -charge if element == "B" else -abs(charge)
                bonded = sum(graph.bonds[u, v][0] for v in graph.neighbors[u])
                hydrogens = max(0, VALENCE[element] + gain - bonded)
            count = f"H{hydrogens}" if hydrogens else ""
            text = f"[{element}{count}{f'{charge:+d}' if charge else ''}]"
        for number, v in closures[u]:
            text += bond(u, v) if position[u] < position[v] else ""
            text += str(number) if number < 10 else f"%{number:02d}"
        return text

    def write(u):
        text = token(u)
        for v in children[u][:-1]:
            text += f"({bond(u, v)}{write(v)})"
        if children[u]:
            text += bond(u, children[u][-1]) + write(children[u][-1])
        return text

    return ".".join(write(root) for root in roots), position


def double_bond_marks(graph, position, closing):
    """`/` (True) and `\\` (False) marks that encode the drawn C=C geometry."""
    marks = {}

    def direction(u, v):
        """The mark as seen from the alkene carbon u."""
        mark = marks.get(frozenset((u, v)))
        return mark if mark is None or position[u] < position[v] else not mark

    def set_direction(u, v, value):
        marks[frozenset((u, v))] = value if position[u] < position[v] else not value

    def substituent(u, partner):
        found = [
            v
            for v in graph.neighbors[u]
            if v != partner
            and frozenset((u, v)) not in closing
            and graph.bonds[u, v][0] == 1
        ]
        # One that already has a mark must be used again.
        found.sort(key=lambda v: frozenset((u, v)) not in marks)
        return found[0] if found else None

    for (a, b), (order, stereo) in graph.bonds.items():
        carbons = graph.symbol[a] == graph.symbol[b] == "C"
        if a > b or order != 2 or stereo == 3 or not carbons:
            continue
        if frozenset((a, b)) in closing or graph.in_ring(a, b):
            continue
        if position[a] > position[b]:
            a, b = b, a
        x, y = substituent(a, b), substituent(b, a)
        same_side = None if x is None or y is None else graph.cis(a, b, x, y)
        if same_side is None:
            continue
        if direction(a, x) is None:
            known = direction(b, y)
            set_direction(a, x, True if known is None else known == same_side)
        wanted = direction(a, x) == same_side
        if direction(b, y) is None:
            set_direction(b, y, wanted)
        elif direction(b, y) != wanted:
            raise ValueError("conflicting double-bond marks")
    return marks


def fields(lines):
    """Data items of an SD record, by name."""
    items, name = {}, None
    for line in lines:
        if match := re.match(r"> *<(.*)>", line):
            name = match.group(1)
            items[name] = []
        elif name and line.strip():
            items[name].append(line.strip())
    return items


def convert(record, out):
    """Write the measured spectra of one record; False if it cannot be read."""
    if "M  END" not in record:
        return True
    items = fields(record[record.index("M  END") + 1 :])
    calculated = set(re.findall(r"(\d+):", " ".join(items.get("NMRMethod", []))))
    spectra = []
    for name, values in items.items():
        match = re.match(r"Spectrum (\d+[A-Z][a-z]?) (\d+)$", name)
        if match and match.group(2) not in calculated:
            spectra.append((match.group(1), match.group(2), "".join(values)))
    if not spectra:
        return True
    # Some records lack one of the three header lines.
    while record and not re.match(r".*V2000", record[3]):
        record = [""] + record if "V2000" in record[2] else record[1:]
    try:
        graph = Graph(record[: record.index("M  END")])
        text, position = smiles(graph)
    except (ValueError, IndexError):
        return False
    if any(s in ("R", "R#", "*", "A", "Q", "L") for s in graph.symbol):
        return False
    solvents = dict(
        re.findall(r"(\d+):(.*?)(?= \d+:|$)", " ".join(items.get("Solvent", [])))
    )
    key = items["INChI key"][0][:14]
    half = "AB"[int(hashlib.md5(key.encode()).hexdigest(), 16) % 2]
    for nucleus, number, signals in spectra:
        pairs = []
        for signal in signals.split("|"):
            parts = signal.split(";")
            try:
                shift, atom = float(parts[0]), int(parts[2])
            except (IndexError, ValueError):
                continue
            if atom in position:
                pairs.append(f"{position[atom]}:{shift}")
        if pairs:
            solvent = solvents.get(number, "?").strip() or "?"
            record_id = items["nmrshiftdb2 ID"][0]
            row = (half, record_id, nucleus, solvent, text, ",".join(pairs))
            print(*row, sep="\t", file=out)
    return True


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.setrecursionlimit(10000)
    skipped, record = 0, []
    with (
        open(sys.argv[1], encoding="utf-8", errors="replace") as source,
        open(sys.argv[2], "w", encoding="utf-8") as out,
    ):
        for line in source:
            if line.startswith("$$$$"):
                skipped += not convert(record, out)
                record = []
            else:
                record.append(line.rstrip("\n"))
    print(f"{skipped} records could not be read")


if __name__ == "__main__":
    main()
