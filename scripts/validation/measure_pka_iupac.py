#!/usr/bin/env python3
"""Error of compute_empirical_pka on the IUPAC Digitized pKa Dataset.

The dataset is CC BY-NC 4.0 and is not part of this repository: download
iupac_high-confidence_v2_4.csv from https://github.com/IUPAC/Dissociation-Constants and pass its path.
It only measures; no constant is fitted to it. It takes a few seconds.

One value per molecule: the median of its first pKa in water at 15 to 30 °C, without the entries
marked uncertain. Left out: ions, those of fit_pka_classes.py, and molecules with acidic and basic
sites at the same time. The weak acids below are the exception, because purines and oximes always
carry a weak base: they only need to be the stronger site.
"""

import csv
import sys
from collections import defaultdict
from statistics import median

import numpy as np
import sci_form

from fit_pka_classes import ACIDS

ACIDIC_BELOW = 11.0  # weaker acids do not disturb the protonation of a base
WEAK_ACIDS = (
    "sulfonamide_nitrogen",
    "lactam_nitrogen",
    "pyrrole_like_nitrogen",
    "imide_nitrogen",
    "imide_oxygen",
    "oxime_oxygen",
    "hydroxamic_acid_oxygen",
    "carbon_acid",
    "enol_oxygen",
    "alcohol_oxygen",
    "thioamide_nitrogen",
    "hydrazide_nitrogen",
)
WEAK_BELOW = 13.0  # weaker ones are not measured in water


def usable(row):
    try:
        in_range = 15 <= float(row["T"]) <= 30
        float(row["pka_value"])
    except ValueError:
        return False
    smiles = row["SMILES"]
    return (
        in_range
        and row["pka_type"] in ("pKa1", "pKaH1")
        and row["assessment"] in ("Reliable", "Approximate")
        and not row["cosolvent"]
        and not row["pressure"]
        and smiles
        and not any(c in smiles for c in ".+-")
    )


def main():
    measured = defaultdict(list)
    with open(sys.argv[1], encoding="utf-8-sig") as file:
        for row in filter(usable, csv.DictReader(file)):
            measured[row["InChI"], row["SMILES"], row["pka_type"]].append(float(row["pka_value"]))
    canonical = sci_form.to_canonical_smiles
    ours = {canonical(s) for _, pairs in ACIDS.values() for p in pairs for s in p[:2]}

    errors, without_site, too_weak = defaultdict(list), [], 0
    for (_, smiles, kind), values in measured.items():
        try:
            if canonical(smiles) in ours:
                continue
            found = sci_form.compute_empirical_pka(smiles)
        except ValueError:
            continue
        acids = [s for s in found.acidic_sites if s.estimated_pka < ACIDIC_BELOW]
        bases = found.basic_sites
        if kind == "pKa1":
            site = found.acidic_sites[:1]
            is_weak = site and site[0].environment in WEAK_ACIDS
            if is_weak and bases and bases[0].estimated_pka < site[0].estimated_pka:
                bases = []
            if site and site[0].estimated_pka >= WEAK_BELOW:
                too_weak += 1
                continue
        else:
            site = bases[:1]
        if not site:
            without_site.append((smiles, kind, median(values)))
        elif not (acids and bases):
            errors[site[0].environment].append((site[0].estimated_pka - median(values), smiles, median(values)))

    print(f"{'environment':26} {'n':>5} {'median':>7} {'mean':>6} {'90 %':>6} {'bias':>6}")
    for name, rows in sorted(errors.items(), key=lambda item: -len(item[1])):
        e = np.array([r[0] for r in rows])
        a = np.abs(e)
        print(f"{name:26} {len(e):5} {np.median(a):7.2f} {a.mean():6.2f} {np.percentile(a, 90):6.2f} {np.median(e):+6.2f}")
    print(f"acids estimated above {WEAK_BELOW:.0f}: {too_weak}")
    print(f"without a site: {len(without_site)}")
    if "--worst" in sys.argv:
        for name, rows in errors.items():
            print(f"\n{name}")
            for error, smiles, value in sorted(rows, key=lambda r: -abs(r[0]))[:45]:
                print(f"  {error:+6.2f} {value:6.2f} {smiles}")
        print("\nwithout a site")
        for row in without_site[:60]:
            print(" ", *row)


if __name__ == "__main__":
    main()
