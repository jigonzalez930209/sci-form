#!/usr/bin/env python3
"""Fit the class lines of compute_calibrated_pka, and measure compute_empirical_pka.

The pKa values are for water at 25 °C (CRC Handbook of Chemistry and Physics; Perrin, Dempsey and
Serjeant 1981). It prints the constants of PKA_CLASSES in crates/qm/src/electrochemistry.rs and the
error of both methods. It takes about a minute and a half on 14 cores.
"""

import os
from multiprocessing import Pool

os.environ.setdefault("RAYON_NUM_THREADS", "1")
import numpy as np
import sci_form

# Kept out of the fit: they validate it (F108).
HELD_OUT = {"OC=O", "CCC(=O)O", "OC(=O)CCl", "OC(=O)c1ccccc1"}
# class: (environment of the site in compute_empirical_pka, [(acid, base, measured pKa)])
ACIDS = {
    "carboxylic_acid": ("carboxylic_acid_oxygen", [
        ("OC(=O)C(F)(F)F", "[O-]C(=O)C(F)(F)F", 0.52),
        ("OC(=O)C(Cl)Cl", "[O-]C(=O)C(Cl)Cl", 1.35),
        ("OC(=O)CC#N", "[O-]C(=O)CC#N", 2.47),
        ("OC(=O)CF", "[O-]C(=O)CF", 2.59),
        ("CC(Cl)C(=O)O", "CC(Cl)C(=O)[O-]", 2.83),
        ("OC(=O)CCl", "[O-]C(=O)CCl", 2.87),
        ("OC(=O)c1ccc([N+](=O)[O-])cc1", "[O-]C(=O)c1ccc([N+](=O)[O-])cc1", 3.41),
        ("COCC(=O)O", "COCC(=O)[O-]", 3.57),
        ("OC=O", "[O-]C=O", 3.75),
        ("OC(=O)c1cccc(Cl)c1", "[O-]C(=O)c1cccc(Cl)c1", 3.82),
        ("OC(=O)CO", "[O-]C(=O)CO", 3.83),
        ("CC(O)C(=O)O", "CC(O)C(=O)[O-]", 3.86),
        ("OC(=O)c1ccc(Cl)cc1", "[O-]C(=O)c1ccc(Cl)cc1", 3.98),
        ("OC(=O)CCCl", "[O-]C(=O)CCCl", 3.98),
        ("OC(=O)c1ccccc1", "[O-]C(=O)c1ccccc1", 4.2),
        ("C=CC(=O)O", "C=CC(=O)[O-]", 4.25),
        ("OC(=O)Cc1ccccc1", "[O-]C(=O)Cc1ccccc1", 4.31),
        ("OC(=O)c1ccc(C)cc1", "[O-]C(=O)c1ccc(C)cc1", 4.36),
        ("OC(=O)c1ccc(OC)cc1", "[O-]C(=O)c1ccc(OC)cc1", 4.47),
        ("CC(=O)O", "CC(=O)[O-]", 4.76),
        ("CCCC(=O)O", "CCCC(=O)[O-]", 4.83),
        ("CC(C)C(=O)O", "CC(C)C(=O)[O-]", 4.84),
        ("CCC(=O)O", "CCC(=O)[O-]", 4.87),
        ("OC(=O)C1CCCCC1", "[O-]C(=O)C1CCCCC1", 4.9),
        ("CC(C)(C)C(=O)O", "CC(C)(C)C(=O)[O-]", 5.03),
    ]),
    "phenol": ("phenol_oxygen", [
        ("Oc1c(F)c(F)c(F)c(F)c1F", "[O-]c1c(F)c(F)c(F)c(F)c1F", 5.5),
        ("Oc1ccc([N+](=O)[O-])cc1", "[O-]c1ccc([N+](=O)[O-])cc1", 7.15),
        ("Oc1ccc(Cl)cc1Cl", "[O-]c1ccc(Cl)cc1Cl", 7.89),
        ("Oc1ccc(C#N)cc1", "[O-]c1ccc(C#N)cc1", 7.97),
        ("CC(=O)c1ccc(O)cc1", "CC(=O)c1ccc([O-])cc1", 8.05),
        ("Oc1cccc([N+](=O)[O-])c1", "[O-]c1cccc([N+](=O)[O-])c1", 8.36),
        ("Oc1ccccc1Cl", "[O-]c1ccccc1Cl", 8.56),
        ("Oc1cccc(C#N)c1", "[O-]c1cccc(C#N)c1", 8.61),
        ("Oc1cccc(Cl)c1", "[O-]c1cccc(Cl)c1", 9.12),
        ("Oc1cccc(F)c1", "[O-]c1cccc(F)c1", 9.29),
        ("Oc1ccc(Cl)cc1", "[O-]c1ccc(Cl)cc1", 9.41),
        ("Oc1cccc(OC)c1", "[O-]c1cccc(OC)c1", 9.65),
        ("Oc1ccc(F)cc1", "[O-]c1ccc(F)cc1", 9.89),
        ("Oc1ccccc1", "[O-]c1ccccc1", 9.99),
        ("Oc1cccc(C)c1", "[O-]c1cccc(C)c1", 10.09),
        ("Oc1ccc(OC)cc1", "[O-]c1ccc(OC)cc1", 10.1),
        ("Oc1ccc(C)cc1", "[O-]c1ccc(C)cc1", 10.26),
        ("Oc1ccccc1C", "[O-]c1ccccc1C", 10.29),
    ]),
    "aliphatic_ammonium": ("aliphatic_amine", [
        ("N#CC[NH3+]", "N#CCN", 5.34),
        ("[NH3+]CC(F)(F)F", "NCC(F)(F)F", 5.7),
        ("C[NH+]1CCOCC1", "CN1CCOCC1", 7.38),
        ("CCOC(=O)C[NH3+]", "CCOC(=O)CN", 7.75),
        ("C#CC[NH3+]", "C#CCN", 8.15),
        ("C1COCC[NH2+]1", "C1COCCN1", 8.5),
        ("ClCC[NH3+]", "ClCCN", 8.8),
        ("C1CN2CC[NH+]1CC2", "C1CN2CCN1CC2", 8.82),
        ("OCC[NH2+]CCO", "OCCNCCO", 8.96),
        ("[NH3+]Cc1ccccc1", "NCc1ccccc1", 9.33),
        ("COCC[NH3+]", "COCCN", 9.4),
        ("C=CC[NH3+]", "C=CCN", 9.49),
        ("OCC[NH3+]", "OCCN", 9.5),
        ("C[NH+](C)C", "CN(C)C", 9.8),
        ("C[NH+]1CCCCC1", "CN1CCCCC1", 10.08),
        ("CCC[NH3+]", "CCCN", 10.54),
        ("CC(C)[NH3+]", "CC(C)N", 10.63),
        ("[NH3+]C1CCCCC1", "NC1CCCCC1", 10.64),
        ("CC[NH3+]", "CCN", 10.65),
        ("C[NH3+]", "CN", 10.66),
        ("CC(C)(C)[NH3+]", "CC(C)(C)N", 10.68),
        ("C[NH2+]C", "CNC", 10.73),
        ("CC[NH+](CC)CC", "CCN(CC)CC", 10.75),
        ("CC[NH2+]CC", "CCNCC", 10.84),
        ("C1C[NH+]2CCC1CC2", "C1CN2CCC1CC2", 11.0),
        ("C1CC[NH2+]CC1", "C1CCNCC1", 11.12),
        ("C1CC[NH2+]C1", "C1CCNC1", 11.31),
    ]),
    "pyridinium": ("aromatic_nitrogen", [
        ("N#Cc1cc[nH+]cc1", "N#Cc1ccncc1", 1.86),
        ("Clc1ccc[nH+]c1", "Clc1cccnc1", 2.81),
        ("Fc1ccc[nH+]c1", "Fc1cccnc1", 2.97),
        ("CC(=O)c1ccc[nH+]c1", "CC(=O)c1cccnc1", 3.18),
        ("CC(=O)c1cc[nH+]cc1", "CC(=O)c1ccncc1", 3.51),
        ("Clc1cc[nH+]cc1", "Clc1ccncc1", 3.84),
        ("COc1ccc[nH+]c1", "COc1cccnc1", 4.88),
        ("c1ccc2[nH+]cccc2c1", "c1ccc2ncccc2c1", 4.9),
        ("c1cc[nH+]cc1", "c1ccncc1", 5.23),
        ("c1ccc2c[nH+]ccc2c1", "c1ccc2cnccc2c1", 5.42),
        ("Cc1ccc[nH+]c1", "Cc1cccnc1", 5.7),
        ("Cc1cccc[nH+]1", "Cc1ccccn1", 5.97),
        ("Cc1cc[nH+]cc1", "Cc1ccncc1", 6.03),
        ("COc1cc[nH+]cc1", "COc1ccncc1", 6.58),
    ]),
    "anilinium": ("aniline_like", [
        ("[NH3+]c1ccc([N+](=O)[O-])cc1", "Nc1ccc([N+](=O)[O-])cc1", 1.02),
        ("[NH3+]c1ccc(C#N)cc1", "Nc1ccc(C#N)cc1", 1.74),
        ("[NH3+]c1cccc([N+](=O)[O-])c1", "Nc1cccc([N+](=O)[O-])c1", 2.46),
        ("[NH3+]c1ccccc1Cl", "Nc1ccccc1Cl", 2.65),
        ("[NH3+]c1cccc(Cl)c1", "Nc1cccc(Cl)c1", 3.52),
        ("[NH3+]c1ccc(Cl)cc1", "Nc1ccc(Cl)cc1", 3.98),
        ("[NH3+]c1cccc(OC)c1", "Nc1cccc(OC)c1", 4.23),
        ("[NH3+]c1ccccc1C", "Nc1ccccc1C", 4.44),
        ("[NH3+]c1ccccc1", "Nc1ccccc1", 4.6),
        ("[NH3+]c1ccc(F)cc1", "Nc1ccc(F)cc1", 4.65),
        ("[NH3+]c1cccc(C)c1", "Nc1cccc(C)c1", 4.73),
        ("[NH3+]c1ccc(C)cc1", "Nc1ccc(C)cc1", 5.08),
        ("[NH3+]c1ccc(OC)cc1", "Nc1ccc(OC)cc1", 5.36),
    ]),
}


def delta_g(pair):
    acid, base, _ = pair
    return sci_form.compute_pka(acid, base, method_name="xtb", n_conformers=4).delta_g_kcal_mol


def empirical(environment, pair):
    acid, base, _ = pair
    found = sci_form.compute_empirical_pka(acid).acidic_sites + sci_form.compute_empirical_pka(base).basic_sites
    return next(s.estimated_pka for s in found if s.environment == environment)


def line(x, y):
    return np.linalg.lstsq(np.column_stack([x, np.ones(len(x))]), y, rcond=None)[0]


def main():
    with Pool(min(14, os.cpu_count() or 1)) as pool:
        everything = sorted((p for _, pairs in ACIDS.values() for p in pairs), key=lambda p: -len(p[0]))
        free_energy = dict(zip(everything, pool.imap(delta_g, everything)))
        for name, (environment, pairs) in ACIDS.items():
            x = np.array([free_energy[p] for p in pairs])
            y = np.array([p[2] for p in pairs])
            held = np.array([p[0] in HELD_OUT for p in pairs])
            a, b = line(x[~held], y[~held])
            fx, fy = x[~held], y[~held]
            one_out = []
            for i in range(len(fx)):
                rest = np.arange(len(fx)) != i
                p, q = line(fx[rest], fy[rest])
                one_out.append(abs(p * fx[i] + q - fy[i]))
            rule = np.abs([empirical(environment, p) - p[2] for p in pairs])
            print(f"{name}: n = {len(fx)}, slope {a:.4f}, intercept {b:.4f}, leave-one-out "
                  f"{np.mean(one_out):.2f} (max {np.max(one_out):.2f}); empirical {rule.mean():.2f} (max {rule.max():.2f})")
            if held.any():
                print("  held out:", np.round(a * x[held] + b - y[held], 2))


if __name__ == "__main__":
    main()
