#!/usr/bin/env python3
"""PySCF oracle for sci-form's sTDA UV-Vis spectrum (ficha F77).

Generates `tests/fixtures/validation/pyscf_stda.json` with, for every test
molecule (closed-shell RHF reference, STO-3G basis):

  * `tda_*`      — PySCF `tdscf.TDA` singlet excitation energies (eV) and
                   oscillator strengths (the cross-library reference).
  * `tdhf_*`     — PySCF `tdscf.TDHF` (= `tdscf.TDDFT` for an RHF reference,
                   because a Hartree-Fock reference carries no density
                   functional) energies and oscillator strengths.
  * `tda_active_*` — the same TDA restricted to sci-form's *active space*
                   (occupied/virtual window of `StdaConfig`), built from the
                   exact MO integrals. `compute_stda_with_exchange` must
                   reproduce its energies.
  * `stda_ref_*` — an independent NumPy implementation of the published sTDA
                   (Grimme, J. Chem. Phys. 138, 244104) on PySCF's orbitals.
                   `compute_stda_with_basis` must reproduce it; what remains against the
                   TDA is then the error of the monopole integrals.

Usage:
    python scripts/validation/oracle_pyscf_stda.py [all]
"""

from __future__ import annotations

import os

# Pin the BLAS/OpenMP thread count *before* numpy is imported: PySCF's
# diagonalisation otherwise sums in a thread-dependent order, which changes
# the last digits of the reference values and makes the oracle
# non-reproducible (the fixtures must be byte-identical on every run).
for _thread_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[_thread_var] = "1"

import argparse
import sys
import time

import numpy as np

from common import HARTREE2EV, Report, emit_fixture_report

try:
    from pyscf import ao2mo, gto, scf as pyscf_scf, tdscf
except ImportError as exc:  # pragma: no cover
    print(f"PySCF is required for this oracle: {exc}", file=sys.stderr)
    sys.exit(1)

PYSCF_VERSION = getattr(__import__("pyscf"), "__version__", "unknown")
REFERENCE = f"PySCF {PYSCF_VERSION}"

# sci-form's `StdaConfig` used by the gate (documented in the fixture).
OCC_WINDOW_EV = 20.0
VIRT_WINDOW_EV = 20.0
N_ROOTS = 4

# sci-form's sTDA parameters (see `spectroscopy::stda_uvvis`).
HARTREE_TO_EV = HARTREE2EV
# Hartree-Fock reference: all of the Fock exchange.
EXCHANGE_FRACTION = 1.0
# Chemical hardness, Hartree (Ghosh and Islam, Int. J. Quantum Chem. 110, 1206).
HARDNESS = {1: 0.47259288, 6: 0.42195412, 7: 0.50438193, 8: 0.58691863, 9: 0.66931351}
CORE_FLOOR_EV = -20.0

MOLECULES = [
    {
        "name": "H2",
        "elements": [1, 1],
        "coords": [0.0, 0.0, 0.0, 0.0, 0.0, 0.74],
    },
    {
        "name": "HF",
        "elements": [9, 1],
        "coords": [0.0, 0.0, 0.0, 0.0, 0.0, 0.917],
    },
    {
        "name": "H2O",
        "elements": [8, 1, 1],
        "coords": [
            0.0,
            0.0,
            0.1173,
            0.0,
            0.7572,
            -0.4692,
            0.0,
            -0.7572,
            -0.4692,
        ],
    },
    {
        "name": "NH3",
        "elements": [7, 1, 1, 1],
        "coords": [
            0.0,
            0.0,
            0.1173,
            0.0,
            0.9377,
            -0.2739,
            0.8121,
            -0.4689,
            -0.2739,
            -0.8121,
            -0.4689,
            -0.2739,
        ],
    },
    {
        "name": "CH4",
        "elements": [6, 1, 1, 1, 1],
        "coords": [
            0.0,
            0.0,
            0.0,
            0.6276,
            0.6276,
            0.6276,
            -0.6276,
            0.6276,
            0.6276,
            0.6276,
            -0.6276,
            0.6276,
            -0.6276,
            -0.6276,
            -0.6276,
        ],
    },
    {
        "name": "CH2O",
        "elements": [6, 8, 1, 1],
        "coords": [
            0.0,
            0.0,
            0.5349,
            0.0,
            0.0,
            -0.6701,
            0.0,
            0.9426,
            1.1165,
            0.0,
            -0.9426,
            1.1165,
        ],
    },
    {
        "name": "C2H4",
        "elements": [6, 6, 1, 1, 1, 1],
        "coords": [
            0.0,
            0.0,
            0.6695,
            0.0,
            0.0,
            -0.6695,
            0.0,
            0.9289,
            1.2321,
            0.0,
            -0.9289,
            1.2321,
            0.0,
            0.9289,
            -1.2321,
            0.0,
            -0.9289,
            -1.2321,
        ],
    },
    {
        "name": "C6H6",
        "elements": [6] * 6 + [1] * 6,
        "coords": [
            round(float(radius * f(k * np.pi / 3)), 6) if f else 0.0
            for radius in (1.397, 2.481)
            for k in range(6)
            for f in (np.cos, np.sin, None)
        ],
    },
]


def atom_spec(case: dict) -> list:
    atoms = []
    for z, (x, y, z_) in zip(
        case["elements"], np.array(case["coords"]).reshape(-1, 3)
    ):
        atoms.append((int(z), (float(x), float(y), float(z_))))
    return atoms


def select_active_space(mol, mo_energy: np.ndarray) -> tuple[list[int], list[int]]:
    """Mirror of `spectroscopy::stda_uvvis::select_active_space`."""
    n_occ = mol.nelectron // 2
    nao = mol.nao_nr()
    homo = mo_energy[n_occ - 1]
    lumo = mo_energy[n_occ] if n_occ < nao else homo + 1.0

    occ_cutoff = max(
        homo - OCC_WINDOW_EV / HARTREE_TO_EV, CORE_FLOOR_EV / HARTREE_TO_EV
    )
    virt_cutoff = lumo + VIRT_WINDOW_EV / HARTREE_TO_EV

    occ_idx = [i for i in range(n_occ) if mo_energy[i] >= occ_cutoff]
    if not occ_idx:
        n_include = min(max(n_occ, 1), 3)
        occ_idx = list(range(n_occ - n_include, n_occ))
    virt_idx = [a for a in range(n_occ, nao) if mo_energy[a] <= virt_cutoff]
    return occ_idx, virt_idx


def tda_matrix(
    mo_eri: np.ndarray,
    mo_energy: np.ndarray,
    occ_idx: list[int],
    virt_idx: list[int],
) -> np.ndarray:
    """A matrix of the (Tamm-Dancoff) singles response in the MO basis.

    A_{ia,jb} = delta_ij delta_ab (eps_a - eps_i) + 2 (ia|jb) - (ij|ab)

    with the chemist-notation MO ERIs.
    """
    n_occ, n_virt = len(occ_idx), len(virt_idx)
    dim = n_occ * n_virt
    amat = np.zeros((dim, dim))
    for i1, i in enumerate(occ_idx):
        for a1, a in enumerate(virt_idx):
            k1 = i1 * n_virt + a1
            amat[k1, k1] = mo_energy[a] - mo_energy[i]
            for i2, j in enumerate(occ_idx):
                for a2, b in enumerate(virt_idx):
                    k2 = i2 * n_virt + a2
                    val = 2.0 * mo_eri[i, a, j, b]
                    val -= mo_eri[i, j, a, b]
                    amat[k1, k2] += val
    return amat


def monopole_integrals(mol, coeff, overlap):
    """Atomic charges of every orbital product, and the damped kernels of sTDA."""
    values, vectors = np.linalg.eigh(overlap)
    orthogonal = (vectors * np.sqrt(values)) @ vectors.T @ coeff
    charges = np.zeros((mol.natm, coeff.shape[1], coeff.shape[1]))
    for mu, label in enumerate(mol.ao_labels(fmt=False)):
        charges[label[0]] += np.outer(orthogonal[mu], orthogonal[mu])

    ax = EXCHANGE_FRACTION
    alpha = 1.42 + 0.48 * ax
    beta = 0.20 + 1.83 * ax
    hardness = np.array([HARDNESS[int(z)] for z in mol.atom_charges()])
    eta = (hardness[:, None] + hardness[None]) / 2
    xyz = mol.atom_coords()
    distance = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    exchange = (distance**alpha + eta**-alpha) ** (-1 / alpha)
    coulomb = (distance**beta + (ax * eta) ** -beta) ** (-1 / beta)
    return charges, exchange, coulomb


def stda_reference(mol, mo_energy, coeff, overlap, occ_idx, virt_idx, dipoles):
    """Energies (eV) and oscillator strengths of the published sTDA."""
    charges, kernel_k, kernel_j = monopole_integrals(mol, coeff, overlap)
    ov = charges[:, occ_idx][:, :, virt_idx]
    oo = charges[:, occ_idx][:, :, occ_idx]
    vv = charges[:, virt_idx][:, :, virt_idx]
    dim = len(occ_idx) * len(virt_idx)
    amat = 2 * np.einsum("Aia,AB,Bjb->iajb", ov, kernel_k, ov, optimize=True)
    amat -= np.einsum("Aij,AB,Bab->iajb", oo, kernel_j, vv, optimize=True)
    amat = amat.reshape(dim, dim)
    gaps = mo_energy[virt_idx][None] - mo_energy[occ_idx][:, None]
    amat += np.diag(gaps.ravel())
    return solve(amat, dipoles)


def solve(amat, dipoles):
    """Lowest roots of a singlet A matrix: energies (eV) and oscillator strengths."""
    values, vectors = np.linalg.eigh(amat)
    moments = np.sqrt(2.0) * vectors.T @ dipoles
    strengths = 2.0 / 3.0 * values * (moments**2).sum(axis=1)
    return (
        [float(e) * HARTREE_TO_EV for e in values[:N_ROOTS]],
        [float(f) for f in strengths[:N_ROOTS]],
    )


def run() -> Report:
    cases = []
    for case in MOLECULES:
        mol = gto.M(
            atom=atom_spec(case),
            basis="sto-3g",
            unit="Angstrom",
            charge=0,
            spin=0,
            verbose=0,
        )
        mf = pyscf_scf.RHF(mol)
        mf.conv_tol = 1e-12
        mf.max_cycle = 512
        e_tot = float(mf.kernel())
        mo_energy = np.asarray(mf.mo_energy)
        coeff = np.asarray(mf.mo_coeff)
        overlap = np.asarray(mf.get_ovlp())
        nao = mol.nao_nr()

        # --- PySCF references (every orbital) -----------------------------
        # The Davidson iteration of PySCF misses roots if it follows only the
        # requested ones (the third state of benzene, for example).
        n_followed = N_ROOTS + 8
        td = tdscf.TDA(mf)
        td.nstates = n_followed
        td.kernel()
        tda_ev = [float(e) * HARTREE2EV for e in td.e[:N_ROOTS]]
        tda_osc = [float(x) for x in td.oscillator_strength()[:N_ROOTS]]

        tdhf = tdscf.TDHF(mf)
        tdhf.nstates = n_followed
        tdhf.kernel()
        tdhf_ev = [float(e) * HARTREE2EV for e in tdhf.e[:N_ROOTS]]
        tdhf_osc = [float(x) for x in tdhf.oscillator_strength()[:N_ROOTS]]

        # --- active space (sci-form's window selection) -------------------
        occ_idx, virt_idx = select_active_space(mol, mo_energy)
        mo_eri = ao2mo.full(mol, coeff, compact=False).reshape(nao, nao, nao, nao)
        dipoles = np.einsum("xij,ip,jq->pqx", mol.intor("int1e_r"), coeff, coeff)
        occupied, virtual = list(range(mol.nelectron // 2)), list(range(mol.nelectron // 2, nao))
        complete, _ = solve(
            tda_matrix(mo_eri, mo_energy, occupied, virtual),
            dipoles[occupied][:, virtual].reshape(-1, 3),
        )
        assert np.allclose(complete, tda_ev, atol=1e-4, rtol=0), case["name"]
        dipoles = dipoles[occ_idx][:, virt_idx].reshape(-1, 3)
        tda_act_ev, tda_act_osc = solve(
            tda_matrix(mo_eri, mo_energy, occ_idx, virt_idx),
            dipoles,
        )
        stda_ev, stda_osc = stda_reference(
            mol, mo_energy, coeff, overlap, occ_idx, virt_idx, dipoles
        )

        cases.append(
            {
                "name": case["name"],
                "elements": case["elements"],
                "coords": case["coords"],
                "n_basis": int(nao),
                "n_electrons": int(mol.nelectron),
                "e_tot": e_tot,
                "mo_energy": [float(x) for x in mo_energy],
                "occ_active": [int(i) for i in occ_idx],
                "virt_active": [int(a) for a in virt_idx],
                "tda_ev": tda_ev,
                "tda_oscillator": tda_osc,
                "tdhf_ev": tdhf_ev,
                "tdhf_oscillator": tdhf_osc,
                "tda_active_ev": tda_act_ev,
                "tda_active_oscillator": tda_act_osc,
                "stda_ref_ev": stda_ev,
                "stda_ref_oscillator": stda_osc,
            }
        )

    payload = {
        "reference": REFERENCE,
        "basis": "sto-3g",
        "generated": time.strftime("%Y-%m-%d"),
        "config": {
            "occ_window_ev": OCC_WINDOW_EV,
            "virt_window_ev": VIRT_WINDOW_EV,
            "n_roots": N_ROOTS,
            "exchange_fraction": EXCHANGE_FRACTION,
            "core_floor_ev": CORE_FLOOR_EV,
        },
        "cases": cases,
    }
    report = Report(
        ficha="F77",
        observable="stda_vs_pyscf_tda_max_abs_ev",
        reference_tool=f"{REFERENCE} tdscf.TDA / tdscf.TDHF",
        units="eV / dimensionless (oscillator strength)",
        tolerance=0.01,
        level="L2",
        n_cases=len(cases),
        metric="max_abs",
        value=float("nan"),
        notes=(
            "sTDA with monopole integrals vs PySCF TD-SCF. "
            "Measured by tests/pyscf_parity.rs::f77_stda_uvvis."
        ),
    )
    emit_fixture_report("pyscf_stda.json", payload, report)
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode",
        nargs="?",
        default="all",
        choices=["all"],
        help="which fixtures to generate (default: all)",
    )
    parser.parse_args()
    run()
    print("fixtures -> tests/fixtures/validation/pyscf_stda.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
