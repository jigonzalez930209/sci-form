"""ASE Atoms and Calculator interoperability helpers for sci-form."""

from __future__ import annotations

from typing import List, Optional, Tuple

KCAL_MOL_TO_EV = 0.0433641153087705

try:
    from ase.calculators.calculator import Calculator as _BaseCalculator, all_changes  # type: ignore
except ImportError:
    all_changes = ["positions", "numbers", "cell", "pbc"]

    class _BaseCalculator:  # type: ignore
        """Minimal fallback when ASE is not installed."""

        implemented_properties = ["energy", "forces"]

        def __init__(self, **kwargs):
            self.parameters = dict(kwargs)
            self.results = {}
            self.atoms = None


def _require_ase():
    try:
        from ase import Atoms  # type: ignore
    except ImportError as exc:
        raise ImportError(
            "ASE is required for sci_form.interop.ase. Install it with `pip install ase`."
        ) from exc
    return Atoms


def from_ase_atoms(atoms) -> Tuple[List[int], "object"]:
    """Extract `(elements, coords_nx3)` from an `ase.Atoms` object in Å (`float64`)."""
    import numpy as np

    elements = [int(z) for z in atoms.get_atomic_numbers()]
    coords = np.ascontiguousarray(atoms.get_positions(), dtype=np.float64)
    return elements, coords


def to_ase_atoms(
    smiles: str,
    seed: int = 42,
    conformer=None,
):
    """Build an `ase.Atoms` object from a SMILES string (or existing `ConformerResult`)."""
    import numpy as np
    import sci_form

    Atoms = _require_ase()
    if conformer is None:
        conformer = sci_form.embed(smiles, seed=seed)
    if getattr(conformer, "error", None) is not None:
        raise RuntimeError(f"sci_form.embed failed: {conformer.error}")
    coords = np.asarray(conformer.coords, dtype=np.float64).reshape(-1, 3)
    return Atoms(numbers=list(conformer.elements), positions=coords)


class SciFormCalculator(_BaseCalculator):
    """ASE Calculator backed by sci-form engines (`uff`, `mmff94`, `pm3`, `gfn0`, `gfn1`, `gfn2`).

    All energies are returned in **eV** and all forces (`-gradient`) in **eV/Å**,
    matching ASE's native unit conventions.
    """

    implemented_properties = ["energy", "forces"]

    def __init__(self, method: str = "gfn2", smiles: Optional[str] = None, **kwargs):
        super().__init__(method=method, smiles=smiles, **kwargs)
        self.method = method.lower()
        self.smiles = smiles

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        import numpy as np
        import sci_form

        if hasattr(super(), "calculate"):
            try:
                super().calculate(atoms, list(properties), system_changes)
            except NotImplementedError:
                pass
        if atoms is None:
            atoms = self.atoms
        if atoms is None:
            raise ValueError("No ASE Atoms object provided.")

        elements, coords = from_ase_atoms(atoms)
        n_atoms = len(elements)
        flat = np.ascontiguousarray(coords, dtype=np.float64).reshape(-1)

        if self.method == "uff":
            if not self.smiles:
                raise ValueError("`smiles` is required on SciFormCalculator when method='uff'.")
            e_kcal, grad_flat = sci_form.compute_uff_gradient(self.smiles, flat)
            energy_ev = float(e_kcal) * KCAL_MOL_TO_EV
            forces_ev_a = -np.asarray(grad_flat, dtype=np.float64).reshape(n_atoms, 3) * KCAL_MOL_TO_EV
            self.results = {"energy": energy_ev, "forces": forces_ev_a}
            return

        if self.method == "mmff94":
            if not self.smiles:
                raise ValueError("`smiles` is required on SciFormCalculator when method='mmff94'.")
            e_kcal = sci_form.compute_mmff94_energy(self.smiles, flat)
            self.results = {"energy": float(e_kcal) * KCAL_MOL_TO_EV}
            return

        if self.method == "pm3":
            res = sci_form.compute_pm3(elements, coords)
            grad_res = sci_form.compute_pm3_gradient(elements, flat.tolist())
            forces_ev_a = -np.asarray(grad_res.gradients, dtype=np.float64).reshape(n_atoms, 3)
            self.results = {"energy": float(res.total_energy), "forces": forces_ev_a}
            return

        if self.method == "gfn0":
            res = sci_form.compute_xtb(elements, coords)
            self.results = {"energy": float(res.total_energy)}
            return

        if self.method == "gfn1":
            res = sci_form.compute_gfn1(elements, coords)
            self.results = {"energy": float(res.total_energy)}
            return

        if self.method in ("gfn2", "xtb"):
            res = sci_form.compute_gfn2(elements, coords)
            grad_res = sci_form.compute_xtb_gradient(elements, flat.tolist())
            forces_ev_a = -np.asarray(grad_res.gradients, dtype=np.float64).reshape(n_atoms, 3)
            self.results = {"energy": float(res.total_energy), "forces": forces_ev_a}
            return

        raise ValueError(
            f"Unsupported SciFormCalculator method {self.method!r}. "
            "Supported: 'uff', 'mmff94', 'pm3', 'gfn0', 'gfn1', 'gfn2'."
        )
