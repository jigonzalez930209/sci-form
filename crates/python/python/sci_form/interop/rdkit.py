"""RDKit molecule and conformer interoperability helpers for sci-form."""

from __future__ import annotations

from typing import List, Optional, Tuple


def _require_rdkit():
    try:
        from rdkit import Chem  # type: ignore
        from rdkit.Geometry import Point3D  # type: ignore
    except ImportError as exc:
        raise ImportError(
            "RDKit is required for sci_form.interop.rdkit. "
            "Install it with `pip install rdkit` or `conda install -c conda-forge rdkit`."
        ) from exc
    return Chem, Point3D


def from_rdkit_mol(mol, conf_id: int = -1) -> Tuple[List[int], "object"]:
    """Extract `(elements, coords_nx3)` from an RDKit `Mol`.

    Returns atomic numbers `List[int]` and a `float64` NumPy array of shape `(N, 3)` in Å.
    """
    import numpy as np

    _require_rdkit()
    elements = [int(atom.GetAtomicNum()) for atom in mol.GetAtoms()]
    if mol.GetNumConformers() == 0:
        raise ValueError("RDKit Mol has no conformers.")
    conf = mol.GetConformer(conf_id)
    n_atoms = mol.GetNumAtoms()
    coords = np.empty((n_atoms, 3), dtype=np.float64)
    for i in range(n_atoms):
        pos = conf.GetAtomPosition(i)
        coords[i, 0] = pos.x
        coords[i, 1] = pos.y
        coords[i, 2] = pos.z
    return elements, coords


def to_rdkit_mol(
    smiles: str,
    coords=None,
    seed: int = 42,
    conformer=None,
):
    """Build an RDKit `Mol` with a 3D conformer from a SMILES string and coordinates (or `sci_form.embed`)."""
    import numpy as np
    import sci_form

    Chem, Point3D = _require_rdkit()
    if conformer is None and coords is None:
        conformer = sci_form.embed(smiles, seed=seed)
        if conformer.error is not None:
            raise RuntimeError(f"sci_form.embed failed: {conformer.error}")
        coords_arr = np.asarray(conformer.coords, dtype=np.float64).reshape(-1, 3)
    elif conformer is not None:
        coords_arr = np.asarray(conformer.coords, dtype=np.float64).reshape(-1, 3)
    else:
        coords_arr = np.asarray(coords, dtype=np.float64).reshape(-1, 3)

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() != coords_arr.shape[0]:
        raise ValueError(
            f"Atom count mismatch: RDKit molecule has {mol.GetNumAtoms()} atoms "
            f"but coords has {coords_arr.shape[0]} rows."
        )
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        x, y, z = float(coords_arr[i, 0]), float(coords_arr[i, 1]), float(coords_arr[i, 2])
        conf.SetAtomPosition(i, Point3D(x, y, z))
    mol.AddConformer(conf, assignId=True)
    return mol
