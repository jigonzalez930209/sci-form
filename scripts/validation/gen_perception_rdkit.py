#!/usr/bin/env python3
"""Generate tests/fixtures/validation/perception_rdkit.json.

RDKit reference for everything that is derived from the molecular graph:
aromaticity, hybridisation, MMFF94 atom types and charges, Gasteiger charges
and the MMFF94/UFF energies of a distorted (non-planar) geometry. The SMILES
list is explicit so that the fixture can be regenerated; it covers the MMFF94
types that occur in neutral, cationic and anionic organic molecules.

Usage: python scripts/validation/gen_perception_rdkit.py   (needs rdkit)
"""

import json
import pathlib
import random

import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as FF

SMILES = """
CCO CC(=O)O CC(=O)[O-] CC(=O)OC CC(N)=O CC(=O)NC CN(C)C C[NH3+] C[N+](C)(C)C
CC#N CC#C C=C=C C[N+]#[C-] CN=[N+]=[N-] C=[N+]=[N-] C=NO C/C=N/C CN=NC CN=O
NC(N)=O NC(N)=S NC(N)=[NH2+] CC(N)=[NH2+] C[NH+]=C(N)N C=[NH+]C NC(=[NH2+])NC
NN=C NC#N C=CN C=CO Oc1ccccc1 Nc1ccccc1 [O-]c1ccccc1 CC[O-] O [OH3+]
C1CC1 C1CCC1 C1=CCC1 C1=CC1 C1CO1 CS CSC CSSC CS(C)=O CS(C)(=O)=O
CS(N)(=O)=O CS(=O)(=O)[O-] CS(=O)[O-] CS(=O)(=O)[N-]C COS(=O)(=O)O CC(=O)[S-]
CC(C)=S C[S-] C=S=O C[S+](C)C CP(C)C CP(C)(C)=O COP(=O)(O)O COP(=O)([O-])[O-]
C[P+](C)(C)C C[Si](C)(C)C CF CCl CBr CI [O-]Cl(=O)(=O)=O
c1ccccc1 c1ccncc1 c1cc[nH+]cc1 c1cc[n+]([O-])cc1 C[N+](=O)[O-] CO[N+](=O)[O-]
C[N+](C)(C)[O-] C=[N+](C)[O-] O=[N+]([O-])c1ccc[n+]([O-])c1
c1cc[nH]c1 c1ccoc1 c1ccsc1 c1cnc[nH]1 c1c[nH+]c[nH]1 c1cn[nH]c1 c1cocn1 c1cscn1
c1nnn[nH]1 c1nnn[n-]1 c1cc[n-]c1 c1nonc1 Cn1cc[n+](C)c1 c1cn[n+]([O-])[nH]1
c1ccc2[nH]ccc2c1 c1ccc2occc2c1 c1ccc2ncccc2c1 c1ccc2ccccc2c1 c1ccn2ccnc2c1
c1ccn2cccc2c1 c1ncc2[nH]cnc2n1 Cn1cnc2c1c(=O)n(C)c(=O)n2C O=c1cc[nH]cc1
O=c1cccc[nH]1 O=c1cc[nH]c(=O)[nH]1 O=C1C=CC(=O)C=C1 O=c1cccccc1 O=c1ccocc1
O=c1[nH]c2ccccc2o1 Cn1cc[nH]c1=S N=c1occo1 c1ccc2c(c1)Cc1ccccc1-2 c1ccc(-c2ccccc2)cc1
C1=Cc2ccccc2Nc2ccccc21 CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21 O=C1c2ccccc2C(=O)c2ccccc21
CC(=O)Oc1ccccc1C(=O)O CC(C)Cc1ccc(C(C)C(=O)O)cc1 CC1(C)SC2C(NC(=O)Cc3ccccc3)C(=O)N2C1C(=O)O
Nc1ccc(S(=O)(=O)Nc2ncccn2)cc1 O=C(NCc1ccccc1)c1cccs1 COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1
""".split()

OUT = (
    pathlib.Path(__file__).resolve().parents[2]
    / "tests/fixtures/validation/perception_rdkit.json"
)


def reference(smiles, rng):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(mol, randomSeed=7) != 0:
        raise SystemExit(f"cannot embed {smiles}")
    # Random displacements make every term, out-of-plane included, contribute.
    conf = mol.GetConformer()
    coords = [
        [round(x + rng.uniform(-0.08, 0.08), 4) for x in conf.GetAtomPosition(i)]
        for i in range(mol.GetNumAtoms())
    ]
    for i, xyz in enumerate(coords):
        conf.SetAtomPosition(i, xyz)

    entry = {
        "smiles": smiles,
        "elements": [a.GetAtomicNum() for a in mol.GetAtoms()],
        "coords": [x for xyz in coords for x in xyz],
        "aromatic_bonds": sorted(
            sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
            for b in mol.GetBonds()
            if b.GetIsAromatic()
        ),
        "hybridization": [
            str(a.GetHybridization()) for a in mol.GetAtoms() if a.GetAtomicNum() > 1
        ],
        "canonical": Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=False),
    }
    # The MMFF functions change the bond orders of the molecule they are given.
    copy = Chem.Mol(mol)
    props = FF.MMFFGetMoleculeProperties(copy)
    if props is not None:
        n = range(mol.GetNumAtoms())
        entry["mmff_types"] = [props.GetMMFFAtomType(i) for i in n]
        entry["mmff_charges"] = [round(props.GetMMFFPartialCharge(i), 6) for i in n]
        field = FF.MMFFGetMoleculeForceField(copy, props, nonBondedThresh=1e9)
        entry["mmff_energy"] = field.CalcEnergy()
    if FF.UFFHasAllMoleculeParams(mol):
        entry["uff_energy"] = FF.UFFGetMoleculeForceField(
            mol, vdwThresh=1e9
        ).CalcEnergy()
    AllChem.ComputeGasteigerCharges(mol)
    entry["gasteiger"] = [
        round(a.GetDoubleProp("_GasteigerCharge"), 6) for a in mol.GetAtoms()
    ]
    return entry


def main():
    rng = random.Random(1)
    molecules = [reference(s, rng) for s in SMILES]
    types = sorted({t for m in molecules for t in m.get("mmff_types", [])})
    print(f"{len(molecules)} molecules, {len(types)} MMFF94 types: {types}")
    data = {
        "generator": "scripts/validation/gen_perception_rdkit.py",
        "rdkit": rdkit.__version__,
        "molecules": molecules,
    }
    OUT.write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
