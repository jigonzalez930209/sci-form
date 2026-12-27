#!/usr/bin/env python3
"""Python binding integration tests for sci-form.

Run with pytest against an installed `sci_form` wheel:

    maturin build --release --out dist
    pip install dist/sciforma-*.whl
    pytest tests/integration/test_python_integration.py -v

Every public entry point of the `sci_form` surface is exercised at least
once, so a binding that silently changes shape or returns a fabricated value
is caught here rather than by a user.
"""

from __future__ import annotations

import json
import math
import warnings

import pytest

sci_form = pytest.importorskip("sci_form")

# Small water-like geometry: elements, flat coordinates, and a 3-vector form.
E = [6, 6, 8]
C = [0.0, 0.0, 0.0, 1.2, 0.6, 0.0, 2.4, 0.6, 0.0]
# Ethanol (9 atoms) with 27 coordinates.
CCO = [
    0.0, 0.0, 0.0,
    1.2, 0.6, 0.0,
    2.4, 0.6, 0.0,
    0.0, 0.1, 1.5,
    0.0, 0.2, 2.4,
    0.0, -0.1, 1.5,
    0.0, -0.2, 2.4,
    -0.1, 1.5, 0.6,
    -0.2, 2.4, 0.6,
]


def finite(*values) -> bool:
    return all(isinstance(v, (int, float)) and math.isfinite(v) for v in values)


# ─── Core embedding and parsing ──────────────────────────────────────────────


def test_version():
    assert sci_form.version().startswith("sci-form")


def test_embed():
    result = sci_form.embed("CCO", seed=42)
    assert result.error is None
    assert result.num_atoms == 9
    assert len(result.coords) == 27
    # `Vec<u8>` is exposed as `bytes` by PyO3; the element list is
    # `list(result.elements)`.
    assert list(result.elements) == [6, 6, 8, 1, 1, 1, 1, 1, 1]
    positions = result.get_positions()
    assert len(positions) == 9
    assert all(len(p) == 3 for p in positions)


def test_embed_coords_into_zero_copy_contract():
    from array import array

    buffer = array("d", [0.0]) * 27
    n_atoms = sci_form.embed_coords_into("CCO", buffer, seed=42)
    assert n_atoms == 9
    assert buffer[0] == pytest.approx(-0.8930637240409851, abs=1e-12)
    assert buffer[1] == pytest.approx(0.06926389038562775, abs=1e-12)
    assert buffer[2] == pytest.approx(0.06360100954771042, abs=1e-12)

    short = array("d", [7.0]) * 26
    with pytest.raises(ValueError):
        sci_form.embed_coords_into("CCO", short, seed=42)
    assert all(value == 7.0 for value in short)

    readonly = memoryview(buffer).toreadonly()
    with pytest.raises(ValueError):
        sci_form.embed_coords_into("CCO", readonly, seed=42)
    with pytest.raises(ValueError):
        sci_form.embed_coords_into("CCO", array("f", [0.0]) * 27, seed=42)
    with pytest.raises(ValueError):
        sci_form.embed_coords_into("CCO", memoryview(buffer)[::2], seed=42)

    untouched = array("d", [3.0]) * 27
    with pytest.raises(ValueError):
        sci_form.embed_coords_into("not_a_smiles", untouched, seed=42)
    assert all(value == 3.0 for value in untouched)


def test_embed_batch():
    results = sci_form.embed_batch(["CCO", "CCC"], seed=42)
    assert len(results) == 2
    assert all(r.num_atoms > 0 for r in results)


def test_embed_diverse():
    conformers = sci_form.embed_diverse("CCO", 3, 1.0, 42)
    assert 1 <= len(conformers) <= 3
    assert all(conformer.error is None for conformer in conformers)
    assert all(conformer.coords for conformer in conformers)
    for cutoff in [0.0, -1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.embed_diverse("CCO", 3, cutoff, 42)


def test_parse():
    # The parser adds implicit hydrogens, so benzene has 6 C + 6 H.
    parsed = sci_form.parse("c1ccccc1")
    assert parsed["num_atoms"] == 12
    assert parsed["num_bonds"] == 12
    assert len(parsed["atoms"]) == 12


def test_canonical_smiles_is_order_independent():
    assert sci_form.to_canonical_smiles("OCC") == sci_form.to_canonical_smiles("CCO")
    assert sci_form.to_canonical_smiles("C(F)(Cl)(Br)I") == "FC(Cl)(Br)I"
    assert sci_form.to_canonical_smiles("[Na+].[Cl-]") == "[Cl-].[Na+]"
    assert (
        sci_form.to_canonical_smiles("[Cl-].[Na+]")
        == "[Cl-].[Na+]"
    )
    for smiles in ("", "   ", "Q", "C1CC"):
        with pytest.raises(ValueError):
            sci_form.to_canonical_smiles(smiles)


# ─── Charges, surface, electrostatics ────────────────────────────────────────


def test_charges():
    result = sci_form.compute_charges("CCO")
    assert len(result.charges) == 9
    assert result.iterations == 30
    assert result.total_charge == pytest.approx(-2.7755575615628914e-17, abs=1e-15)
    assert result.converged is True
    assert result.charges[0] == pytest.approx(-0.04183875391825285, abs=1e-12)
    assert sci_form.charges("CCO").total_charge == pytest.approx(
        result.total_charge, abs=1e-15
    )
    for smiles in ["", "   ", "Q", "C(", "C1CC"]:
        with pytest.raises(ValueError):
            sci_form.compute_charges(smiles)


def test_charges_configured():
    result = sci_form.compute_charges_configured("CCO")
    assert len(result.charges) == 9
    assert result.iterations == 6
    assert result.converged is False
    assert result.charges[0] == pytest.approx(-0.04182525705714308, abs=1e-12)
    longer = sci_form.compute_charges_configured("CCO", max_iter=12)
    assert longer.iterations == 12
    assert longer.charges[0] == pytest.approx(-0.04183848615477239, abs=1e-12)
    for kwargs in [
        {"max_iter": -1},
        {"max_iter": 0},
        {"initial_damping": 0.0},
        {"initial_damping": 1.5},
        {"initial_damping": float("nan")},
        {"convergence_threshold": -1.0},
        {"convergence_threshold": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_charges_configured("CCO", **kwargs)
    for smiles in ("", "   ", "C1CC"):
        with pytest.raises(ValueError):
            sci_form.compute_charges_configured(smiles)


def test_sasa():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = sci_form.compute_sasa([8, 1, 1], water)
    assert result.probe_radius == 1.4 and result.num_points == 0
    assert len(result.atom_sasa) == 3
    assert result.total_sasa == pytest.approx(121.6332155479927, abs=1e-9)
    assert result.atom_sasa[0] == pytest.approx(53.8275036005982, abs=1e-9)
    assert sci_form.sasa(E, C).total_sasa > 0.0
    for elements in ([0, 1, 1], [119, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_sasa(elements, water)
    for probe in (-1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            sci_form.compute_sasa([8, 1, 1], water, probe_radius=probe)


def test_population():
    result = sci_form.population(E, C)
    assert len(result.mulliken_charges) == 3
    assert finite(*result.mulliken_charges)
    assert len(result.mulliken_populations) > len(result.mulliken_charges)

    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    pop = sci_form.compute_population([8, 1, 1], water)
    assert pop.mulliken_charges == pytest.approx(
        [-0.8804282055563801, 0.4402141027781873, 0.4402141027781873], abs=1e-12
    )
    assert pop.lowdin_charges == pytest.approx(
        [-0.6935431965276626, 0.34677159826382586, 0.34677159826382586], abs=1e-12
    )
    assert pop.mulliken_populations == pytest.approx(
        [
            1.737041776665739,
            2.0000000000000027,
            1.3305454387667108,
            1.81284099012393,
            0.5597858972218127,
            0.5597858972218127,
        ],
        abs=1e-12,
    )
    assert pop.total_charge_mulliken == pytest.approx(0.0, abs=1e-12)
    assert pop.total_charge_lowdin == pytest.approx(0.0, abs=1e-12)
    assert pop.charge_conservation_error < 1e-12
    assert pop.homo_energy == pytest.approx(-14.800000000000024, abs=1e-12)
    assert pop.lumo_energy == pytest.approx(-0.2611896622853143, abs=1e-12)
    assert pop.gap == pytest.approx(14.538810337714697, abs=1e-12)

    eht = sci_form.solve_eht([5], [0.0, 0.0, 0.0])
    boron = sci_form.compute_population([5], [0.0, 0.0, 0.0])
    assert eht.n_electrons == 3
    assert boron.homo_energy == pytest.approx(eht.homo_energy, abs=1e-12)
    assert boron.lumo_energy == pytest.approx(eht.lumo_energy, abs=1e-12)
    assert boron.gap == pytest.approx(eht.gap, abs=1e-12)

    with pytest.raises(ValueError):
        sci_form.compute_population([8, 1], [0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_population([], [])
    broken = water.copy()
    broken[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.compute_population([8, 1, 1], broken)
    with pytest.raises(ValueError):
        sci_form.compute_population([2], [0.0, 0.0, 0.0])


def test_dipole_returns_finite_3_vector():
    result = sci_form.compute_dipole(E, C)
    assert len(result.vector) == 3
    assert finite(*result.vector)
    assert finite(result.magnitude)
    assert result.unit == "Debye"

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    h2o = sci_form.compute_dipole([8, 1, 1], water)
    assert h2o.vector == pytest.approx(
        (1.5166208649128694, 1.9603955104346722, 0.0), abs=1e-12
    )
    assert h2o.magnitude == pytest.approx(2.478565997753838, abs=1e-12)
    assert h2o.nuclear_dipole == pytest.approx(
        (3.4449246537300007, 4.45400222337, 0.0), abs=1e-12
    )
    assert h2o.electronic_dipole == pytest.approx(
        (-1.9283037888171304, -2.493606712935328, 0.0), abs=1e-12
    )

    for coords in [water[:-1], water + [1.0], [], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]]:
        with pytest.raises(ValueError):
            sci_form.compute_dipole([8, 1, 1], coords)
    for invalid_z in (0, 119, 104):
        with pytest.raises(ValueError):
            sci_form.compute_dipole([invalid_z, 1, 1], water)


def test_esp_grid_has_origin_dims_and_values():
    grid = sci_form.esp(E, C, spacing=0.5, padding=1.0)
    assert len(grid.origin) == 3
    assert finite(*grid.origin)
    assert len(grid.dims) == 3
    assert len(grid.values) == grid.dims[0] * grid.dims[1] * grid.dims[2]
    assert finite(*grid.values[:8])
    with pytest.raises(ValueError):
        sci_form.esp(E, C, spacing=0.0)


def test_dos():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = sci_form.compute_dos([8, 1, 1], water)
    assert len(result.energies) == len(result.total_dos) == 500
    assert result.energies[0] == -30.0 and result.energies[-1] == 5.0
    assert result.energies[1] == pytest.approx(-29.929859719438877, abs=1e-12)
    assert result.sigma == 0.3
    assert result.total_dos[0] == pytest.approx(4.235099171023379e-26, abs=1e-30)
    assert max(result.total_dos) == pytest.approx(1.486306473294003, abs=1e-12)
    assert sci_form.dos(E, C).sigma == 0.3
    for kwargs in [
        {"sigma": 0.0},
        {"sigma": -1.0},
        {"sigma": float("nan")},
        {"n_points": -1},
        {"n_points": 0},
        {"n_points": 1},
        {"e_min": 5.0, "e_max": -30.0},
        {"e_min": float("nan")},
        {"e_max": float("inf")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_dos([8, 1, 1], water, **kwargs)
    with pytest.raises(ValueError):
        sci_form.compute_dos([8, 1, 1], water[:-1])
    for invalid_z in (0, 119, 104):
        with pytest.raises(ValueError):
            sci_form.compute_dos([invalid_z], [0.0, 0.0, 0.0])


def test_dos_multimethod():
    result = sci_form.compute_dos_multimethod(E, C)
    assert len(result.energies) == len(result.total_dos)
    assert result.gap > 0.0

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    expected = {
        "eht": (6, -14.800000000000008, -0.24947397393836696, 14.550526026061634),
        "pm3": (6, -12.3334224527889, 4.078555849741843, 16.41197830253074),
        "xtb": (6, -12.176969511655383, 2.4622610263824396, 14.639230538037822),
        "gfn1": (8, -13.620885348543013, -4.292044171573016, 9.328841176969997),
        "gfn2": (6, -12.176969511655383, 2.4622610263824396, 14.639230538037822),
        "hf3c": (7, -10.64592845477208, 16.472896732086202, 27.11882518685828),
    }
    for method, (n_orb, homo, lumo, gap) in expected.items():
        dos = sci_form.compute_dos_multimethod(
            [8, 1, 1], water, method, sigma=0.3, e_min=-30.0, e_max=5.0, n_points=64
        )
        assert dos.method == method
        assert len(dos.energies) == len(dos.total_dos) == 64
        assert len(dos.orbital_energies) == n_orb
        assert dos.homo_energy == pytest.approx(homo, abs=1e-9)
        assert dos.lumo_energy == pytest.approx(lumo, abs=1e-9)
        assert dos.gap == pytest.approx(gap, abs=1e-9)
        assert all(
            math.isfinite(value)
            for value in dos.energies + dos.total_dos + dos.orbital_energies
        )

    for coords in [water[:-1], water + [1.0], []]:
        with pytest.raises(ValueError):
            sci_form.compute_dos_multimethod([8, 1, 1], coords, "eht")
    with pytest.raises(ValueError):
        sci_form.compute_dos_multimethod(
            [8, 1, 1],
            [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0],
            "eht",
        )
    with pytest.raises(ValueError):
        sci_form.compute_dos_multimethod([], [], "eht")
    with pytest.raises(ValueError):
        sci_form.compute_dos_multimethod([8, 1, 1], water, "eht", sigma=0.0)


def test_rmsd():
    result = sci_form.rmsd([0, 0, 0, 1, 0, 0], [0, 0, 0, 1, 0, 0])
    assert result.rmsd == pytest.approx(0.0, abs=1e-12)
    assert sci_form.compute_rmsd(
        [0, 0, 0, 1, 0, 0], [0, 0, 0, 2, 0, 0]
    ).rmsd == pytest.approx(0.5, abs=1e-12)
    for coords, reference in [
        ([0, 0, 0], [0, 0, 0, 1, 0, 0]),
        ([0, 0, 0, 1], [0, 0, 0, 1]),
        ([0, 0, 0, float("nan"), 0, 0], [0, 0, 0, 1, 0, 0]),
        ([0, 0, 0, 1, 0, 0], [0, 0, 0, float("inf"), 0, 0]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_rmsd(coords, reference)


def test_rmsd_matrix():
    a = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
    b = [0.0, 0.0, 0.0, 1.1, 0.0, 0.0, 0.0, 1.0, 0.0]
    matrix = sci_form.compute_rmsd_matrix([a, b])
    assert matrix[0][0] == 0.0 and matrix[1][1] == 0.0
    assert matrix[0][1] == pytest.approx(0.04424601044161834, abs=1e-12)
    assert matrix[1][0] == matrix[0][1]
    assert sci_form.compute_rmsd_matrix([]) == []
    assert sci_form.compute_rmsd_matrix([a]) == [[0.0]]
    for broken in [
        [a, b[:-1]],
        [a, []],
        [[0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, 0.0, 1.0, 0.0]],
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_rmsd_matrix(broken)


# ─── Force fields and electronic structure ───────────────────────────────────


def test_uff_energy():
    assert finite(sci_form.uff_energy("CCO", CCO))
    with pytest.raises(ValueError):
        sci_form.compute_uff_energy("CCO", [0.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_uff_energy("not_a_smiles", CCO)


def test_uff_gradient_matches_energy_and_finite_difference():
    coords = list(sci_form.embed("CCO", 42).coords)
    energy, gradient = sci_form.compute_uff_gradient("CCO", coords)
    assert energy == pytest.approx(sci_form.compute_uff_energy("CCO", coords), abs=1e-12)
    assert len(gradient) == len(coords)
    assert all(math.isfinite(value) for value in gradient)

    # Central difference of the energy surface must match the analytic gradient.
    step = 1e-5
    for index in (0, 3, 12):
        plus = list(coords)
        minus = list(coords)
        plus[index] += step
        minus[index] -= step
        numeric = (
            sci_form.compute_uff_energy("CCO", plus)
            - sci_form.compute_uff_energy("CCO", minus)
        ) / (2.0 * step)
        assert gradient[index] == pytest.approx(numeric, abs=1e-4)

    for args in [("CCO", [0.0, 0.0, 0.0]), ("not_a_smiles", coords)]:
        with pytest.raises(ValueError):
            sci_form.compute_uff_gradient(*args)
    bad = list(coords)
    bad[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.compute_uff_gradient("CCO", bad)


def test_uff_aromatic_heuristic_and_geometry_validation():
    coords = list(sci_form.embed("c1ccccc1", 42).coords)
    result = sci_form.compute_uff_energy_with_aromatic_heuristics("c1ccccc1", coords)
    assert result.aromatic_bond_count == 6
    assert result.raw_energy_kcal_mol == pytest.approx(13.816634907943163, abs=1e-9)
    assert result.aromatic_stabilization_kcal_mol == pytest.approx(-0.48, abs=1e-12)
    assert result.corrected_energy_kcal_mol == pytest.approx(
        13.336634907943163, abs=1e-9
    )
    assert len(result.notes) == 2

    bad = coords.copy()
    bad[0] = float("nan")
    for fn in (
        sci_form.compute_uff_energy,
        sci_form.compute_uff_energy_breakdown,
        sci_form.compute_uff_energy_with_aromatic_heuristics,
    ):
        with pytest.raises(ValueError):
            fn("c1ccccc1", bad)
        with pytest.raises(ValueError):
            fn("", [])
    with pytest.raises(ValueError):
        sci_form.compute_uff_energy_with_aromatic_heuristics("Q", coords)


def test_mmff94_energy():
    assert finite(sci_form.mmff94_energy("CCO", CCO))
    coords = list(sci_form.embed("CCO", 42).coords)
    energy = sci_form.compute_mmff94_energy("CCO", coords)
    assert energy == pytest.approx(2.3253890756250906, abs=1e-9)

    bad = coords.copy()
    bad[0] = float("nan")
    for fn in (
        sci_form.compute_mmff94_energy,
        sci_form.compute_mmff94_energy_breakdown,
    ):
        with pytest.raises(ValueError):
            fn("CCO", bad)
        with pytest.raises(ValueError):
            fn("", [])
        with pytest.raises(ValueError):
            fn("CCO", coords[:-1])


def test_pm3():
    assert finite(sci_form.pm3_calculate(E, C).total_energy)


def test_gfn1():
    result = sci_form.gfn1_calculate(E, C)
    assert finite(result.total_energy)
    canonical = sci_form.compute_gfn1(E, C)
    assert canonical.total_energy == pytest.approx(-236.4411894435867, rel=1e-12)
    assert canonical.total_energy == pytest.approx(result.total_energy, rel=1e-12)
    for elements in ([0, 1, 1], [-1, 1, 1], [119, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_gfn1(elements, C)
    for bad in ([float("nan"), 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0],
                [float("inf"), 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0]):
        with pytest.raises(ValueError):
            sci_form.compute_gfn1([8, 1, 1], bad)


def test_gfn2():
    result = sci_form.gfn2_calculate(E, C)
    assert finite(result.total_energy)
    canonical = sci_form.compute_gfn2(E, C)
    assert canonical.total_energy == pytest.approx(-220.90199774844868, rel=1e-12)
    assert canonical.total_energy == pytest.approx(result.total_energy, rel=1e-12)
    for elements in ([0, 1, 1], [-1, 1, 1], [119, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_gfn2(elements, C)


def test_hf3c():
    water = [8, 1, 1]
    coords = [
        -0.005703079979866743,
        0.3851587176322937,
        0.0,
        -0.7960779666900635,
        -0.1946749985218048,
        0.0,
        0.8017809987068176,
        -0.1904837042093277,
        0.0,
    ]
    result = sci_form.compute_hf3c(water, coords)
    assert result.converged is True
    assert result.scf_iterations == 10
    assert (result.n_basis, result.n_electrons) == (7, 10)
    assert result.energy == pytest.approx(-74.96969139078661, abs=1e-10)
    assert result.hf_energy == pytest.approx(-74.96293224449488, abs=1e-10)
    assert result.d3_energy == pytest.approx(-0.0026317759655851217, abs=1e-12)
    assert result.gcp_energy == pytest.approx(0.027330522748152015, abs=1e-12)
    assert result.srb_energy == pytest.approx(-0.031457893074300414, abs=1e-12)
    assert result.energy == pytest.approx(
        result.hf_energy
        + result.d3_energy
        + result.gcp_energy
        + result.srb_energy,
        abs=1e-12,
    )
    assert len(result.orbital_energies) == 7
    assert all(math.isfinite(value) for value in result.orbital_energies)
    assert len(result.mulliken_charges) == 3
    assert result.cis is not None
    assert result.cis.error is None
    assert 1 <= len(result.cis.excitations) <= 5
    first = result.cis.excitations[0]
    assert first.energy > 0.0
    assert first.energy_ev == pytest.approx(first.energy * 27.21138602, abs=1e-9)
    assert first.wavelength_nm > 0.0
    assert math.isfinite(first.oscillator_strength)
    assert len(first.dominant_transition) == 2

    no_cis = sci_form.compute_hf3c(water, coords, n_cis_states=0)
    assert no_cis.cis is None
    assert no_cis.energy == pytest.approx(result.energy, abs=1e-12)

    alias = sci_form.hf3c_calculate(water, coords)
    assert alias.energy == pytest.approx(result.energy, abs=1e-12)

    for kwargs in ({"max_scf_iter": 0}, {"n_cis_states": -1}):
        with pytest.raises(ValueError):
            sci_form.compute_hf3c(water, coords, **kwargs)
    for elements in ([0, 1, 1], [119, 1, 1], [2, 1, 1], [6, 1, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_hf3c(elements, coords[: len(elements) * 3])
    with pytest.raises(ValueError):
        sci_form.compute_hf3c(water, coords[:-1])


def test_cisd():
    result = sci_form.compute_cisd(E, C, n_states=3)
    assert len(result.excitations) <= 3
    assert finite(result.correlation_energy)
    assert result.scf_converged
    assert result.n_basis > 0
    assert result.n_occupied > 0
    assert finite(result.scf_energy)

    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    cisd = sci_form.compute_cisd([8, 1, 1], water, n_states=2)
    assert cisd.approximation == "full"
    assert cisd.n_csfs == 141
    assert cisd.correlation_energy == pytest.approx(-0.04885002271124961, abs=1e-12)
    assert cisd.scf_energy == pytest.approx(-74.96302312869669, abs=1e-9)
    assert cisd.scf_converged is True
    assert (cisd.n_basis, cisd.n_occupied) == (7, 5)
    assert len(cisd.excitations) == 2
    first = cisd.excitations[0]
    assert first.energy == pytest.approx(0.4191404324575245, abs=1e-12)
    assert first.energy_ev == pytest.approx(11.405392104191437, abs=1e-9)
    assert first.wavelength_nm == pytest.approx(108.70664670479528, abs=1e-9)
    assert first.oscillator_strength == pytest.approx(1.9991114563340457e-27, abs=1e-12)
    assert first.dominant_transition == [[4, 5]]
    assert first.character == "singles"
    assert first.singles_weight == pytest.approx(0.9643154491140016, abs=1e-12)

    many = sci_form.compute_cisd([1, 1], [0.0, 0.0, 0.0, 0.0, 0.0, 0.74], n_states=999)
    assert many.n_csfs == 4
    assert len(many.excitations) == 3


def test_cisd_rejects_invalid_inputs():
    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    for n_states in [0, -1]:
        with pytest.raises(ValueError):
            sci_form.compute_cisd(E, C, n_states=n_states)
    with pytest.raises(ValueError):
        sci_form.compute_cisd([2], [0.0, 0.0, 0.0], 1)
    for elements, coords in [([], []), ([8, 1, 1], water[:-1])]:
        with pytest.raises(ValueError):
            sci_form.compute_cisd(elements, coords, 1)
    broken = water.copy()
    broken[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.compute_cisd([8, 1, 1], broken, 1)


def test_eht():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = sci_form.solve_eht([8, 1, 1], water)
    assert result.n_electrons == 8
    assert result.homo_energy == pytest.approx(-14.800000000000008, abs=1e-12)
    assert result.lumo_energy == pytest.approx(-0.24947397393836696, abs=1e-12)
    assert result.gap == pytest.approx(14.550526026061634, abs=1e-12)
    assert result.homo_index == 3 and result.lumo_index == 4
    assert len(result.energies) == 6
    assert sci_form.eht_calculate([8, 1, 1], water).gap == pytest.approx(
        result.gap, abs=1e-12
    )
    # 0.0 means "use the default" on every surface; explicit 1.75 matches it.
    assert sci_form.solve_eht([8, 1, 1], water, k=0.0).gap == pytest.approx(
        result.gap, abs=1e-12
    )
    assert sci_form.solve_eht([8, 1, 1], water, k=1.75).gap == pytest.approx(
        result.gap, abs=1e-12
    )
    for k in [-1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.solve_eht([8, 1, 1], water, k=k)
    for coords in [
        water[:-1],
        water + [1.0],
        [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0],
    ]:
        with pytest.raises(ValueError):
            sci_form.solve_eht([8, 1, 1], coords)


def test_eht_support():
    support = sci_form.eht_support(E)
    assert support.supported_elements == [6, 8]
    assert support.provisional_elements == []
    assert support.unsupported_elements == []
    assert not support.has_transition_metals

    iron = sci_form.eht_support([26, 17, 17])
    assert iron.level == "experimental"
    assert iron.has_transition_metals is True
    assert iron.provisional_elements == [26]

    lanthanum = sci_form.eht_support([57])
    assert lanthanum.level == "experimental"
    assert lanthanum.has_transition_metals is False
    assert lanthanum.provisional_elements == [57]

    unsupported = sci_form.eht_support([118])
    assert unsupported.level == "unsupported"
    assert unsupported.unsupported_elements == [118]


def test_eht_orbital_mesh():
    mesh = sci_form.eht_orbital_mesh(E, C, 0)
    assert set(mesh) >= {"vertices", "normals", "indices"}
    assert len(mesh["vertices"]) == len(mesh["normals"])
    assert mesh["isovalue"] == pytest.approx(0.02)
    for mo_index in (-1, 1.5, 99):
        with pytest.raises(ValueError):
            sci_form.eht_orbital_mesh(E, C, mo_index)
    for kwargs in (
        {"isovalue": float("nan")},
        {"isovalue": float("inf")},
        {"spacing": 0.0},
    ):
        with pytest.raises(ValueError):
            sci_form.eht_orbital_mesh(E, C, 0, **kwargs)
    for elements in ([0, 1, 1], [-1, 1, 1], [119, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.eht_orbital_mesh(elements, C, 0)


def test_eht_gradient():
    assert finite(sci_form.compute_eht_gradient(E, C).rms_gradient)

    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    gradient = sci_form.compute_eht_gradient([8, 1, 1], water)
    assert gradient.energy == pytest.approx(-174.53896064216153, abs=1e-6)
    assert gradient.rms_gradient == pytest.approx(0.3131940435949464, abs=1e-6)
    assert gradient.max_gradient == pytest.approx(0.6634382205837168, abs=1e-6)
    flat = [component for vector in gradient.gradients for component in vector]
    assert flat == pytest.approx(
        [
            0.0,
            0.0,
            -0.040939267438568905,
            0.0,
            -0.6634382205837168,
            0.020469633719292946,
            0.0,
            0.6634382205837168,
            0.020469633719292946,
        ],
        abs=1e-6,
    )
    net = [sum(vector[i] for vector in gradient.gradients) for i in range(3)]
    assert net == pytest.approx([0.0, 0.0, 0.0], abs=1e-6)

    with pytest.raises(ValueError):
        sci_form.compute_eht_gradient([8, 1], [0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_eht_gradient([119], [0.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_eht_gradient([], [])
    broken = water.copy()
    broken[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.compute_eht_gradient([8, 1, 1], broken)


def test_optimize_geometry_eht():
    result = sci_form.optimize_geometry_eht(E, C, max_steps=3)
    assert result.energy == pytest.approx(-260.6383642437266, rel=1e-8)
    assert result.n_steps == 3
    assert result.converged is False
    assert result.rms_gradient == pytest.approx(0.13748343795498674, rel=1e-4)
    assert len(result.positions) == len(E)
    assert len(result.energies) == 4
    assert all(finite(value) for value in result.energies)
    # up to 3.4.0 every molecule dissociated on this surface
    water = sci_form.optimize_geometry_eht(
        [8, 1, 1], [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    )
    assert water.converged is True
    o, h1, h2 = water.positions
    assert math.dist(o, h1) == pytest.approx(0.958, abs=0.02)
    assert math.dist(o, h2) == pytest.approx(0.958, abs=0.02)
    for kwargs in (
        {"max_steps": 0},
        {"max_steps": -1},
        {"max_steps": 1.5},
        {"grad_threshold": 0.0},
        {"energy_threshold": float("nan")},
        {"step_size": -1.0},
    ):
        with pytest.raises(ValueError):
            sci_form.optimize_geometry_eht(E, C, **kwargs)
    for elements in ([0, 1, 1], [-1, 1, 1], [300, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.optimize_geometry_eht(elements, C, max_steps=2)
    with pytest.raises(ValueError):
        sci_form.optimize_geometry_eht(E, C[:-1], max_steps=2)
    bad_coords = C[:]
    bad_coords[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.optimize_geometry_eht(E, bad_coords, max_steps=2)


def test_eht_or_uff_fallback():
    methane = sci_form.embed("C", 42)
    result = sci_form.eht_or_uff_fallback(
        "C", list(methane.elements), list(methane.coords), True
    )
    assert result["mode"] == "eht"
    assert result["support_level"] == "supported"
    assert result["gap"] == pytest.approx(18.660708237493097, abs=1e-12)
    assert finite(result["homo_energy"], result["lumo_energy"], result["gap"])

    fallback = sci_form.compute_eht_or_uff_fallback(
        "[Fe]", [26], [0.0, 0.0, 0.0], False
    )
    assert fallback["mode"] == "uff_fallback"
    assert fallback["support_level"] == "experimental"
    assert fallback["energy_kcal_mol"] == 0.0
    assert "experimental mode is disabled" in fallback["reason"]

    iron = sci_form.compute_eht_or_uff_fallback("[Fe]", [26], [0.0, 0.0, 0.0], True)
    assert iron["mode"] == "eht"
    assert iron["support_level"] == "experimental"

    for elements, coords in [([], []), ([26], [float("nan"), 0.0, 0.0])]:
        with pytest.raises(ValueError):
            sci_form.compute_eht_or_uff_fallback("[Fe]", elements, coords, True)


# ─── ML, descriptors and ANI ─────────────────────────────────────────────────


def test_ml_descriptors_and_prediction():
    assert finite(sci_form.ml_descriptors("CCO").molecular_weight)
    assert finite(sci_form.ml_predict("CCO").logp)

    ethanol = sci_form.compute_ml_descriptors("CCO")
    assert ethanol.molecular_weight == pytest.approx(46.06900000000002, abs=1e-12)
    assert (ethanol.n_heavy_atoms, ethanol.n_hydrogens, ethanol.n_bonds) == (3, 6, 8)
    assert ethanol.n_rotatable_bonds == 2
    assert (ethanol.n_hbd, ethanol.n_hba) == (1, 1)
    assert ethanol.fsp3 == pytest.approx(1.0, abs=1e-12)
    assert ethanol.total_abs_charge == pytest.approx(0.8770485170010166, abs=1e-12)
    assert ethanol.max_charge == pytest.approx(0.2100322802789859, abs=1e-12)
    assert ethanol.min_charge == pytest.approx(-0.39668550458225543, abs=1e-12)
    assert ethanol.wiener_index == pytest.approx(82.0, abs=1e-12)
    assert ethanol.n_rings == 0
    assert ethanol.n_aromatic == 0
    assert ethanol.balaban_j == pytest.approx(4.1447263667447585, abs=1e-12)

    benzene = sci_form.compute_ml_descriptors("c1ccccc1")
    assert benzene.n_aromatic == 6
    assert benzene.n_rings == 1
    assert benzene.total_abs_charge == pytest.approx(0.7473192980309791, abs=1e-12)
    assert benzene.balaban_j == pytest.approx(3.6035674514745475, abs=1e-12)
    prediction = sci_form.predict_ml_properties("c1ccccc1")
    assert prediction.logp == pytest.approx(1.24057, abs=1e-9)
    assert prediction.molar_refractivity == pytest.approx(42.929232, abs=1e-9)
    assert prediction.log_solubility == pytest.approx(-1.8458658999999997, abs=1e-9)
    assert prediction.lipinski_violations == 0
    assert prediction.lipinski_passes is True
    assert prediction.druglikeness == pytest.approx(1.0, abs=1e-12)

    iron = sci_form.compute_ml_descriptors("[Fe]")
    assert iron.n_heavy_atoms == 1
    assert iron.total_abs_charge == 0.0
    assert finite(sci_form.predict_ml_properties("[Fe]").logp)

    for smiles in ["", "   ", "Q"]:
        with pytest.raises(ValueError):
            sci_form.compute_ml_descriptors(smiles)
        with pytest.raises(ValueError):
            sci_form.predict_ml_properties(smiles)


def test_whim():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    whim = sci_form.compute_whim([8, 1, 1], water)
    assert whim.total_spread == pytest.approx(0.09829944658414025, abs=1e-12)
    assert whim.lambda_ == pytest.approx(
        [0.06415439404180337, 0.034145052542336886, 0.0], abs=1e-12
    )
    for coords in [water[:-1], water + [1.0], []]:
        with pytest.raises(ValueError):
            sci_form.compute_whim([8, 1, 1], coords)


def test_rdf():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    rdf = sci_form.compute_rdf([8, 1, 1], water)
    assert len(rdf.radii) == 128
    assert rdf.n_pairs == 3
    assert rdf.radii[:3] == pytest.approx((0.046875, 0.140625, 0.234375), abs=1e-12)
    assert rdf.rdf_unweighted[0] == pytest.approx(1.9343065328287554e-36, abs=1e-45)
    for coords in [water[:-1], water + [1.0], []]:
        with pytest.raises(ValueError):
            sci_form.compute_rdf([8, 1, 1], coords)
    for kwargs in [
        {"beta": 0.0},
        {"beta": float("nan")},
        {"r_max": 0.0},
        {"r_max": float("nan")},
        {"n_points": 1},
        {"charges": [1.0]},
        {"charges": [1.0, 2.0, float("nan")]},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_rdf([8, 1, 1], water, **kwargs)


def test_getaway():
    getaway = sci_form.compute_getaway(E, C)
    assert finite(getaway.hat_total, getaway.r_total, getaway.h_mean)

    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    result = sci_form.compute_getaway([8, 1, 1], water)
    assert result.leverages == pytest.approx(
        [0.6666666666666666, 0.6666666666666666, 0.6666666666666666], abs=1e-12
    )
    assert result.hat_autocorrelation == pytest.approx(
        [1.3333333333333333, 0.6666666666666666, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        abs=1e-12,
    )
    assert result.r_autocorrelation == pytest.approx(
        [1.3921145418283023, 0.4402183483007572, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        abs=1e-12,
    )
    assert result.hat_total == pytest.approx(1.0, abs=1e-12)
    assert result.r_total == pytest.approx(0.9161664450645297, abs=1e-12)
    assert result.h_information == pytest.approx(1.0986122886681096, abs=1e-12)
    assert result.h_max == pytest.approx(0.6666666666666666, abs=1e-12)
    assert result.h_mean == pytest.approx(0.6666666666666666, abs=1e-12)
    assert result.max_lag == 8

    for max_lag in (0, -1, 10001):
        with pytest.raises(ValueError):
            sci_form.compute_getaway([8, 1, 1], water, max_lag=max_lag)
    for bonds in ([[0, 0]], [[0, 5]]):
        with pytest.raises(ValueError):
            sci_form.compute_getaway([8, 1, 1], water, bonds=bonds)
    for elements, coords in [([], []), ([8, 1, 1], water[:-1])]:
        with pytest.raises(ValueError):
            sci_form.compute_getaway(elements, coords)
    broken = water.copy()
    broken[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.compute_getaway([8, 1, 1], broken)


def test_ani():
    from pathlib import Path

    toy = Path(__file__).resolve().parents[1] / "fixtures" / "ani_toy.safetensors"
    model = sci_form.AniModel.from_path(str(toy))
    result = sci_form.ani_calculate(E, C, model)
    assert len(result.forces) == 3
    assert finite(result.energy)
    for element in (9, 16, 17):
        assert finite(sci_form.compute_ani([element], [0.0, 0.0, 0.0], model).energy)
    for element in (0, 2, 119, 104):
        with pytest.raises(ValueError):
            sci_form.compute_ani([element], [0.0, 0.0, 0.0], model)


def test_aevs_tm():
    result = sci_form.compute_aevs_tm(E, C)
    assert result.n_atoms == 3
    assert result.aev_length == 176256
    assert len(result.aevs) == 3
    assert all(len(row) == result.aev_length for row in result.aevs)
    assert all(math.isfinite(value) for row in result.aevs for value in row)
    for element in (0, 2, 119, 104):
        with pytest.raises(ValueError):
            sci_form.compute_aevs_tm([element], [0.0, 0.0, 0.0])
    for elements, coords in [
        ([], []),
        ([8, 1, 1], C[:-1]),
        ([8, 1, 1], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_aevs_tm(elements, coords)


def test_train_random_forest():
    model = sci_form.train_random_forest([[0.0], [1.0], [2.0], [3.0]], [0.0, 1.0, 2.0, 3.0])
    assert model.model_type == "random_forest"
    assert model.n_estimators == 100 and model.n_samples == 4
    assert model.predictions == pytest.approx([1.505] * 4, abs=1e-12)
    assert model.train_rmse == pytest.approx(1.118045169033881, abs=1e-12)
    assert finite(model.train_rmse)
    for kwargs in (
        {"n_trees": -1},
        {"n_trees": 1.5},
        {"max_depth": -1},
        {"max_depth": 1.5},
        {"min_samples_split": 1.0},
        {"min_samples_leaf": -1},
    ):
        with pytest.raises(ValueError):
            sci_form.train_random_forest([[0.0], [1.0]], [0.0, 1.0], **kwargs)


def test_train_gradient_boosting():
    model = sci_form.train_gradient_boosting([[0.0], [1.0], [2.0], [3.0]], [0.0, 1.0, 2.0, 3.0])
    assert model.model_type == "gradient_boosting"
    assert model.n_estimators == 100 and model.n_samples == 4
    assert model.predictions == pytest.approx([1.510925865628068] * 4, abs=1e-12)
    assert model.train_rmse == pytest.approx(1.1180873733924923, abs=1e-12)
    assert finite(model.train_rmse)
    for kwargs in (
        {"n_estimators": -1},
        {"n_estimators": 1.5},
        {"max_depth": -1},
        {"max_depth": 1.5},
        {"min_samples_split": 1.0},
        {"min_samples_leaf": -1},
    ):
        with pytest.raises(ValueError):
            sci_form.train_gradient_boosting([[0.0], [1.0]], [0.0, 1.0], **kwargs)


# ─── Spectroscopy, IR and NMR ────────────────────────────────────────────────


def test_vibrational_analysis():
    result = sci_form.vibrational_analysis(E, C)
    assert result.n_atoms == 3
    assert len(result.modes) == 3 * 3


def test_ir_spectrum():
    result = sci_form.ir_spectrum(E, C)
    assert len(result.wavenumbers) == len(result.intensities)


def test_ir_spectrum_broadened():
    result = sci_form.compute_ir_spectrum_broadened(E, C, gamma=10.0, n_points=200)
    assert len(result.wavenumbers) == 200
    assert result.wavenumbers[0] == 400.0
    assert result.wavenumbers[-1] == pytest.approx(3999.9999999999995, abs=1e-12)
    assert result.gamma == 10.0
    assert max(result.intensities) == pytest.approx(99.21354618145782, rel=1e-6)
    assert len(result.peaks) == 2
    assert len(result.notes) == 2
    for peak in result.peaks:
        assert isinstance(peak.assignment, str)
    for n_points in (0, 1, -1):
        with pytest.raises(ValueError):
            sci_form.compute_ir_spectrum_broadened(E, C, n_points=n_points)
    with pytest.raises(ValueError):
        sci_form.compute_ir_spectrum_broadened(E, C, gamma=0.0)
    with pytest.raises(ValueError):
        sci_form.compute_ir_spectrum_broadened(E, C, method="nope")
    with pytest.raises(ValueError):
        sci_form.compute_ir_spectrum_broadened(E, C, step_size=0.0)


def test_assign_peaks():
    result = sci_form.assign_peaks([3600.0], [80.0], [1, 1])
    assert len(result.assignments) == 1


def test_nmr_shifts():
    result = sci_form.predict_nmr_shifts("CCO")
    assert len(result.h_shifts) == 6
    assert len(result.c_shifts) == 2
    assert result.h_shifts[0].shift_ppm == pytest.approx(1.11, abs=1e-9)
    assert result.h_shifts[0].environment == "sp3_methyl"
    assert result.h_shifts[0].confidence == 0.75
    assert result.h_shifts[3].shift_ppm == pytest.approx(3.57, abs=1e-9)
    assert result.h_shifts[5].shift_ppm == 2.5
    assert result.c_shifts[0].shift_ppm == pytest.approx(16.9, abs=1e-9)
    assert result.c_shifts[1].shift_ppm == pytest.approx(55.8, abs=1e-9)
    assert all(
        math.isfinite(shift.shift_ppm) and 0.0 <= shift.confidence <= 1.0
        for shift in result.h_shifts + result.c_shifts
    )
    for smiles in ("", "   ", "Q", "C1CC"):
        with pytest.raises(ValueError):
            sci_form.predict_nmr_shifts(smiles)


def test_dropped_fragments_raise_a_warning():
    """``CCO.O`` is computed as ethanol: say so instead of hiding it."""
    with pytest.warns(UserWarning, match="3 of 12 atoms"):
        assert sci_form.parse("CCO.O").num_atoms == 9
    for call in (sci_form.embed, sci_form.compute_charges, sci_form.compute_tpsa,
                 sci_form.predict_nmr_shifts, sci_form.compute_ml_descriptors):
        with pytest.warns(UserWarning, match="fragments"):
            call("CCO.O")
    for call in (sci_form.embed_batch, sci_form.compute_ecfp_batch):
        with pytest.warns(UserWarning, match="fragments") as caught:
            assert len(call(["CCO", "CCO.O", "CC.O"])) == 3
        assert len(caught) == 2
    with pytest.warns(UserWarning, match="fragments"):
        sci_form.search_conformers_with_uff("CCO.O", 2, 42, 0.5)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sci_form.parse("CCO")
        sci_form.embed_batch(["CCO", "CC"])


def test_heavy_atom_descriptors():
    aspirin = sci_form.compute_ml_descriptors("CC(=O)Oc1ccccc1C(=O)O")
    assert aspirin.n_rotatable_bonds == 5
    assert aspirin.n_rotatable_bonds_heavy == 3
    butane = sci_form.compute_ml_descriptors("CCCC")
    assert butane.wiener_index_heavy == 10.0
    assert butane.wiener_index > butane.wiener_index_heavy


def test_coincident_atoms_are_an_error():
    elements, coords = [8, 1, 1], [0.0, 0.0, 0.0, 0.0, 0.76, 0.59, 0.0, 0.0, 0.0]
    for call in (sci_form.compute_pm3, sci_form.compute_xtb):
        with pytest.raises(ValueError, match="coincide"):
            call(elements, coords)


def test_nmr_shifts_for_nucleus_contract():
    h = sci_form.predict_nmr_shifts_for_nucleus("CCO", "1H")
    assert isinstance(h, list) and len(h) == 6
    assert h[0].shift_ppm == pytest.approx(1.11, abs=1e-9)
    assert h[0].environment == "sp3_methyl"

    carbon = sci_form.predict_nmr_shifts_for_nucleus("CCO", "13C")
    assert [shift.shift_ppm for shift in carbon] == pytest.approx([16.9, 55.8], abs=1e-9)

    deuterium = sci_form.predict_nmr_shifts_for_nucleus("CCO", "2H")
    assert len(deuterium) == 6
    assert deuterium[0].shift_ppm == pytest.approx(1.11, abs=1e-9)
    assert deuterium[0].environment.endswith("_relative")
    assert len(sci_form.predict_nmr_shifts_for_nucleus("CCO", "proton")) == 6
    assert sci_form.predict_nmr_shifts_for_nucleus("CCO", "35Cl") == []

    chlorine = sci_form.predict_nmr_shifts_for_nucleus("[Cl]", "35Cl")
    assert len(chlorine) == 1
    assert chlorine[0].shift_ppm == pytest.approx(-25.5, abs=1e-12)

    for smiles in ("", "not_a_smiles"):
        with pytest.raises(ValueError):
            sci_form.predict_nmr_shifts_for_nucleus(smiles, "1H")
    with pytest.raises(ValueError):
        sci_form.predict_nmr_shifts_for_nucleus("CCO", "nope")


def test_nmr_conditions():
    plain = sci_form.predict_nmr_shifts("CCO")
    dmso = sci_form.predict_nmr_shifts("CCO", solvent="DMSO-d6")
    assert dmso.h_shifts[5].shift_ppm > plain.h_shifts[5].shift_ppm + 1
    assert dmso.c_shifts[1].shift_ppm == plain.c_shifts[1].shift_ppm

    def carboxyl(**conditions):
        return sci_form.predict_nmr_shifts("CC(=O)O", **conditions).c_shifts[1].shift_ppm

    assert carboxyl(ph=9.0) > carboxyl(ph=2.0) + 3
    assert carboxyl(ph=4.8, pka={3: 1.0}) > carboxyl(ph=4.8)

    ring = sci_form.embed("C1CCCCC1", 42)
    shifts = [s.shift_ppm for s in sci_form.predict_nmr_shifts("C1CCCCC1", coords=ring.coords).h_shifts]
    assert max(shifts) - min(shifts) > 0.2

    for bad in ({"solvent": "mercury"}, {"ph": float("nan")}, {"coords": [0.0, 0.0]}, {"pka": {99: 1.0}}):
        with pytest.raises(ValueError):
            sci_form.predict_nmr_shifts("CCO", **bad)


def test_kpm_sparse_and_width():
    beta = pytest.importorskip("sci_form.beta")
    elements, coords = [8, 1, 1], [0, 0, 0, 0.9572, 0, 0, -0.239987, 0.927297, 0]
    dense = beta.beta_compute_kpm_mulliken(elements, coords)
    sparse = beta.beta_compute_kpm_mulliken(elements, coords, threshold=1e-8)
    assert sparse.mulliken_charges == pytest.approx(dense.mulliken_charges, abs=1e-6)
    hot = beta.beta_compute_kpm_mulliken(elements, coords, temperature=20000.0)
    assert hot.mulliken_charges != pytest.approx(dense.mulliken_charges, abs=1e-6)
    narrow = beta.beta_compute_kpm_dos(elements, coords, width=0.1)
    assert narrow.order > beta.beta_compute_kpm_dos(elements, coords, width=1.0).order
    with pytest.raises(ValueError):
        beta.beta_compute_kpm_dos(elements, coords, width=0.0)
    with pytest.raises(ValueError):
        beta.beta_compute_kpm_mulliken([8, 1, 1], [0.0] * 9)


def test_nmr_couplings():
    assert len(sci_form.nmr_couplings("CCO", CCO)) > 0
    topology = sci_form.predict_nmr_couplings("CCO")
    assert len(topology) == 15
    assert topology[0].j_hz == pytest.approx(12.0, abs=1e-12)
    assert topology[2].j_hz == pytest.approx(7.0, abs=1e-12)
    geometry = sci_form.predict_nmr_couplings("CCO", sci_form.embed("CCO", 42).coords)
    assert len(geometry) == 15
    assert geometry[2].j_hz == pytest.approx(2.9339573205068037, abs=1e-9)
    assert geometry[3].j_hz == pytest.approx(11.923813860432517, abs=1e-9)

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    assert len(sci_form.predict_nmr_couplings("O", water)) == 1
    for smiles in ("", "not_a_smiles"):
        with pytest.raises(ValueError):
            sci_form.predict_nmr_couplings(smiles)
    with pytest.raises(ValueError):
        sci_form.predict_nmr_couplings("CCO", [0.0, 0.0, 0.0])
    for coords in [water[:-1], water + [1.0], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]]:
        with pytest.raises(ValueError):
            sci_form.predict_nmr_couplings("O", coords)


def test_ensemble_j_couplings():
    coords = sci_form.embed("CCO", 42).coords
    couplings = sci_form.compute_ensemble_j_couplings("CCO", [coords], [0.0], 298.15)
    assert len(couplings) == 15
    assert all(math.isfinite(coupling.j_hz) for coupling in couplings)
    assert couplings[0].j_hz == pytest.approx(12.0, abs=1e-12)
    assert couplings[2].j_hz == pytest.approx(2.9339573205068037, abs=1e-9)
    assert couplings[3].j_hz == pytest.approx(11.923813860432517, abs=1e-9)
    for conformers, energies, temperature in [
        ([], [0.0], 298.15),
        ([coords[:-3]], [0.0], 298.15),
        ([coords + [1.0, 2.0, 3.0]], [0.0], 298.15),
        ([coords, coords[:-3]], [0.0, 1.0], 298.15),
        ([coords], [0.0], 0.0),
        ([coords], [float("nan")], 298.15),
        ([[0.0, 0.0, 0.0, float("nan"), 0.0, 0.0] + coords[6:]], [0.0], 298.15),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_ensemble_j_couplings(
                "CCO", conformers, energies, temperature
            )


def test_nmr_spectrum():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = sci_form.compute_nmr_spectrum("O", water, nucleus="1H")
    assert len(result.ppm_axis) == 1000
    assert result.ppm_axis[0] == 12.0 and result.ppm_axis[-1] == 0.0
    assert result.nucleus == "H1" and result.gamma == 0.02
    assert len(result.peaks) == 1
    assert result.peaks[0].shift_ppm == 1.6  # measured in CDCl3: 1.56
    assert result.peaks[0].intensity == 2.0
    assert result.peaks[0].multiplicity == "s"
    assert result.peaks[0].environment == "water_O-H"
    assert len(sci_form.nmr_spectrum("CCO").ppm_axis) > 0
    for coords in [water[:-1], water + [1.0], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]]:
        with pytest.raises(ValueError):
            sci_form.compute_nmr_spectrum("O", coords, nucleus="1H")
    for kwargs in [
        {"gamma": -0.01},
        {"gamma": float("nan")},
        {"gamma": float("inf")},
        {"n_points": -1},
        {"n_points": 0},
        {"n_points": 1},
        {"ppm_min": 10.0, "ppm_max": 0.0},
        {"ppm_min": float("nan")},
        {"nucleus": "foo"},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_nmr_spectrum("O", water, **kwargs)
    for smiles in ("", "   "):
        with pytest.raises(ValueError):
            sci_form.compute_nmr_spectrum(smiles)


def test_hose_codes():
    codes = sci_form.hose_codes("CCO")
    assert len(codes) == 9
    assert all(len(c) == 3 for c in codes)

    exact = sci_form.compute_hose_codes("CCO", 2)
    assert exact[0] == (0, 6, "C/C,H,H,H/H,H,O")
    assert exact[1] == (1, 6, "C/C,H,H,O/H,H,H,H")
    benzene = sci_form.compute_hose_codes("c1ccccc1", 2)
    assert len(benzene) == 12
    assert benzene[0][2] == benzene[1][2] == "C/*C,*C,H/*C,*C,H,H"
    for max_radius in (0, -1, 101):
        with pytest.raises(ValueError):
            sci_form.compute_hose_codes("CCO", max_radius)
    for smiles in ("", "   ", "Q"):
        with pytest.raises(ValueError):
            sci_form.compute_hose_codes(smiles, 2)


def test_stda_uvvis():
    assert len(sci_form.stda_uvvis(E, C).wavelengths_nm) > 0


def test_fluorescence():
    assert len(sci_form.fluorescence_spectrum(E, C).wavelengths_nm) > 0


# ─── Solvation ───────────────────────────────────────────────────────────────


def test_nonpolar_solvation():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = sci_form.compute_nonpolar_solvation([8, 1, 1], water)
    assert result.energy_kcal_mol == pytest.approx(-8.460725614067538, abs=1e-9)
    assert result.total_sasa == pytest.approx(121.6332155479927, abs=1e-9)
    assert sci_form.nonpolar_solvation(E, C).total_sasa > 0.0
    for elements in ([0, 1, 1], [119, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_nonpolar_solvation(elements, water)


def test_alpb_solvation_and_born_radii():
    if not hasattr(sci_form, "compute_alpb_solvation"):
        pytest.skip("the experimental-alpb feature is not built into this wheel")
    water = [0.0, 0.0, 0.0, 0.757, 0.586, 0.0, -0.757, 0.586, 0.0]
    charges = [-0.834, 0.417, 0.417]
    result = sci_form.compute_alpb_solvation([8, 1, 1], water, charges)
    assert result.electrostatic_energy == pytest.approx(-10.756620450688859, abs=1e-9)
    assert result.nonpolar_energy == pytest.approx(0.6081346422326648, abs=1e-9)
    assert result.total_energy == pytest.approx(-10.148485808456194, abs=1e-9)
    assert result.born_radii == pytest.approx(
        [1.474860791359857, 1.2765880380053958, 1.2765880380053958], abs=1e-12
    )
    assert result.alpb_factor == pytest.approx(0.9927734691268697, abs=1e-12)
    radii = sci_form.compute_alpb_born_radii([8, 1, 1], water)
    assert radii.radii == pytest.approx(result.born_radii, abs=1e-12)
    assert radii.intrinsic == pytest.approx([1.52, 1.2, 1.2], abs=1e-12)
    for elements in ([0, 1, 1], [119, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_alpb_solvation(elements, water, charges)
        with pytest.raises(ValueError):
            sci_form.compute_alpb_born_radii(elements, water)
    for kwargs in [
        {"solvent_dielectric": 0.0},
        {"probe_radius": -1.0},
        {"probe_radius": float("nan")},
        {"surface_tension": -0.005},
        {"surface_tension": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_alpb_solvation([8, 1, 1], water, charges, **kwargs)
    for kwargs in [{"probe_radius": -1.0}, {"probe_radius": float("nan")}]:
        with pytest.raises(ValueError):
            sci_form.compute_alpb_born_radii([8, 1, 1], water, **kwargs)
    with pytest.raises(ValueError):
        sci_form.compute_alpb_solvation([8, 1, 1], water[:-1], charges)
    with pytest.raises(ValueError):
        sci_form.compute_alpb_solvation([8, 1, 1], water, charges[:-1])


def test_gb_solvation():
    result = sci_form.gb_solvation(E, C, [0.1, -0.1, 0.0])
    assert finite(result.total_energy_kcal_mol)
    assert finite(result.electrostatic_energy_kcal_mol)

    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    charges = [-0.5460852203904293, 0.2730426101952145, 0.2730426101952145]
    gb = sci_form.compute_gb_solvation([8, 1, 1], water, charges)
    assert gb.electrostatic_energy_kcal_mol == pytest.approx(
        -4.651071419856793, abs=1e-12
    )
    assert gb.nonpolar_energy_kcal_mol == pytest.approx(
        -8.461086387031385, abs=1e-12
    )
    assert gb.total_energy_kcal_mol == pytest.approx(-13.112157806888177, abs=1e-12)
    assert gb.born_radii == pytest.approx(
        [1.4749070900158496, 1.276562635197877, 1.276562635197877], abs=1e-12
    )
    assert (gb.solvent_dielectric, gb.solute_dielectric) == (78.5, 1.0)


def test_gb_solvation_rejects_a_zero_dielectric():
    """C-H4: `solvent_dielectric=0` used to divide by zero and return NaN."""
    with pytest.raises(ValueError):
        sci_form.compute_gb_solvation(E, C, [0.1, -0.1, 0.0], solvent_dielectric=0.0)


def test_gb_solvation_rejects_a_charge_vector_of_the_wrong_length():
    """C-M1: a short charge vector used to index past its end and abort."""
    with pytest.raises(ValueError):
        sci_form.compute_gb_solvation(E, C, [0.1])


def test_gb_solvation_rejects_a_coordinate_vector_of_the_wrong_length():
    """C-M1: a short coordinate array used to panic in the flat->triple split."""
    with pytest.raises(ValueError):
        sci_form.compute_gb_solvation([8, 1, 1], [0.0], [0.1, -0.1, 0.0])


def test_gb_solvation_rejects_a_non_finite_charge():
    with pytest.raises(ValueError):
        sci_form.compute_gb_solvation(E, C, [float("nan"), -0.1, 0.0])


def test_gb_solvation_rejects_a_negative_probe_radius():
    with pytest.raises(ValueError):
        sci_form.compute_gb_solvation(E, C, [0.1, -0.1, 0.0], probe_radius=-1.0)


def test_gb_solvation_keeps_the_vacuum_limit_working():
    result = sci_form.compute_gb_solvation(E, C, [0.1, -0.1, 0.0], solvent_dielectric=1.0)
    assert finite(result.total_energy_kcal_mol)


# ─── Open-shell SCF, gradients, ML and CIF (C-H2) ───────────────────────────


def test_uhf_open_shell_scf():
    """A methyl radical (doublet) must converge and report its orbitals."""
    CH3 = [6, 1, 1, 1]
    CH3_COORDS = [
        0.0, 0.0, 0.0,
        1.09, 0.0, 0.0,
        -0.36, 1.03, 0.0,
        -0.36, -0.52, 0.89,
    ]
    result = sci_form.compute_uhf(CH3, CH3_COORDS, 0, 2)
    assert result.converged
    assert result.total_energy < 0.0
    assert len(result.alpha_orbital_energies) == result.n_basis
    assert len(result.beta_orbital_energies) == result.n_basis
    assert len(result.mulliken_charges) == len(CH3)
    assert finite(result.total_energy, result.s2_expectation)
    # The dense coefficients are exposed row by row.
    assert len(result.alpha_coefficients) == result.n_basis
    assert len(result.alpha_coefficients[0]) == result.n_basis


def test_rohf_open_shell_scf():
    CH3 = [6, 1, 1, 1]
    CH3_COORDS = [
        0.0, 0.0, 0.0,
        1.09, 0.0, 0.0,
        -0.36, 1.03, 0.0,
        -0.36, -0.52, 0.89,
    ]
    result = sci_form.compute_rohf(CH3, CH3_COORDS, 0, 2)
    assert result.converged
    assert result.total_energy == pytest.approx(-39.06767794198453, abs=1e-9)
    assert result.electronic_energy + result.nuclear_repulsion == pytest.approx(
        result.total_energy, abs=1e-10
    )
    assert result.s2_expectation == pytest.approx(0.75, abs=1e-12)
    assert result.spin_contamination == pytest.approx(0.0, abs=1e-12)
    assert (result.n_alpha, result.n_beta, result.n_basis) == (5, 4, 8)
    assert result.homo_energy == pytest.approx(-0.0542714273642725, abs=1e-12)
    assert result.lumo_energy == pytest.approx(0.7230100531661796, abs=1e-12)
    assert result.gap_ev == pytest.approx(21.150906588567533, abs=1e-9)
    assert result.gap_ev == pytest.approx(
        (result.lumo_energy - result.homo_energy) * 27.211386245988, abs=1e-9
    )


def test_uhf_and_rohf_reject_invalid_multiplicity_and_geometry():
    # A methyl radical has 9 electrons: a singlet (multiplicity 1) is
    # impossible, and a multiplicity of 0 does not exist. Multiplicity 10
    # passes the electron-count parity check but needs 9 alpha electrons for
    # only 8 spatial orbitals; it must be an error, not a panic.
    CH3 = [6, 1, 1, 1]
    CH3_COORDS = [
        0.0, 0.0, 0.0,
        1.09, 0.0, 0.0,
        -0.36, 1.03, 0.0,
        -0.36, -0.52, 0.89,
    ]
    for fn in (sci_form.compute_uhf, sci_form.compute_rohf):
        for multiplicity in (0, 1, 10, 20):
            with pytest.raises(ValueError):
                fn(CH3, CH3_COORDS, 0, multiplicity)
        with pytest.raises(ValueError):
            fn(CH3, CH3_COORDS, 10, 2)
        with pytest.raises(ValueError):
            fn([], [], 0, 2)
        broken = CH3_COORDS.copy()
        broken[0] = float("nan")
        with pytest.raises(ValueError):
            fn(CH3, broken, 0, 2)


def test_pm3_gradient():
    water = [8, 1, 1]
    coords = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    result = sci_form.compute_pm3_gradient(water, coords)
    assert len(result.gradients) == 3
    assert result.energy == pytest.approx(-324.8987548272898, abs=1e-9)
    assert result.heat_of_formation == pytest.approx(-53.234594942110505, abs=1e-9)
    assert all(finite(*g) for g in result.gradients)
    for dimension in range(3):
        assert abs(sum(g[dimension] for g in result.gradients)) < 1e-3

    generic = sci_form.compute_pm3_gradient(E, C)
    assert len(generic.gradients) == len(E)
    assert finite(generic.energy, generic.heat_of_formation)

    for bad_elements in ([0, 1, 1], [119, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_pm3_gradient(bad_elements, coords)
    with pytest.raises(ValueError):
        sci_form.compute_pm3_gradient(water, coords[:-1])


def test_xtb_gradient():
    water = [8, 1, 1]
    coords = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    result = sci_form.compute_xtb_gradient(water, coords)
    assert result.energy == pytest.approx(-137.97181728423735, abs=1e-10)
    assert len(result.gradients) == 3
    assert all(finite(*g) for g in result.gradients)
    for dimension in range(3):
        assert abs(sum(g[dimension] for g in result.gradients)) < 1e-3

    generic = sci_form.compute_xtb_gradient(E, C)
    assert len(generic.gradients) == len(E)
    assert finite(generic.energy)

    for bad_elements in ([0, 1, 1], [119, 1, 1], [2, 1, 1]):
        with pytest.raises(ValueError):
            sci_form.compute_xtb_gradient(bad_elements, coords)
    with pytest.raises(ValueError):
        sci_form.compute_xtb_gradient(water, coords[:-1])


def test_uff_energy_breakdown():
    terms = sci_form.compute_uff_energy_breakdown("CCO", CCO)
    assert terms
    assert all(isinstance(kind, str) for kind, _ in terms)
    total = sum(value for _, value in terms)
    assert abs(total - sci_form.compute_uff_energy("CCO", CCO)) < 1e-6


def test_mmff94_energy_breakdown():
    terms = sci_form.compute_mmff94_energy_breakdown("CCO", CCO)
    assert terms
    total = sum(value for _, value in terms)
    assert abs(total - sci_form.compute_mmff94_energy("CCO", CCO)) < 1e-6

    embedded = sci_form.compute_mmff94_energy_breakdown(
        "CCO", list(sci_form.embed("CCO", 42).coords)
    )
    assert [name for name, _ in embedded] == [
        "bond",
        "angle",
        "stretch_bend",
        "torsion",
        "vdw",
    ]
    expected = [
        1.3913486280932996,
        3.1273972497932854,
        -0.7329293668360718,
        -2.21633624454027,
        0.7559088091148465,
    ]
    for (_, value), target in zip(embedded, expected):
        assert value == pytest.approx(target, abs=1e-9)
    assert sum(value for _, value in embedded) == pytest.approx(
        2.3253890756250906, abs=1e-9
    )


def test_tpsa():
    # Ethanol: one hydroxyl (20.23 Å² for the OH fragment set).
    assert sci_form.compute_tpsa("CCO") == pytest.approx(20.23, abs=0.01)
    assert sci_form.compute_tpsa("CCCC") == pytest.approx(0.0, abs=0.01)
    assert sci_form.compute_tpsa("CS") == pytest.approx(38.8, abs=0.01)
    assert sci_form.compute_tpsa("OP(=O)(O)O") == pytest.approx(87.57, abs=0.01)
    with pytest.raises(ValueError):
        sci_form.compute_tpsa("")
    with pytest.raises(ValueError):
        sci_form.compute_tpsa("not_a_smiles")


def test_predict_ensemble():
    result = sci_form.predict_ensemble("CCO")
    assert result.logp == pytest.approx(-0.5850213822006243, abs=1e-12)
    assert result.logp_std == pytest.approx(0.9045703967460684, abs=1e-12)
    assert result.log_solubility == pytest.approx(0.3749356707863932, abs=1e-12)
    assert result.tpsa == pytest.approx(20.23, abs=1e-12)
    assert result.pka_acidic == pytest.approx(13.371400000000001, abs=1e-12)
    assert result.pka_basic is None
    assert result.bbb_permeable is True
    assert result.bbb_score == pytest.approx(0.8, abs=1e-12)
    assert result.confidence == pytest.approx(0.6834003611388759, abs=1e-12)
    assert result.veber.passes is True
    assert finite(result.logp, result.logp_std, result.tpsa, result.confidence)

    for smiles in ("", "   ", "Q", "C1CC"):
        with pytest.raises(ValueError):
            sci_form.predict_ensemble(smiles)


CIF_TEXT = """data_test
_cell_length_a 5.0
_cell_length_b 5.0
_cell_length_c 5.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 Na 0.0 0.0 0.0 1.0
"""


def test_parse_cif():
    structure = sci_form.parse_cif(CIF_TEXT)
    assert structure.data_block == "test"
    assert structure.a == pytest.approx(5.0)
    assert len(structure.atom_sites) == 1
    assert structure.atom_sites[0].label == "Na1"
    assert structure.atom_sites[0].atomic_number == 11
    assert structure.atom_sites[0].occupancy == pytest.approx(1.0)


def test_write_cif_roundtrip():
    structure = sci_form.parse_cif(CIF_TEXT)
    text = sci_form.write_cif(structure)
    assert "data_test" in text
    again = sci_form.parse_cif(text)
    assert again.data_block == structure.data_block
    assert len(again.atom_sites) == len(structure.atom_sites)
    assert again.atom_sites[0].label == structure.atom_sites[0].label


def test_parse_cif_expands_the_symmetry():
    listed = sci_form.parse_cif(CIF_TEXT)
    symmetry = "_symmetry_equiv_pos_as_xyz\n"
    text = CIF_TEXT.replace(
        "loop_\n", f"loop_\n{symmetry}'x,y,z'\n'x+1/2,y+1/2,z+1/2'\n\nloop_\n", 1
    )
    full = sci_form.parse_cif(text, expand_symmetry=True)
    assert len(sci_form.parse_cif(text).atom_sites) == len(listed.atom_sites)
    assert len(full.atom_sites) == 2 * len(listed.atom_sites)


def test_parse_cif_rejects_garbage():
    with pytest.raises(ValueError):
        sci_form.parse_cif("not a cif file")


# ─── Method names (C-H3) ────────────────────────────────────────────────────


def test_ir_spectrum_rejects_a_misspelled_line_shape():
    """The broadening used to fall back to Lorentzian for anything that was
    not "gaussian", so the typo silently changed the spectrum."""
    with pytest.raises(ValueError) as excinfo:
        sci_form.compute_ir_spectrum_broadened(
            E, C, method="pm3", gamma=10.0, wn_min=400.0, wn_max=4000.0,
            n_points=100, broadening="gauassian",
        )
    message = str(excinfo.value)
    assert "gaussian" in message
    assert "lorentzian" in message


def test_dos_multimethod_rejects_an_unknown_method():
    with pytest.raises(ValueError) as excinfo:
        sci_form.compute_dos_multimethod(E, C, "ccsd")
    message = str(excinfo.value)
    for method in ("eht", "pm3", "xtb", "gfn1", "gfn2", "hf3c"):
        assert method in message


def test_orbital_mesh_rejects_an_unknown_method():
    with pytest.raises(ValueError) as excinfo:
        sci_form.compute_orbital_mesh(E, C, "dft", 0, 0.4, 3.0, 0.02)
    message = str(excinfo.value)
    for method in ("eht", "pm3", "xtb", "hf3c"):
        assert method in message


def test_whim_rejects_an_unknown_weighting():
    with pytest.raises(ValueError) as excinfo:
        sci_form.compute_whim(E, C, "gravitational")
    message = str(excinfo.value)
    assert "mass" in message
    assert "volume" in message


# ─── Rings, fingerprints, clustering ─────────────────────────────────────────


def test_sssr():
    assert len(sci_form.sssr("c1ccccc1").rings) == 1
    naphthalene = sci_form.compute_sssr("c1ccc2ccccc2c1")
    assert len(naphthalene.rings) == 2
    assert all(ring.size == 6 for ring in naphthalene.rings)
    assert sci_form.compute_sssr("CCO").rings == []
    for smiles in ("", "not_a_smiles"):
        with pytest.raises(ValueError):
            sci_form.compute_sssr(smiles)


def test_ecfp_and_tanimoto():
    a = sci_form.ecfp("CCO")
    assert a.n_bits > 0
    assert sci_form.tanimoto(a, a) == pytest.approx(1.0)
    assert sci_form.compute_tanimoto(a, a) == pytest.approx(1.0)

    wide = sci_form.compute_ecfp("CCO", n_bits=1024)
    deeper = sci_form.compute_ecfp("CCO", radius=3, n_bits=2048)
    with pytest.raises(ValueError):
        sci_form.compute_tanimoto(a, wide)
    with pytest.raises(ValueError):
        sci_form.compute_tanimoto(a, deeper)
    for kwargs in [
        {"n_bits": 63},
        {"n_bits": -1},
        {"n_bits": (1 << 20) + 1},
        {"radius": -1},
        {"radius": 101},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_ecfp("CCO", **kwargs)
    with pytest.raises(ValueError):
        sci_form.compute_ecfp("")
    with pytest.raises(ValueError):
        sci_form.compute_ecfp_batch([""])
    with pytest.raises(ValueError):
        sci_form.compute_ecfp_batch(["CCO"], n_bits=63)


def test_ecfp_batch():
    assert len(sci_form.compute_ecfp_batch(["CCO", "CCC"])) == 2


def test_butina_cluster_and_filter_diverse():
    a = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0]
    b = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0, 0.0]
    near = sci_form.butina_cluster([a, b], 1.0)
    assert near.n_clusters == 1
    assert near.assignments == [0, 0]
    assert near.centroid_indices == [1]
    assert near.cluster_sizes == [2]
    assert near.rmsd_cutoff == 1.0
    far = sci_form.butina_cluster([a, b], 0.5)
    assert far.n_clusters == 2
    assert far.assignments == [1, 0]
    assert far.centroid_indices == [1, 0]
    assert far.cluster_sizes == [1, 1]
    assert sci_form.filter_diverse([a, b], 1.0) == [1]
    assert sci_form.filter_diverse([a, b], 0.5) == [1, 0]
    for cutoff in [0.0, -1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.butina_cluster([a, b], cutoff)
        with pytest.raises(ValueError):
            sci_form.filter_diverse([a, b], cutoff)
    with pytest.raises(ValueError):
        sci_form.butina_cluster([a, b[:-1]], 1.0)
    assert sci_form.butina_cluster([a], 1.0).n_clusters == 1
    assert sci_form.butina_cluster([], 1.0).n_clusters == 0


# ─── Stereochemistry, graph features, reactivity ─────────────────────────────


def test_stereo_analysis():
    assert sci_form.stereo_analysis("C[C@H](F)Cl").n_stereocenters == 1

    smiles = "C[C@H](F)Cl"
    coords = list(sci_form.embed(smiles, 42).coords)
    result = sci_form.analyze_stereo(smiles, coords)
    assert result.n_stereocenters == 1
    # Seen from the methyl, H, F and Cl turn anticlockwise (@): with H at the back,
    # Cl > F > CH3 turn clockwise, so this is R. The mirror image is S.
    assert result.stereocenters[0].configuration == "R"
    mirror = "C[C@@H](F)Cl"
    mirror_coords = list(sci_form.embed(mirror, 42).coords)
    assert sci_form.analyze_stereo(mirror, mirror_coords).stereocenters[0].configuration == "S"
    topology = sci_form.analyze_stereo(smiles, [])
    assert topology.stereocenters[0].configuration is None

    for broken in [coords[:-1], coords + [0.0]]:
        with pytest.raises(ValueError):
            sci_form.analyze_stereo(smiles, broken)
    nan_coords = coords.copy()
    nan_coords[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.analyze_stereo(smiles, nan_coords)
    with pytest.raises(ValueError):
        sci_form.analyze_stereo("", [])


def test_graph_features():
    features = sci_form.graph_features("c1ccccc1")
    # 6 aromatic carbons + 6 implicit hydrogens.
    assert len(features.aromatic_atoms) == 12
    assert all(features.aromatic_atoms[:6])
    assert len(features.aromatic_bonds) == 6

    duplicate = sci_form.analyze_graph_features("C(F)(Cl)(Cl)Br")
    assert duplicate.inferred_tetrahedral_centers == []
    distinct = sci_form.analyze_graph_features("C(F)(Cl)(Br)I")
    assert distinct.inferred_tetrahedral_centers == [0]
    tagged = sci_form.analyze_graph_features("C[C@H](O)F")
    assert tagged.tagged_tetrahedral_centers == [1]
    assert tagged.inferred_tetrahedral_centers == [1]
    for smiles in ["", "   ", "Q"]:
        with pytest.raises(ValueError):
            sci_form.analyze_graph_features(smiles)


def test_frontier_and_fukui():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    frontier = sci_form.compute_frontier_descriptors([8, 1, 1], water)
    assert frontier.homo_energy == pytest.approx(-14.800000000000008, abs=1e-12)
    assert frontier.lumo_energy == pytest.approx(-0.24947397393836696, abs=1e-12)
    assert frontier.gap == pytest.approx(14.550526026061634, abs=1e-12)
    assert frontier.num_atoms == 3
    assert frontier.homo_atom_contributions[0] == pytest.approx(1.0, abs=1e-12)
    fukui = sci_form.compute_fukui_descriptors([8, 1, 1], water)
    assert fukui.num_atoms == 3
    assert fukui.f_plus == pytest.approx(
        [0.34052989078920237, 0.32819059926578725, 0.3312795099450103], abs=1e-12
    )
    for fn in [sci_form.compute_frontier_descriptors, sci_form.compute_fukui_descriptors]:
        for coords in [water[:-1], water + [1.0], []]:
            with pytest.raises(ValueError):
                fn([8, 1, 1], coords)
        for invalid_z in (0, 119, 104):
            with pytest.raises(ValueError):
                fn([invalid_z], [0.0, 0.0, 0.0])


def test_reactivity_ranking():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    ranking = sci_form.compute_reactivity_ranking([8, 1, 1], water)
    assert len(ranking.nucleophilic_attack_sites) == 3
    for invalid_z in (0, 119, 104):
        with pytest.raises(ValueError):
            sci_form.compute_reactivity_ranking([invalid_z], [0.0, 0.0, 0.0])
    assert len(ranking.electrophilic_attack_sites) == 3
    assert [site.atom_index for site in ranking.nucleophilic_attack_sites] == [2, 1, 0]
    for coords in [water[:-1], water + [1.0], []]:
        with pytest.raises(ValueError):
            sci_form.compute_reactivity_ranking([8, 1, 1], coords)


def test_eeq_charges_and_energy():
    if not hasattr(sci_form, "compute_eeq_charges"):
        pytest.skip("the experimental-eeq feature is not built into this wheel")
    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    charges = sci_form.compute_eeq_charges([8, 1, 1], water, 0.0)
    assert charges.charges == pytest.approx(
        [-0.5460852203904293, 0.2730426101952145, 0.2730426101952145], abs=1e-12
    )
    assert charges.total_charge == pytest.approx(0.0, abs=1e-12)
    assert charges.coordination_numbers == pytest.approx(
        [1.6471164240972276, 0.8236554505895528, 0.8236554505895528], abs=1e-12
    )
    energy = sci_form.compute_eeq_energy([8, 1, 1], water, 0.0)
    assert energy.electrostatic_energy == pytest.approx(-3.259414245503457, abs=1e-9)
    assert energy.charges == pytest.approx(charges.charges, abs=1e-12)
    assert energy.coordination_numbers == pytest.approx(
        charges.coordination_numbers, abs=1e-12
    )

    for total_charge in (1.0, -1.0):
        charged = sci_form.compute_eeq_charges([8, 1, 1], water, total_charge)
        assert sum(charged.charges) == pytest.approx(total_charge, abs=1e-12)
        assert charged.total_charge == pytest.approx(total_charge, abs=1e-12)
        assert math.isfinite(
            sci_form.compute_eeq_energy([8, 1, 1], water, total_charge).electrostatic_energy
        )

    for total_charge in (float("nan"), float("inf")):
        with pytest.raises(ValueError):
            sci_form.compute_eeq_charges([8, 1, 1], water, total_charge)
        with pytest.raises(ValueError):
            sci_form.compute_eeq_energy([8, 1, 1], water, total_charge)
    for elements, coords in [
        ([], []),
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], [float("nan")] + water[1:]),
        ([0], [0.0, 0.0, 0.0]),
        ([87], [0.0, 0.0, 0.0]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_eeq_charges(elements, coords, 0.0)
        with pytest.raises(ValueError):
            sci_form.compute_eeq_energy(elements, coords, 0.0)


def test_d4_dispersion_energy_and_config_validation():
    if not hasattr(sci_form, "compute_d4_energy"):
        pytest.skip("the experimental-d4 feature is not built into this wheel")
    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    result = sci_form.compute_d4_energy([8, 1, 1], water)
    assert result.e2_body == pytest.approx(-0.00035654274698183484, abs=1e-15)
    assert result.e3_body == 0.0
    assert result.total_energy == pytest.approx(-0.00035654274698183484, abs=1e-15)
    assert result.total_kcal_mol == pytest.approx(-0.22373395163958412, abs=1e-12)
    assert result.coordination_numbers == pytest.approx(
        [1.61115652116297, 0.8055782605814851, 0.8055782605814851], abs=1e-12
    )

    three_body = sci_form.compute_d4_energy([8, 1, 1], water, three_body=True)
    assert three_body.e3_body == pytest.approx(1.5051867516949722e-10, abs=1e-18)
    assert three_body.total_energy == pytest.approx(
        -0.0003565425964631597, abs=1e-15
    )
    assert three_body.total_kcal_mol == pytest.approx(-0.22373385718768943, abs=1e-12)

    for kwargs in [
        {"s6": float("nan")},
        {"s6": -1.0},
        {"s8": float("inf")},
        {"a1": float("nan")},
        {"a2": -1.0},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_d4_energy([8, 1, 1], water, **kwargs)

    for elements, coords in [
        ([], []),
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], [float("nan")] + water[1:]),
        ([0], [0.0, 0.0, 0.0]),
        ([119], [0.0, 0.0, 0.0]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_d4_energy(elements, coords)


def test_uvvis_and_empirical_pka():
    assert len(sci_form.uvvis_spectrum(E, C).peaks) > 0

    acetic = sci_form.compute_empirical_pka("CC(=O)O")
    assert [site.environment for site in acetic.acidic_sites] == [
        "carboxylic_acid_oxygen"
    ]
    assert acetic.acidic_sites[0].estimated_pka == pytest.approx(4.66, abs=1e-6)
    assert acetic.basic_sites == []
    assert sci_form.empirical_pka("CC(=O)O").acidic_sites[0].environment == (
        "carboxylic_acid_oxygen"
    )

    pyrrole = sci_form.compute_empirical_pka("c1cc[nH]c1")
    assert [site.environment for site in pyrrole.acidic_sites] == [
        "pyrrole_like_nitrogen"
    ]
    assert pyrrole.basic_sites == []
    assert pyrrole.acidic_sites[0].estimated_pka == pytest.approx(17.0, abs=1e-6)

    imidazole = sci_form.compute_empirical_pka("c1cnc[nH]1")
    assert [site.environment for site in imidazole.acidic_sites] == [
        "pyrrole_like_nitrogen"
    ]
    assert [site.environment for site in imidazole.basic_sites] == [
        "aromatic_nitrogen"
    ]

    for smiles, environment, measured in [
        ("NS(=O)(=O)c1ccccc1", "sulfonamide_nitrogen", 10.0),
        ("c1ncc2[nH]cnc2n1", "pyrrole_like_nitrogen", 8.9),
        ("O=c1cc[nH]c(=O)[nH]1", "lactam_nitrogen", 9.45),
    ]:
        site = sci_form.compute_empirical_pka(smiles).acidic_sites[0]
        assert site.environment == environment
        assert site.estimated_pka == pytest.approx(measured, abs=0.3)

    aniline = sci_form.compute_empirical_pka("Nc1ccccc1")
    assert aniline.acidic_sites == []
    assert [site.environment for site in aniline.basic_sites] == ["aniline_like"]
    assert aniline.basic_sites[0].estimated_pka == pytest.approx(4.60, abs=1e-6)

    pyridinium = sci_form.compute_empirical_pka("c1cc[nH+]cc1")
    assert [site.environment for site in pyridinium.acidic_sites] == [
        "pyridinium_like"
    ]
    assert pyridinium.basic_sites == []
    assert pyridinium.acidic_sites[0].estimated_pka == pytest.approx(5.25, abs=1e-6)

    ammonium = sci_form.compute_empirical_pka("[NH4+]")
    assert [site.environment for site in ammonium.acidic_sites] == ["ammonium_like"]
    assert ammonium.acidic_sites[0].estimated_pka == pytest.approx(9.25, abs=1e-6)

    for smiles in [
        "C[N+](C)(C)C",
        "O=[N+]([O-])c1ccccc1",
        "CC(=O)N",
        "CC(=O)Nc1ccccc1",
        "C",
    ]:
        result = sci_form.compute_empirical_pka(smiles)
        assert result.acidic_sites == [], f"{smiles} has a false acidic site"
        assert result.basic_sites == [], f"{smiles} has a false basic site"

    for smiles in ["Q", "", "   ", "C1CC"]:
        with pytest.raises(ValueError):
            sci_form.compute_empirical_pka(smiles)


def test_bond_orders_wiberg():
    assert len(sci_form.bond_orders(E, C).wiberg) == 3


def test_bond_orders():
    orders = sci_form.bond_orders(E, C)
    assert len(orders.wiberg) == 3
    assert len(orders.mayer) == 3


# ─── Materials and periodic systems ──────────────────────────────────────────


def test_unit_cell():
    cell = sci_form.unit_cell(10.0, 10.0, 10.0)
    assert len(cell.lattice) == 3


def test_assemble_framework():
    structure = sci_form.assemble_framework("pcu", 30, "octahedral", 10.0, 1)
    assert structure.num_atoms > 0
    assert all(1 <= element <= 118 for element in structure.elements)
    assert all(
        math.isfinite(value)
        for coords in structure.frac_coords
        for value in coords
    )
    doubled = sci_form.assemble_framework("pcu", 30, "octahedral", 10.0, 2)
    assert doubled.num_atoms == structure.num_atoms * 8

    for args in [
        ("pcu", 0, "octahedral", 10.0, 1),
        ("pcu", 119, "octahedral", 10.0, 1),
        ("pcu", 30, "bogus", 10.0, 1),
        ("bogus", 30, "octahedral", 10.0, 1),
        ("pcu", 30, "octahedral", 0.0, 1),
        ("pcu", 30, "octahedral", -10.0, 1),
        ("pcu", 30, "octahedral", float("nan"), 1),
        ("pcu", 30, "octahedral", 10.0, 0),
        ("pcu", 30, "octahedral", 10.0, -1),
        ("pcu", 30, "octahedral", 10.0, 1.5),
        ("pcu", 30, "octahedral", 10.0, 1000),
    ]:
        with pytest.raises(ValueError):
            sci_form.assemble_framework(*args)


def test_space_groups():
    assert sci_form.space_group_by_number(1).symbol == "P 1"
    assert sci_form.space_group_by_number(225).symbol == "F m -3 m"
    assert sci_form.space_group_by_number(230).symbol == "I a -3 d"
    assert sci_form.space_group_by_symbol("P 21/c").number == 14
    assert sci_form.space_group_by_symbol("P21/c").number == 14
    assert sci_form.space_group_by_number(0) is None
    assert sci_form.space_group_by_number(231) is None
    assert sci_form.space_group_by_number(-1) is None
    assert sci_form.space_group_by_symbol("") is None
    assert sci_form.space_group_by_symbol("p 21/c") is None
    for bad in (14.5, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            sci_form.space_group_by_number(bad)

    groups = sci_form.all_space_groups()
    assert len(groups) == 230
    assert len({entry.number for entry in groups}) == 230
    assert len({entry.symbol for entry in groups}) == 230
    assert (groups[0].number, groups[0].symbol) == (1, "P 1")
    assert (groups[-1].number, groups[-1].symbol) == (230, "I a -3 d")
    for entry in groups:
        resolved = sci_form.space_group_by_symbol(entry.symbol)
        assert resolved is not None and resolved.number == entry.number


def test_create_unit_cell_validates_parameters():
    cell = sci_form.create_unit_cell(5.0, 5.0, 5.0)
    assert cell.volume == pytest.approx(125.0, rel=1e-12)
    assert (cell.a, cell.b, cell.c) == pytest.approx((5.0, 5.0, 5.0))
    assert (cell.alpha, cell.beta, cell.gamma) == pytest.approx((90.0, 90.0, 90.0))
    for row in cell.lattice:
        assert row == pytest.approx([5.0 if i == cell.lattice.index(row) else 0.0 for i in range(3)], abs=1e-12)
    for args in [
        (0.0, 5.0, 5.0, 90.0, 90.0, 90.0),
        (-5.0, 5.0, 5.0, 90.0, 90.0, 90.0),
        (5.0, 5.0, 5.0, 0.0, 90.0, 90.0),
        (5.0, 5.0, 5.0, 180.0, 90.0, 90.0),
        (float("nan"), 5.0, 5.0, 90.0, 90.0, 90.0),
        (5.0, 5.0, 5.0, 90.0, 90.0, 180.0),
    ]:
        with pytest.raises(ValueError):
            sci_form.create_unit_cell(*args)


def test_periodic_molecule_and_hapticity():
    one = sci_form.build_periodic_molecule([6], [[0.5, 0.5, 0.5]], 10, 10, 10)
    assert one.n_atoms == 1
    assert one.cart_coords == [[5.0, 5.0, 5.0]]

    near = sci_form.build_periodic_molecule(
        [6, 6], [[0.0, 0.0, 0.0], [0.32, 0.0, 0.0]], 5, 5, 5
    )
    assert near.cart_coords == [[0.0, 0.0, 0.0], [1.6, 0.0, 0.0]]
    assert len(near.bonds) == 1
    assert near.bonds[0].distance == pytest.approx(1.6, abs=1e-12)
    assert near.bonds[0].order == "SINGLE"
    zero_tol = sci_form.build_periodic_molecule(
        [6, 6], [[0.0, 0.0, 0.0], [0.32, 0.0, 0.0]], 5, 5, 5, bond_tolerance=0.0
    )
    assert zero_tol.bonds == []
    for fraction, order in ((0.20, "TRIPLE"), (0.24, "DOUBLE")):
        short = sci_form.build_periodic_molecule(
            [6, 6], [[0.0, 0.0, 0.0], [fraction, 0.0, 0.0]], 5, 5, 5
        )
        assert len(short.bonds) == 1
        assert short.bonds[0].order == order
        assert short.bonds[0].distance == pytest.approx(5.0 * fraction, abs=1e-12)

    for args in [
        ([0], [[0.0, 0.0, 0.0]], 5.0, 5.0, 5.0),
        ([119], [[0.0, 0.0, 0.0]], 5.0, 5.0, 5.0),
        ([6], [[0.0, 0.0]], 5.0, 5.0, 5.0),
        ([6, 6], [[0.0, 0.0, 0.0]], 5.0, 5.0, 5.0),
        ([6], [[0.0, 0.0, 0.0]], 0.0, 5.0, 5.0),
        ([6], [[0.0, 0.0, 0.0]], 5.0, 5.0, 5.0, -0.1),
        ([6], [[0.0, 0.0, 0.0]], 5.0, 5.0, 5.0, float("nan")),
    ]:
        with pytest.raises(ValueError):
            sci_form.build_periodic_molecule(*args)
    ring = [value for i in range(1, 11) for value in (i * 1.2, 0.0, 0.0)]
    analysis = sci_form.detect_hapticity([26] + [6] * 10, [0.0, 0.0, 0.0] + ring)
    assert analysis.n_interactions >= 0
    for coords in [ring, [0.0, 0.0, 0.0] + ring + [1.0], []]:
        with pytest.raises(ValueError):
            sci_form.detect_hapticity([26] + [6] * 10, coords)


def test_periodic_kpm_and_randnla_adapters():
    # One-orbital chain: H(t=0)=-0.0, H(±1)=-1.0; S(t=0)=1, S(±1)=0.2.
    zero = [[0.0, -1.0], [-1.0, 0.0]]
    hop = [[-0.5, 0.0], [0.0, -0.5]]
    overlap = [[0.1, 0.0], [0.0, 0.1]]
    h_blocks = [
        {"matrix": zero, "translation": [0, 0, 0]},
        {"matrix": hop, "translation": [1, 0, 0]},
        {"matrix": hop, "translation": [-1, 0, 0]},
    ]
    s_blocks = [
        {"matrix": [[1.0, 0.0], [0.0, 1.0]], "translation": [0, 0, 0]},
        {"matrix": overlap, "translation": [1, 0, 0]},
        {"matrix": overlap, "translation": [-1, 0, 0]},
    ]
    dos = json.loads(
        sci_form.compute_periodic_dos(
            json.dumps(h_blocks), [2, 1, 1], "monkhorst-pack", 64, -3.0, 3.0, 128
        )
    )
    assert dos["n_kpoints"] == 2
    assert len(dos["total_dos"]) == 128
    assert all(finite(value) for value in dos["total_dos"])
    for kwargs in [
        {"grid": [0, 2, 2]},
        {"grid": [-1, 2, 2]},
        {"order": 0},
        {"n_points": 1},
        {"e_min": 3.0, "e_max": -3.0},
        {"e_min": float("nan")},
        {"fermi_energy_ev": float("inf")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_periodic_dos(
                json.dumps(h_blocks),
                kwargs.pop("grid", [2, 1, 1]),
                "monkhorst-pack",
                kwargs.pop("order", 64),
                kwargs.pop("e_min", -3.0),
                kwargs.pop("e_max", 3.0),
                kwargs.pop("n_points", 128),
                kwargs.pop("fermi_energy_ev", None),
            )

    result = json.loads(
        sci_form.solve_periodic_randnla(
            json.dumps(h_blocks),
            json.dumps(s_blocks),
            2,
            [2, 1, 1],
            "monkhorst-pack",
            1,
        )
    )
    assert result["n_kpoints"] == 2
    assert len(result["kpoint_results"]) == 2
    assert result["sketch_size"] == 1
    assert result["homo_energy_ev"] == pytest.approx(-0.9999999999999997, abs=1e-12)
    assert result["lumo_energy_ev"] == pytest.approx(1.0, abs=1e-12)
    assert result["band_gap_ev"] == pytest.approx(2.0, abs=1e-12)
    assert result["max_residual"] < 1e-12
    assert result["used_fallback"] is False
    assert finite(result["band_gap_ev"])

    for grid in [[0, 1, 1], [-1, 1, 1]]:
        with pytest.raises(ValueError):
            sci_form.solve_periodic_randnla(
                json.dumps(h_blocks), json.dumps(s_blocks), 2, grid, "monkhorst-pack", 1
            )
    with pytest.raises(ValueError):
        sci_form.solve_periodic_randnla(
            json.dumps(h_blocks), json.dumps(s_blocks), 2, [2, 1, 1], "monkhorst-pack", 0
        )
    with pytest.raises(ValueError):
        sci_form.solve_periodic_randnla(
            json.dumps(h_blocks), json.dumps(s_blocks), 0, [2, 1, 1], "monkhorst-pack", 1
        )
    with pytest.raises(ValueError):
        sci_form.solve_periodic_randnla(
            json.dumps(h_blocks), json.dumps(s_blocks), 99, [2, 1, 1], "monkhorst-pack", 1
        )
    with pytest.raises(ValueError):
        sci_form.solve_periodic_randnla(
            json.dumps(h_blocks[:-1]), json.dumps(s_blocks), 2, [2, 1, 1], "monkhorst-pack", 1
        )
    bad_overlap = [dict(block, matrix=[[1.0]]) for block in s_blocks]
    with pytest.raises(ValueError):
        sci_form.solve_periodic_randnla(
            json.dumps(h_blocks), json.dumps(bad_overlap), 2, [2, 1, 1], "monkhorst-pack", 1
        )


def test_periodic_kmesh_bloch_and_electron_validation():
    mesh = sci_form.compute_kmesh([2, 1, 1], "monkhorst-pack")
    assert mesh.n_points == 2
    assert math.isclose(sum(mesh.weights), 1.0, abs_tol=1e-12)
    assert len(mesh.fractional_coords) == 2
    assert mesh.fractional_coords[0] == pytest.approx([-0.25, 0.0, 0.0])
    gamma = sci_form.compute_kmesh([3, 3, 1], "gamma")
    assert gamma.n_points == 9
    assert gamma.centering == "gamma"
    assert any(
        (abs(coord[0]) < 1e-15 and abs(coord[1]) < 1e-15)
        for coord in gamma.fractional_coords
    )
    for grid in [[0, 2, 2], [-1, 2, 2], [1025 * 1024, 1, 1]]:
        with pytest.raises(ValueError):
            sci_form.compute_kmesh(grid, "monkhorst-pack")
    with pytest.raises(ValueError):
        sci_form.compute_kmesh([2, 2, 2], "unknown")

    cos_theta, sin_theta = sci_form.bloch_phase(0.5, 0.0, 0.0, 1, 0, 0)
    assert math.isclose(cos_theta, -1.0, abs_tol=1e-12)
    assert abs(sin_theta) < 1e-12

    chain = [
        {"matrix": [[-1.0]], "translation": [0, 0, 0]},
        {"matrix": [[-0.5]], "translation": [1, 0, 0]},
        {"matrix": [[-0.5]], "translation": [-1, 0, 0]},
    ]
    h_k = json.loads(sci_form.build_bloch_hamiltonian(json.dumps(chain), 0.25, 0.0, 0.0))
    assert h_k["matrix"] == [[-1.0]]
    for k in [float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.bloch_phase(k, 0.0, 0.0, 1, 0, 0)
        with pytest.raises(ValueError):
            sci_form.build_bloch_hamiltonian(json.dumps(chain), k, 0.0, 0.0)

    assert sci_form.bz_integrate_scalar([1.0, 2.0], [0.5, 0.5]) == pytest.approx(1.5)
    assert sci_form.bz_integrate_vector([[1.0, 2.0], [3.0, 4.0]], [0.5, 0.5]) == [
        2.0,
        3.0,
    ]
    for values, weights in [
        ([1.0, float("nan")], [0.5, 0.5]),
        ([1.0, 2.0], [float("nan"), 0.5]),
        ([1.0, 2.0], [-0.5, 0.5]),
        ([1.0, 2.0], [0.5]),
    ]:
        with pytest.raises(ValueError):
            sci_form.bz_integrate_scalar(values, weights)
    for vectors, weights in [
        ([[1.0, 2.0], [3.0, float("nan")]], [0.5, 0.5]),
        ([[1.0, 2.0], [3.0]], [0.5, 0.5]),
        ([[1.0, 2.0], [3.0, 4.0]], [-0.5, 0.5]),
    ]:
        with pytest.raises(ValueError):
            sci_form.bz_integrate_vector(vectors, weights)
    assert sci_form.validate_kmesh_weights([0.5, 0.5], 1e-12)
    assert not sci_form.validate_kmesh_weights([-0.5, 1.5], 1e-12)
    assert not sci_form.validate_kmesh_weights([0.5, 0.5], float("nan"))

    for grid in [[0, 1, 1], [-1, 1, 1], [1025 * 1024, 1, 1]]:
        with pytest.raises(ValueError):
            sci_form.assemble_periodic_operators(json.dumps(chain), grid=grid)

    assembled = json.loads(
        sci_form.assemble_periodic_operators(
            json.dumps(chain), grid=[2, 1, 1], centering="monkhorst-pack"
        )
    )
    assert assembled["n_kpoints"] == 2
    assert assembled["n_basis"] == 1
    assert assembled["overlaps"] == [[[1.0]], [[1.0]]]

    assert sci_form.validate_electron_count(64, 4, 8)
    assert not sci_form.validate_electron_count(65, 4, 8)
    assert not sci_form.validate_electron_count(0, 0, 8)
    assert not sci_form.validate_electron_count(0, 4, 0)
    assert sci_form.validate_electron_count(1e9, 1e9, 1e9)
    for args in [
        (-1, 4, 8),
        (64, 4.5, 8),
        (64, 4, 8.5),
        (float("nan"), 4, 8),
        (64, float("inf"), 8),
    ]:
        with pytest.raises(ValueError):
            sci_form.validate_electron_count(*args)

    ragged = [
        {"matrix": [[1.0]], "translation": [0, 0, 0]},
        {"matrix": [[1.0, 2.0], [3.0, 4.0]], "translation": [1, 0, 0]},
    ]
    with pytest.raises(ValueError):
        sci_form.build_bloch_hamiltonian(json.dumps(ragged))
    with pytest.raises(ValueError):
        sci_form.assemble_periodic_operators(json.dumps(ragged))


def test_edl_profiles_are_potential_based_for_every_model():
    helmholtz = sci_form.compute_helmholtz_profile(0.1, ionic_strength_m=0.1)
    assert math.isclose(helmholtz.total_interfacial_drop_v, 0.1, abs_tol=1e-9)
    assert math.isclose(
        helmholtz.capacitance_total_f_per_m2, 0.177083756256, rel_tol=1e-12
    )

    gouy = sci_form.compute_gouy_chapman_profile(
        0.2, ionic_strength_m=0.1, temperature_k=298.15
    )
    assert gouy.model_name == "Gouy-Chapman"
    assert gouy.compact_layer_drop_v == 0.0
    assert gouy.diffuse_layer_drop_v == pytest.approx(0.2, abs=1e-12)
    assert gouy.total_interfacial_drop_v == pytest.approx(0.2, abs=1e-12)
    assert gouy.capacitance_total_f_per_m2 == pytest.approx(17.71542571824761, rel=1e-12)
    assert len(gouy.field_strength_v_per_m) == len(gouy.distance_axis_angstrom)
    assert len(gouy.charge_density_c_per_m3) == len(gouy.distance_axis_angstrom)
    assert gouy.electrostatic_potential_v[0] == pytest.approx(
        0.20000000000000007, abs=1e-15
    )
    assert gouy.field_strength_v_per_m[0] == pytest.approx(
        1308607484.0659342, rel=1e-12
    )
    assert gouy.charge_density_c_per_m3[0] == pytest.approx(
        -23182538678.312984, rel=1e-12
    )
    warm = sci_form.compute_gouy_chapman_profile(
        0.2, ionic_strength_m=0.1, temperature_k=320.0
    )
    assert warm.capacitance_total_f_per_m2 != pytest.approx(
        gouy.capacitance_total_f_per_m2, rel=1e-9
    )

    gcs = sci_form.compute_gcs_profile(
        0.1, ionic_strength_m=0.1, stern_thickness_a=3.0
    )
    assert math.isclose(gcs.total_interfacial_drop_v, 0.1, abs_tol=1e-8)
    assert math.isclose(
        gcs.compact_layer_drop_v + gcs.diffuse_layer_drop_v,
        0.1,
        abs_tol=1e-8,
    )
    assert len(gcs.field_strength_v_per_m) == len(gcs.distance_axis_angstrom)
    assert all(
        math.isfinite(value)
        for series in (
            gcs.distance_axis_angstrom,
            gcs.electrostatic_potential_v,
            gcs.field_strength_v_per_m,
            gcs.charge_density_c_per_m3,
        )
        for value in series
    )

    profile = sci_form.compute_edl_profile(
        0.1, "gcs", 0.1, 298.15, 3.0, 6.0, 78.5, 32, 8.0
    )
    assert math.isclose(profile.total_interfacial_drop_v, 0.1, abs_tol=1e-8)
    assert len(profile.distance_axis_angstrom) == 32

    scan = sci_form.compute_edl_capacitance_scan(-0.1, 0.1, 5, 0.1, "gcs")
    assert len(scan) == 5
    assert math.isclose(scan[0][0], -0.1, abs_tol=1e-12)
    assert math.isclose(scan[4][0], 0.1, abs_tol=1e-12)
    assert math.isclose(scan[0][1], scan[4][1], rel_tol=1e-9)
    assert scan[2][1] < scan[0][1]

    for args in [
        (0.1, "gcs", 0.1, 298.15, 3.0, 6.0, 0.0, 32, 8.0),
        (0.1, "gcs", 0.1, 298.15, 3.0, 6.0, float("nan"), 32, 8.0),
        (0.1, "gouy-chapman", 0.1, 298.15, 3.0, 6.0, 78.5, 32, float("nan")),
        (float("nan"), "gcs", 0.1, 298.15, 3.0, 6.0, 78.5, 32, 8.0),
        (0.1, "gcs", 0.1, 0.0, 3.0, 6.0, 78.5, 32, 8.0),
        (0.1, "gcs", 0.0, 298.15, 3.0, 6.0, 78.5, 32, 8.0),
        (0.1, "gcs", 0.1, 298.15, 3.0, 0.0, 78.5, 32, 8.0),
        (0.1, "gcs", 0.1, 298.15, 3.0, 6.0, 78.5, 1, 8.0),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_edl_profile(*args)
    for args in [
        (0.1, 0.1, 298.15, 0.0),
        (0.1, -0.1, 298.15, 3.0),
        (0.1, 0.1, 298.15, 1e-300),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_gcs_profile(*args)
    for function in (
        sci_form.compute_gouy_chapman_profile,
        sci_form.compute_helmholtz_profile,
    ):
        for args in [
            (float("nan"), 0.1, 298.15),
            (0.2, 0.0, 298.15),
            (0.2, float("nan"), 298.15),
            (0.2, 0.1, 0.0),
            (0.2, 0.1, float("nan")),
            (1e308, 0.1, 298.15),
        ]:
            with pytest.raises(ValueError):
                function(*args)
    with pytest.raises(ValueError):
        sci_form.compute_gouy_chapman_profile(0.2, 0.1, 1e-300)
    with pytest.raises(ValueError):
        sci_form.compute_gouy_chapman_profile(0.2, 1e300, 298.15)
    for args in [(-0.1, 0.1, 1, 0.1, "gcs"), (-0.1, 0.1, 5, 0.0, "gcs")]:
        with pytest.raises(ValueError):
            sci_form.compute_edl_capacitance_scan(*args)


def test_chart_builders_validate_and_report_series():
    edl_chart = sci_form.compute_edl_chart(surface_potential_v=-0.1, ionic_strength_m=0.1)
    assert edl_chart.title == "EDL profile (Gouy-Chapman)"
    assert len(edl_chart.series) == 2
    assert edl_chart.series[0].series_id == "potential"
    assert edl_chart.series[0].y[0] < 0.0

    assert all(len(series.x) == len(series.y) for series in edl_chart.series)
    assert all(
        math.isfinite(value)
        for series in edl_chart.series
        for value in series.x + series.y
    )
    assert edl_chart.series[0].series_id == "potential"
    assert (edl_chart.series[0].x_unit, edl_chart.series[0].y_unit) == ("A", "V")
    assert edl_chart.series[1].series_id == "charge_density"
    assert edl_chart.series[1].y_unit == "C/m^3"
    with pytest.deprecated_call():
        alias_chart = sci_form.edl_chart(surface_potential_v=-0.1, ionic_strength_m=0.1)
    assert alias_chart.title == edl_chart.title
    assert len(alias_chart.series) == len(edl_chart.series)

    for args in [
        (float("nan"), 0.1),
        (0.2, 0.0),
        (0.2, -1.0),
        (0.2, float("nan")),
        (1.0e6, 0.1),
        (0.2, 1.0e300),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_edl_chart(*args)
    cap_chart = sci_form.compute_capacitance_chart(-0.1, 0.1, 5, 0.1, "gcs")
    charges = cap_chart.series[0].y
    assert math.isclose(charges[0], -0.014287717523357864, rel_tol=1e-12)
    assert abs(charges[2]) < 1e-12
    assert math.isclose(charges[0], -charges[4], rel_tol=1e-12)
    assert math.isclose(
        cap_chart.series[1].y[0], cap_chart.series[1].y[4], rel_tol=1e-12
    )

    arrhenius = sci_form.compute_arrhenius_chart([300.0, 400.0, 500.0], [0.001, 0.1, 5.0])
    assert arrhenius.title == "Arrhenius Plot"
    assert arrhenius.series[0].series_id == "arrhenius"
    assert arrhenius.series[0].x == [1000.0 / 300.0, 2.5, 2.0]
    assert arrhenius.series[0].y == pytest.approx(
        [math.log(0.001), math.log(0.1), math.log(5.0)], abs=1e-15
    )
    assert (arrhenius.series[0].x_unit, arrhenius.series[0].y_unit) == (
        "1000/K",
        "ln(s⁻¹)",
    )
    for temps, rates in [
        ([0.0, 400.0], [1.0, 2.0]),
        ([300.0], [0.0]),
        ([300.0, 400.0], [1.0]),
        ([], []),
        ([float("nan")], [1.0]),
        ([300.0], [float("inf")]),
        ([5e-324], [1.0]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_arrhenius_chart(temps, rates)

    portrait = sci_form.compute_phase_portrait_chart(n_steps=5)
    assert portrait.title == "Phase Portrait"
    assert len(portrait.series[0].x) == 5
    assert len(portrait.series[0].x) == len(portrait.series[0].y)
    duplicate_network = {
        "species": ["A", "A"],
        "steps": [
            {
                "step_id": "A->A",
                "activation_free_energy_ev": 0.5,
                "reaction_free_energy_ev": 0.0,
                "prefactor_s_inv": None,
            }
        ],
        "stoichiometry": [[[0, -1.0], [1, 1.0]]],
        "initial_populations": [1.0, 0.0],
        "total_time_s": 0.001,
        "n_frames": 5,
        "state": {"temperature_k": 298.15, "pressure_bar": 1.0},
    }
    with pytest.raises(ValueError):
        sci_form.compute_phase_portrait_chart(json.dumps(duplicate_network), 5)
    with pytest.raises(ValueError):
        sci_form.solve_microkinetic_network(json.dumps(duplicate_network), 5)
    with pytest.raises(ValueError):
        sci_form.compute_phase_portrait_chart(n_steps=1)

    reactant = list(sci_form.embed("CC", 1).coords)
    product = list(sci_form.embed("CC", 2).coords)
    trajectory = sci_form.compute_trajectory_chart("CC", reactant, product, "uff")
    assert trajectory.title == "GSM Trajectory"
    assert [series.series_id for series in trajectory.series] == [
        "path_energy",
        "path_distance",
    ]
    assert len(trajectory.series[0].x) == 11
    assert trajectory.series[0].y[0] == pytest.approx(1.7475424004842728, abs=1e-9)
    assert trajectory.series[1].y[1] == pytest.approx(0.7644343412211119, abs=1e-9)
    assert len(trajectory.trajectory) == 11
    coordinate = sci_form.compute_reaction_coordinate_chart("CC", reactant, product, "uff")
    assert coordinate.title == "Reaction Coordinate"
    assert coordinate.series[0].x[1] == pytest.approx(0.7644343412211119, abs=1e-9)
    for fn in [
        sci_form.compute_trajectory_chart,
        sci_form.compute_reaction_coordinate_chart,
    ]:
        with pytest.raises(ValueError):
            fn("CC", reactant, reactant, "uff")
        with pytest.raises(ValueError):
            fn("CC", reactant, product, "foo")
        with pytest.raises(ValueError):
            fn("CC", reactant[:-1], product, "uff")

    band_chart = sci_form.compute_band_structure_chart(
        [6], [0.0, 0.0, 0.0], [3.0, 0, 0, 0, 3.0, 0, 0, 0, 3.0], 3
    )
    assert band_chart.title == "Band Structure"
    assert len(band_chart.series) == 4
    assert len(band_chart.series[0].x) == 10
    with pytest.raises(ValueError):
        sci_form.compute_band_structure_chart([6], [0.0, 0.0], [3.0, 0, 0, 0, 3.0, 0, 0, 0, 3.0])
    lattice = [3.0, 0, 0, 0, 3.0, 0, 0, 0, 3.0]
    for elements, coords, cell in [
        ([0], [0.0, 0.0, 0.0], lattice),
        ([6], [float("nan"), 0.0, 0.0], lattice),
        ([6], [0.0, 0.0, 0.0], [3.0, 0, 0, 0, 0, 0, 0, 0, 3.0]),
        ([6], [0.0, 0.0, 0.0], [float("nan"), 0, 0, 0, 3.0, 0, 0, 0, 3.0]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_band_structure_chart(elements, coords, cell, 3)

    dos_chart = sci_form.compute_dos_chart([-1.0, 0.0, 1.0], [0.1, 0.5, 0.1])
    assert dos_chart.title == "Periodic DOS"
    assert dos_chart.series[0].series_id == "dos"
    assert dos_chart.series[0].x == [-1.0, 0.0, 1.0]
    assert dos_chart.series[0].y == [0.1, 0.5, 0.1]
    assert dos_chart.series[0].x_unit == "eV"
    assert dos_chart.series[0].y_unit == "a.u."
    for energies, values in [
        ([], []),
        ([0.0, 1.0], [1.0]),
        ([1.0, 0.0], [1.0, 1.0]),
        ([0.0, 1.0], [-1.0, 1.0]),
        ([0.0, float("nan")], [1.0, 1.0]),
        ([0.0, 1.0], [1.0, float("inf")]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_dos_chart(energies, values)

    path_chart = sci_form.compute_kpoint_path_chart(5)
    assert len(path_chart.series[0].x) == 16
    with pytest.raises(ValueError):
        sci_form.compute_kpoint_path_chart(0)

    chain = [
        {"matrix": [[-1.0]], "translation": [0, 0, 0]},
        {"matrix": [[-0.5]], "translation": [1, 0, 0]},
        {"matrix": [[-0.5]], "translation": [-1, 0, 0]},
    ]
    fermi = sci_form.compute_fermi_surface_chart(
        json.dumps(chain), fermi_energy_ev=-1.0, n_kx=4, n_ky=4
    )
    assert len(fermi.series) == 1
    with pytest.raises(ValueError):
        sci_form.compute_fermi_surface_chart(json.dumps(chain), n_kx=1)
    with pytest.raises(ValueError):
        sci_form.compute_fermi_surface_chart(
            json.dumps(chain), fermi_energy_ev=float("nan")
        )
    for bad_blocks in [
        [{"matrix": [[1.0, 2.0], [3.0, 4.0]], "translation": [0, 0, 0]}],
        [{"matrix": [[1.0]], "translation": [2**40, 0, 0]}],
        [{"matrix": [[1.0]], "translation": [0, 0, 0]}, {"matrix": [[1.0, 2.0], [3.0, 4.0]], "translation": [0, 0, 0]}],
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_fermi_surface_chart(json.dumps(bad_blocks))
    with pytest.raises(ValueError):
        sci_form.compute_periodic_dos(
            json.dumps([{"matrix": [[1.0, 2.0], [3.0, 4.0]], "translation": [0, 0, 0]}]),
            [2, 2, 2],
            "monkhorst-pack",
            32,
            -3.0,
            3.0,
            64,
        )


def test_chart_json_round_trip_and_validation():
    chart = {
        "title": "t",
        "series": [
            {
                "series_id": "s",
                "label": "S",
                "x": [0.0, 1.0],
                "y": [0.0, 1.0],
                "x_unit": "V",
                "y_unit": "A",
            }
        ],
    }
    wrapped = json.loads(sci_form.chart_to_json(json.dumps(chart)))
    assert wrapped["format"] == "json"
    assert wrapped["version"] == "1.0"
    assert wrapped["data"]["title"] == "t"
    assert json.loads(sci_form.chart_from_json(json.dumps(wrapped)))["title"] == "t"
    assert sci_form.validate_chart_schema(json.dumps(chart))

    mismatch = {
        "title": "t",
        "series": [{**chart["series"][0], "y": [0.0]}],
    }
    duplicate = {
        "title": "t",
        "series": [chart["series"][0], chart["series"][0]],
    }
    empty_id = {
        "title": "t",
        "series": [{**chart["series"][0], "series_id": ""}],
    }
    for payload in (mismatch, duplicate, empty_id):
        assert not sci_form.validate_chart_schema(json.dumps(payload))
        with pytest.raises(ValueError):
            sci_form.chart_from_json(json.dumps(payload))
        with pytest.raises(ValueError):
            sci_form.chart_to_json(json.dumps(payload))
    packed = json.loads(sci_form.pack_chart_payload(json.dumps(chart)))
    assert packed["n_columns"] == 2
    assert packed["column_names"] == ["s_x", "s_y"]
    assert packed["column_lengths"] == [2, 2]
    assert packed["round_trip_ok"] is True

    ragged = {
        "title": "ragged",
        "series": [
            chart["series"][0],
            {
                **chart["series"][0],
                "series_id": "t",
                "x": [0.0, 1.0, 2.0],
                "y": [1.0, 2.0, 3.0],
            },
        ],
    }
    assert sci_form.validate_chart_schema(json.dumps(ragged))
    with pytest.raises(ValueError):
        sci_form.pack_chart_payload(json.dumps(ragged))


def test_pka_and_redox_report_relative_cycles_and_validate_inputs():
    acid = "CC(=O)O"
    base = "CC(=O)[O-]"
    result = sci_form.compute_pka(
        acid,
        base,
        reference_acid=acid,
        reference_base=base,
        reference_pka=4.76,
        n_conformers=1,
    )
    assert math.isclose(result.pka, 4.76, abs_tol=1e-12)
    assert result.relative is True

    absolute = sci_form.compute_pka(acid, base, n_conformers=1)
    assert absolute.relative is False
    assert absolute.pka == pytest.approx(98.11074539953285, abs=1e-6)
    assert absolute.delta_g_kcal_mol == pytest.approx(133.8472913147125, abs=1e-6)
    assert absolute.proton_solvation_kcal_mol == pytest.approx(-265.9, abs=1e-12)

    redox = sci_form.compute_redox_potential(acid, base, 1, n_conformers=1)
    assert redox.relative is False
    assert redox.absolute_potential_v == pytest.approx(-17.524640749156482, abs=1e-6)
    assert redox.potential_vs_reference_v == pytest.approx(-21.964640749156484, abs=1e-6)
    assert math.isclose(
        redox.absolute_potential_v - redox.potential_vs_reference_v,
        4.44,
        abs_tol=1e-12,
    )
    relative = sci_form.compute_redox_potential(
        acid,
        base,
        1,
        reference_oxidized=acid,
        reference_reduced=base,
        reference_potential=0.0,
        n_conformers=1,
    )
    assert relative.relative is True
    assert abs(relative.potential_vs_reference_v) < 1e-12
    assert relative.reference is not None
    assert relative.reference.potential_v == 0.0
    assert math.isfinite(relative.reference.delta_g_kcal_mol)

    shifted_redox = sci_form.compute_redox_potential(
        acid,
        base,
        1,
        reference_oxidized=acid,
        reference_reduced=base,
        reference_potential=0.5,
        n_conformers=1,
    )
    assert shifted_redox.potential_vs_reference_v == pytest.approx(0.5, abs=1e-12)
    assert shifted_redox.reference.potential_v == 0.5

    for bad_n in (-1, 0, 5, 1.5, float("nan")):
        with pytest.raises(ValueError):
            sci_form.compute_redox_potential(acid, base, bad_n, n_conformers=1)
    with pytest.raises(ValueError):
        sci_form.compute_redox_potential(
            acid,
            base,
            1,
            reference_oxidized="",
            reference_reduced=base,
            reference_potential=0.0,
            n_conformers=1,
        )
    with pytest.raises(ValueError):
        sci_form.compute_redox_potential(
            acid,
            base,
            1,
            reference_oxidized=acid,
            reference_reduced=base,
            reference_potential=float("inf"),
            n_conformers=1,
        )

    with pytest.raises(ValueError):
        sci_form.compute_pka(acid, base, reference_acid=acid)
    assert result.reference is not None
    assert result.reference.pka == 4.76
    assert result.reference.acid_smiles == acid
    assert math.isfinite(result.reference.delta_g_kcal_mol)

    shifted = sci_form.compute_pka(
        acid,
        base,
        reference_acid=acid,
        reference_base=base,
        reference_pka=9.76,
        n_conformers=1,
    )
    assert shifted.pka == pytest.approx(result.pka + 5.0, abs=1e-12)

    tfa = sci_form.compute_pka(
        "FC(F)(F)C(=O)O",
        "FC(F)(F)C(=O)[O-]",
        reference_acid=acid,
        reference_base=base,
        reference_pka=4.76,
        n_conformers=1,
    )
    assert tfa.relative is True
    assert tfa.pka == pytest.approx(1.2867648810432772, abs=1e-9)
    assert tfa.reference.pka == 4.76
    assert math.isfinite(tfa.delta_g_kcal_mol)
    assert math.isfinite(tfa.reference.delta_g_kcal_mol)

    for bad_acid, bad_base in (("", base), (acid, "   ")):
        with pytest.raises(ValueError):
            sci_form.compute_pka(bad_acid, bad_base, n_conformers=1)
    with pytest.raises(ValueError):
        sci_form.compute_pka(
            acid,
            base,
            reference_acid="",
            reference_base=base,
            reference_pka=4.76,
            n_conformers=1,
        )
    with pytest.raises(ValueError):
        sci_form.compute_pka(acid, base, n_conformers=-1)
    with pytest.raises(ValueError):
        sci_form.compute_pka(acid, base, n_conformers=0)
    with pytest.raises(ValueError):
        sci_form.compute_pka(acid, base, method_name="foo")
    with pytest.raises(ValueError):
        sci_form.compute_pka(
            acid,
            base,
            reference_acid=acid,
            reference_base=base,
            reference_pka=float("nan"),
        )
    with pytest.raises(ValueError):
        sci_form.compute_pka("Q", base)
    assert math.isfinite(sci_form.compute_pka(acid, base, method_name="xtb").pka)
    calibrated = sci_form.compute_calibrated_pka(acid, base)
    assert calibrated.acid_class == "carboxylic_acid"
    assert calibrated.pka == pytest.approx(4.76, abs=2 * calibrated.expected_error)
    assert calibrated.cycle.relative is False
    with pytest.raises(ValueError):
        sci_form.compute_calibrated_pka("CCO", "CC[O-]")
    with pytest.raises(ValueError):
        sci_form.compute_calibrated_pka(acid, acid)
    with pytest.raises(ValueError):
        sci_form.compute_redox_potential(acid, base, 0)
    with pytest.raises(ValueError):
        sci_form.compute_redox_potential(acid, base, 1, reference_oxidized=acid)
    with pytest.raises(ValueError):
        sci_form.compute_redox_potential(
            acid,
            base,
            1,
            reference_oxidized=acid,
            reference_reduced=base,
            reference_potential=float("nan"),
        )
    with pytest.raises(ValueError):
        sci_form.compute_redox_potential("Q", base, 1)


def test_epr_mp2_and_xps_report_the_expected_scales():
    epr = json.loads(
        sci_form.compute_epr_hyperfine([1], [0.0, 0.0, 0.0], nucleus=1, multiplicity=2)
    )
    assert len(epr["entries"]) == 1
    assert math.isclose(epr["entries"][0]["a_iso_mhz"], 1420.405751, abs_tol=1e-6)
    for kwargs in [
        {"nucleus": 6},
        {"nucleus": 0},
        {"nucleus": 256},
        {"nucleus": 999},
        {"multiplicity": 1},
        {"charge": 1},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_epr_hyperfine([1], [0.0, 0.0, 0.0], **kwargs)
    for coords in [[], [0.0, 0.0], [0.0, None, 0.0]]:
        with pytest.raises((ValueError, TypeError)):
            sci_form.compute_epr_hyperfine([1], coords, nucleus=1)
    with pytest.raises(ValueError):
        sci_form.compute_epr_hyperfine(
            [1], [float("nan"), 0.0, 0.0], nucleus=1
        )

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    mp2 = json.loads(sci_form.compute_mp2_energy([8, 1, 1], water))
    assert math.isclose(mp2["hf_energy_hartree"], -74.96297768393549, abs_tol=1e-9)
    assert math.isclose(
        mp2["correlation_energy_hartree"], -0.03552066349518875, abs_tol=1e-9
    )
    assert (mp2["n_basis"], mp2["n_occupied"], mp2["n_virtual"]) == (7, 5, 2)
    assert mp2["total_energy_hartree"] == pytest.approx(-74.99849834743068, abs=1e-9)
    assert mp2["correlation_energy_kcal_mol"] == pytest.approx(
        -22.28955286823825, abs=1e-9
    )
    assert len(mp2["notes"]) == 3
    for elements, coords in [
        ([2], [0.0, 0.0, 0.0]),
        ([], []),
        ([8, 1, 1], [0.0, 0.0]),
        ([8, 1, 1], [float("nan")] + water[1:]),
        (
            [6, 1, 1, 1],
            [0.0, 0.0, 0.0, 1.09, 0.0, 0.0, -0.36, 1.03, 0.0, -0.36, -0.52, 0.89],
        ),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_mp2_energy(elements, coords)

    methane = [
        0.0, 0.0, 0.0,
        0.629, 0.629, 0.629,
        0.629, -0.629, -0.629,
        -0.629, 0.629, -0.629,
        -0.629, -0.629, 0.629,
    ]
    xps = json.loads(
        sci_form.compute_xps_binding_energies(
            [6, 1, 1, 1, 1], methane, elements_filter=[6]
        )
    )
    assert len(xps["bindings"]) == 1
    assert 200.0 < xps["bindings"][0]["binding_energy_ev"] < 400.0
    with pytest.raises(ValueError):
        sci_form.compute_xps_binding_energies(
            [6, 1, 1, 1, 1], methane, elements_filter=[92]
        )
    for kwargs in [
        {"elements_filter": []},
        {"elements_filter": [6], "multiplicity": 0},
        {"elements_filter": [6], "charge": 1},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_xps_binding_energies(
                [6, 1, 1, 1, 1], methane, **kwargs
            )
    for elements, coords in [
        ([], []),
        ([6, 1, 1, 1, 1], methane[:-1]),
        ([6, 1, 1, 1, 1], methane + [1.0]),
        (
            [6, 1, 1, 1, 1],
            [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        ),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_xps_binding_energies(elements, coords)


def test_gcmc_empty_box_matches_the_ideal_gas():
    framework = {
        "cell": {"lattice": [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]},
        "atoms": [],
    }
    guest = {"epsilon_kcal_mol": 0.0, "sigma_angstrom": 3.0, "charge": 0.0}
    config = {
        "temperature_k": 300.0,
        "pressures_bar": [1.0],
        "equilibration_steps": 50000,
        "production_steps": 200000,
        "sample_interval": 20,
    }
    result = json.loads(
        sci_form.compute_gcmc_isotherm(
            json.dumps(framework), json.dumps(guest), json.dumps(config)
        )
    )
    point = result["points"][0]
    ideal = 1.0e5 * 1.0e-27 / (1.380649e-23 * 300.0)
    assert abs(point["mean_loading"] - ideal) / ideal < 0.15
    assert point["n_samples"] == 10000
    assert point["fugacity_bar"] > 0.0

    with pytest.raises(ValueError):
        sci_form.compute_gcmc_isotherm("notjson", json.dumps(guest), json.dumps(config))
    for bad_guest in [
        {**guest, "sigma_angstrom": 0.0},
        {**guest, "epsilon_kcal_mol": -1.0},
        {**guest, "charge": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_gcmc_isotherm(
                json.dumps(framework), json.dumps(bad_guest), json.dumps(config)
            )
    for bad_config in [
        {**config, "pressures_bar": []},
        {**config, "temperature_k": 0.0},
        {**config, "equilibration_steps": 0},
        {**config, "production_steps": 0},
        {**config, "translation_probability": 1.5},
        {**config, "cutoff_angstrom": 0.0},
        {**config, "max_guests": 0},
        {**config, "sample_interval": 0},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_gcmc_isotherm(
                json.dumps(framework), json.dumps(guest), json.dumps(bad_config)
            )
    with pytest.raises(ValueError):
        sci_form.compute_gcmc_isotherm(
            json.dumps(
                {
                    **framework,
                    "atoms": [
                        {
                            "element": 6,
                            "position": [0.0, 0.0, 0.0],
                            "charge": 0.0,
                            "epsilon_kcal_mol": 0.1,
                            "sigma_angstrom": 0.0,
                        }
                    ],
                }
            ),
            json.dumps(guest),
            json.dumps(config),
        )


def test_reaction_network_discovery_validates_rules():
    config = {
        "initial_species": ["C"],
        "rules": [
            {
                "name": "C1",
                "reactants": ["C"],
                "products": ["CC"],
                "barrier_ev": 0.05,
                "prefactor_s_inv": 1.0e12,
            }
        ],
        "max_depth": 2,
        "max_species": 10,
    }
    network = json.loads(sci_form.discover_reaction_network(json.dumps(config)))
    assert [s["smiles"] for s in network["species"]] == ["C", "CC"]
    assert json.loads(
        sci_form.discover_template_network(json.dumps(config))
    ) == network
    assert len(network["edges"]) == 1
    assert network["edges"][0]["barrier_ev"] == 0.05

    for rule in [
        {**config["rules"][0], "barrier_ev": -1.0},
        {**config["rules"][0], "reactants": []},
        {**config["rules"][0], "products": []},
        {**config["rules"][0], "prefactor_s_inv": 0.0},
        {**config["rules"][0], "reactants": ["Q"]},
        {**config["rules"][0], "products": ["Q"]},
        {**config["rules"][0], "reactants": [""]},
        {**config["rules"][0], "products": ["   "]},
    ]:
        with pytest.raises(ValueError):
            sci_form.discover_reaction_network(
                json.dumps({**config, "rules": [rule]})
            )
    for patch in [
        {"initial_species": []},
        {"rules": []},
        {"max_depth": 0},
        {"max_species": 0},
        {"initial_species": [""]},
        {"rules": [config["rules"][0], config["rules"][0]]},
        {"max_depth": 65},
        {"max_species": 100_001},
    ]:
        with pytest.raises(ValueError):
            sci_form.discover_reaction_network(json.dumps({**config, **patch}))
        with pytest.raises(ValueError):
            sci_form.discover_template_network(json.dumps({**config, **patch}))
    with pytest.raises(ValueError):
        sci_form.discover_reaction_network("notjson")


def test_raman_vcd_and_roa_report_finite_modes():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    raman = json.loads(sci_form.compute_raman_spectrum("O", [8, 1, 1], water, 0.01))
    assert len(raman["modes"]) == 3
    assert raman["modes"][0]["mode_index"] == 6
    assert math.isclose(
        raman["modes"][0]["frequency_cm1"], 1539.5722, abs_tol=0.05
    )
    assert math.isclose(
        raman["modes"][0]["activity"], 8.8933, abs_tol=0.01
    )
    assert 0.0 <= raman["modes"][0]["depolarization"] <= 0.75
    for step in [0.0, -0.01, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.compute_raman_spectrum("O", [8, 1, 1], water, step)
    with pytest.raises(ValueError):
        sci_form.compute_raman_spectrum("not_a_smiles", [8, 1, 1], water, 0.01)
    with pytest.raises(ValueError):
        sci_form.compute_raman_spectrum("O", [8, 1, 1], [0.0, 0.0], 0.01)

    vcd = json.loads(sci_form.compute_vcd_spectrum("O", [8, 1, 1], water, 1.0))
    assert len(vcd["modes"]) == 3
    assert all(math.isfinite(m["rotational_strength"]) for m in vcd["modes"])
    for frequency in [-1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.compute_vcd_spectrum("O", [8, 1, 1], water, frequency)
    with pytest.raises(ValueError):
        sci_form.compute_vcd_spectrum("not_a_smiles", [8, 1, 1], water)

    roa = json.loads(sci_form.compute_roa_spectrum("O", [8, 1, 1], water, 1.0))
    assert len(roa["modes"]) == 3
    assert all(math.isfinite(m["circular_intensity"]) for m in roa["modes"])
    assert all(math.isfinite(m["raman_activity"]) for m in roa["modes"])
    for frequency in [-1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.compute_roa_spectrum("O", [8, 1, 1], water, frequency)
    with pytest.raises(ValueError):
        sci_form.compute_roa_spectrum("not_a_smiles", [8, 1, 1], water)


def test_qmmm_mechanical_embedding_decomposition():
    system = {
        "qm_elements": [8, 1, 1],
        "qm_positions": [[0, 0, 0], [0.9572, 0, 0], [-0.239987, 0.927297, 0]],
        "mm_elements": [8],
        "mm_positions": [[0, 0, 5]],
        "mm_charges": [-0.5],
    }
    result = json.loads(
        sci_form.compute_qmmm_energy(json.dumps(system), "{}")
    )
    assert math.isclose(result["qm_energy_kcal_mol"], -47039.97870065027, abs_tol=1e-9)
    assert math.isclose(result["qm_mm_energy_kcal_mol"], 0.21693176554652638, abs_tol=1e-9)
    assert result["mm_mm_energy_kcal_mol"] == 0.0
    assert (result["n_qm"], result["n_mm"]) == (3, 1)
    parts = (
        result["qm_energy_kcal_mol"]
        + result["qm_mm_energy_kcal_mol"]
        + result["mm_mm_energy_kcal_mol"]
    )
    assert math.isclose(result["total_energy_kcal_mol"], parts, abs_tol=1e-9)

    empty_mm = {**system, "mm_elements": [], "mm_positions": [], "mm_charges": []}
    no_mm = json.loads(sci_form.compute_qmmm_energy(json.dumps(empty_mm), "{}"))
    assert no_mm["qm_mm_energy_kcal_mol"] == 0.0
    assert no_mm["mm_mm_energy_kcal_mol"] == 0.0

    coincident = {**system, "mm_positions": [[0, 0, 0]]}
    with pytest.raises(RuntimeError):
        sci_form.compute_qmmm_energy(json.dumps(coincident), "{}")
    with pytest.raises(RuntimeError):
        sci_form.compute_qmmm_energy(
            json.dumps(empty_mm), json.dumps({"method": "xtb", "qm_charge": -1})
        )
    with pytest.raises(ValueError):
        sci_form.compute_qmmm_energy("notjson", "{}")
    with pytest.raises(ValueError):
        sci_form.compute_qmmm_energy(json.dumps(system), "notjson")


def test_free_energy_estimators_recover_a_constant_offset():
    samples = [
        {"origin_state": 0, "reduced_potentials": [0.0, 1.5]},
        {"origin_state": 1, "reduced_potentials": [0.0, 1.5]},
    ]
    for estimator in ("fep", "bar", "mbar"):
        result = json.loads(
            sci_form.estimate_free_energy(json.dumps(samples), estimator)
        )
        assert result["estimator"] == estimator
        assert result["delta_f_kbt"] == [0.0, 1.5]
        assert math.isclose(
            result["delta_g_kcal_mol"][1], 0.888727424570645, abs_tol=1e-12
        )
        assert result["converged"] is True

    partial = json.loads(
        sci_form.estimate_free_energy(
            json.dumps(samples), "mbar", json.dumps({"tolerance": 1e-8})
        )
    )
    assert partial["delta_f_kbt"][1] == 1.5

    for bad_samples in [
        [],
        [{"origin_state": 0, "reduced_potentials": [0.0, 1.5]}],
        [{"origin_state": 0, "reduced_potentials": [0.0, float("nan")]}] * 4,
        [{"origin_state": 2, "reduced_potentials": [0.0, 1.5]}] * 4,
        [{"origin_state": 0, "reduced_potentials": [0.0]}] * 4,
    ]:
        with pytest.raises(ValueError):
            sci_form.estimate_free_energy(json.dumps(bad_samples), "mbar")
    for config in [
        {"tolerance": 0.0},
        {"tolerance": float("nan")},
        {"max_iterations": 0},
        {"n_states": 1},
        {"temperature_k": 0.0},
        {"temperature_k": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.estimate_free_energy(json.dumps(samples), "mbar", json.dumps(config))
    with pytest.raises(ValueError):
        sci_form.estimate_free_energy(json.dumps(samples), "foo")
    with pytest.raises(ValueError):
        sci_form.estimate_free_energy("notjson", "mbar")


def test_metadynamics_and_opes_run_requested_steps():
    coords = sci_form.embed("CCO", 42).coords
    meta = json.loads(
        sci_form.run_uff_metadynamics(
            "CCO", coords, json.dumps({"max_steps": 200, "seed": 42})
        )
    )
    assert meta["steps"] == 200
    assert len(meta["cv_trace"]) == 201
    assert len(meta["gaussians"]) == 3
    assert len(meta["final_coords"]) == 27
    assert all(math.isfinite(v) for v in meta["free_energy"]["values"])

    opes = json.loads(
        sci_form.run_uff_opes(
            "CCO", coords, json.dumps({"max_steps": 200, "seed": 42})
        )
    )
    assert opes["steps"] == 200
    assert len(opes["cv_trace"]) == 201
    assert len(opes["kernels"]) == 2
    assert all(math.isfinite(v) for v in opes["free_energy"]["values"])

    partial = json.loads(
        sci_form.run_uff_metadynamics(
            "CCO", coords, json.dumps({"max_steps": 10, "sigma": 0.2})
        )
    )
    assert partial["steps"] == 10

    for patch in [
        {"max_steps": 0},
        {"sigma": 0.0},
        {"bias_factor": 1.0},
        {"temperature_k": 0.0},
        {"grid_bins": 1},
        {"trace_stride": 0},
        {"cv": {"kind": "distance", "i": 0, "j": 99}},
    ]:
        with pytest.raises(ValueError):
            sci_form.run_uff_metadynamics(
                "CCO", coords, json.dumps(patch)
            )
        with pytest.raises(ValueError):
            sci_form.run_uff_opes("CCO", coords, json.dumps(patch))
    with pytest.raises(ValueError):
        sci_form.run_uff_metadynamics("CCO", coords[:-1], "{}")
    with pytest.raises(ValueError):
        sci_form.run_uff_metadynamics("CCO", coords, "notjson")
    with pytest.raises(ValueError):
        sci_form.run_uff_opes("CCO", coords, "notjson")


def test_correlated_reweighting_contract():
    trace = [
        {"step": 0, "cv": 0.0, "potential_kcal_mol": 0.0, "bias_kcal_mol": 0.0},
        {"step": 1, "cv": 0.5, "potential_kcal_mol": 0.0, "bias_kcal_mol": 0.0},
        {"step": 2, "cv": 1.0, "potential_kcal_mol": 0.0, "bias_kcal_mol": 0.0},
    ]
    config = {
        "grid_min": 0.0,
        "grid_max": 1.0,
        "grid_bins": 3,
        "temperature_k": 300.0,
        "block_size": 2,
    }
    trace_json = json.dumps(trace)
    result = json.loads(
        sci_form.reweight_free_energy_correlated(trace_json, json.dumps(config))
    )
    assert result["n_blocks"] == 2
    assert result["block_size"] == 2
    assert result["surface"]["values"] == [0.0, 0.0, 0.0]
    assert len(result["standard_error"]) == 3
    assert all(
        abs(error - 0.596161277592249) < 1e-12
        for error in result["standard_error"]
    )
    surface = json.loads(
        sci_form.reweight_free_energy(trace_json, json.dumps(config))
    )
    assert result["surface"] == surface

    for bad in [
        {**config, "grid_bins": 1},
        {**config, "temperature_k": 0.0},
        {**config, "block_size": 0},
        {**config, "grid_min": 1.0, "grid_max": 0.0},
    ]:
        with pytest.raises(ValueError):
            sci_form.reweight_free_energy(trace_json, json.dumps(bad))
        with pytest.raises(ValueError):
            sci_form.reweight_free_energy_correlated(
                trace_json, json.dumps(bad)
            )

    for block_size in (3, 4, 100):
        with pytest.raises(ValueError):
            sci_form.reweight_free_energy_correlated(
                trace_json, json.dumps({**config, "block_size": block_size})
            )

    overflow = json.dumps(
        [{**trace[0], "bias_kcal_mol": 1.0e6}]
    )
    underflow = json.dumps(
        [{**trace[0], "bias_kcal_mol": -1.0e6}]
    )
    with pytest.raises(RuntimeError):
        sci_form.reweight_free_energy_correlated(
            overflow, json.dumps({**config, "block_size": 1})
        )
    with pytest.raises(RuntimeError):
        sci_form.reweight_free_energy_correlated(
            underflow, json.dumps({**config, "block_size": 1})
        )

    with pytest.raises(ValueError):
        sci_form.reweight_free_energy_correlated("[]", json.dumps(config))
    with pytest.raises(ValueError):
        sci_form.reweight_free_energy_correlated("notjson", json.dumps(config))
    with pytest.raises(ValueError):
        sci_form.reweight_free_energy_correlated(trace_json, "notjson")


def test_conformal_calibration_radius():
    result = json.loads(
        sci_form.conformal_calibrate([1.0, 2.0, 3.0], [1.1, 2.1, 3.1], 0.9)
    )
    assert math.isclose(result["radius"], 0.1, abs_tol=1e-12)
    assert result["coverage"] == 0.9
    assert result["n_calibration"] == 3
    for predictions, targets, coverage in [
        ([1.0, 2.0], [1.0], 0.9),
        ([], [], 0.9),
        ([1.0, 2.0], [1.0, 2.0], 0.0),
        ([1.0, 2.0], [1.0, 2.0], 1.0),
        ([1.0, 2.0], [1.0, 2.0], float("nan")),
        ([1.0, float("nan")], [1.0, 2.0], 0.9),
        ([1.0, 2.0], [1.0, float("inf")], 0.9),
    ]:
        with pytest.raises(ValueError):
            sci_form.conformal_calibrate(predictions, targets, coverage)


def test_rism_ideal_gas_limit():
    beta_u = [0.0] * 8
    susceptibility = [0.03] * 8
    config = {
        "nx": 2,
        "ny": 2,
        "nz": 2,
        "box_length_angstrom": 8.0,
        "temperature_k": 300.0,
        "bulk_density_angstrom3": 0.03,
        "max_iterations": 20,
        "mixing": 0.5,
        "tolerance": 1e-6,
    }
    result = json.loads(
        sci_form.solve_3d_rism(beta_u, susceptibility, json.dumps(config))
    )
    assert result["converged"] is True
    assert math.isclose(result["mean_g"], 1.0, abs_tol=1e-8)
    assert math.isclose(result["max_g"], 1.0, abs_tol=1e-8)
    assert result["shape"] == [2, 2, 2]
    assert len(result["g"]) == 8

    partial = json.loads(sci_form.solve_3d_rism(beta_u, susceptibility, json.dumps({**config, "tolerance": 1e-5})))
    assert partial["shape"] == [2, 2, 2]

    for patch in [
        {"nx": 1},
        {"ny": 1},
        {"nz": 1},
        {"mixing": 0.0},
        {"mixing": 1.5},
        {"tolerance": 0.0},
        {"max_iterations": 0},
        {"box_length_angstrom": 0.0},
        {"temperature_k": 0.0},
        {"bulk_density_angstrom3": -1.0},
    ]:
        with pytest.raises(ValueError):
            sci_form.solve_3d_rism(
                beta_u, susceptibility, json.dumps({**config, **patch})
            )
    for potential, response in [
        ([], []),
        (beta_u[:-1], susceptibility),
        (beta_u, susceptibility[:-1]),
        ([float("nan")] * 8, susceptibility),
        (beta_u, [float("inf")] * 8),
    ]:
        with pytest.raises(ValueError):
            sci_form.solve_3d_rism(potential, response, json.dumps(config))
    with pytest.raises(ValueError):
        sci_form.solve_3d_rism(beta_u, susceptibility, "notjson")


def test_kmc_conserves_mass_and_is_deterministic():
    config = {
        "species": [
            {"id": "A", "initial_count": 10},
            {"id": "B", "initial_count": 0},
        ],
        "steps": [
            {
                "step": {
                    "step_id": "A-to-B",
                    "activation_free_energy_ev": 0.05,
                    "reaction_free_energy_ev": -0.1,
                    "prefactor_s_inv": 1.0e12,
                },
                "reactants": [[0, 1]],
                "products": [[1, 1]],
            }
        ],
        "state": {"temperature_k": 300.0, "pressure_bar": 1.0},
        "max_events": 20,
        "max_time_s": 1.0,
        "seed": 7,
        "frame_stride": 5,
    }
    result = json.loads(sci_form.run_kinetic_monte_carlo(json.dumps(config)))
    assert result["final_counts"] == [0, 10]
    assert result["stopped_on_limit"] is False
    assert len(result["frames"]) == 3
    for event in result["events"]:
        assert event["counts"][0] + event["counts"][1] == 10
    replay = json.loads(sci_form.run_kinetic_monte_carlo(json.dumps(config)))
    assert replay == result

    partial = {k: config[k] for k in ("species", "steps", "state")}
    partial["max_events"] = 5
    partial_result = json.loads(
        sci_form.run_kinetic_monte_carlo(json.dumps(partial))
    )
    assert len(partial_result["events"]) == 5

    for patch in [
        {"max_events": 0},
        {"frame_stride": 0},
        {"max_time_s": 0.0},
        {"species": []},
        {"steps": []},
        {"state": {"temperature_k": 0.0, "pressure_bar": 1.0}},
        {"state": {"temperature_k": 300.0, "pressure_bar": 0.0}},
    ]:
        with pytest.raises(ValueError):
            sci_form.run_kinetic_monte_carlo(json.dumps({**config, **patch}))
    with pytest.raises(ValueError):
        sci_form.run_kinetic_monte_carlo("notjson")


def test_pbe0_water_converges():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = json.loads(
        sci_form.compute_pbe0_energy([8, 1, 1], water, 50)
    )
    assert result["converged"] is True
    assert result["method"] == "Pbe0"
    assert result["n_electrons"] == 10
    assert result["n_basis"] == 7
    assert math.isclose(result["total_energy"], -75.24554704189438, abs_tol=1e-9)
    assert math.isclose(result["gap"], 14.491445021611185, abs_tol=1e-9)
    for max_iterations in (0, -1):
        with pytest.raises(ValueError):
            sci_form.compute_pbe0_energy([8, 1, 1], water, max_iterations)
    with pytest.raises(RuntimeError):
        sci_form.compute_pbe0_energy([8, 1, 1], water, 1)
    with pytest.raises(ValueError):
        sci_form.compute_pbe0_energy([8, 1, 1], [0.0, 0.0], 50)
    with pytest.raises(ValueError):
        sci_form.compute_pbe0_energy([], [], 50)
    broken = water.copy()
    broken[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.compute_pbe0_energy([8, 1, 1], broken, 50)
    with pytest.raises(ValueError):
        sci_form.compute_pbe0_energy([6, 1, 1, 1], [0.0, 0.0, 0.0, 1.09, 0.0, 0.0, -0.36, 1.03, 0.0, -0.36, -0.52, 0.89], 50)


def test_cpm_molecular_mode_keeps_a_molecule_neutral():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    molecule = sci_form.compute_cpm_charges([8, 1, 1], water, molecular=True)
    assert molecule.total_charge == pytest.approx(0.0, abs=1e-9)
    assert molecule.charges[0] < 0.0 < molecule.charges[1]
    assert sci_form.compute_cpm_charges([8, 1, 1], water).total_charge < -0.5
    scan = sci_form.compute_cpm_surface([8, 1, 1], water, 3.5, 15.5, 25, molecular=True)
    assert scan.total_charge[0] == pytest.approx(0.0, abs=1e-9)
    assert scan.total_charge[-1] > 0.1
    # the convention of 3.4.0 and before
    old = sci_form.compute_cpm_charges([8, 1, 1], water, mu_ev=-4.44)
    assert old.mu_ev == pytest.approx(4.44)
    assert old.charges == sci_form.compute_cpm_charges([8, 1, 1], water).charges
    old_scan = sci_form.compute_cpm_surface([8, 1, 1], water, mu_min=-5.5, mu_max=-3.5)
    assert old_scan.total_charge == sci_form.compute_cpm_surface([8, 1, 1], water).total_charge


def test_cpm_surface_validation_and_values():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    surface = sci_form.compute_cpm_surface([8, 1, 1], water)
    assert len(surface.mu_values) == 10
    assert surface.mu_values[0] == pytest.approx(3.5, abs=1e-12)
    assert surface.mu_values[-1] == pytest.approx(5.5, abs=1e-12)
    assert surface.total_charge[0] == pytest.approx(-0.886844087496441, abs=1e-12)
    assert surface.total_charge[-1] == pytest.approx(-0.4202729936406555, abs=1e-12)
    assert surface.capacitance[0] == pytest.approx(0.23328554692789338, abs=1e-12)
    assert surface.free_energy[0] == pytest.approx(-1.6892835257687246, abs=1e-12)
    assert surface.all_converged is True
    for kwargs in [
        {"mu_min": 5.5, "mu_max": 3.5},
        {"mu_min": 4.44, "mu_max": 4.44},
        {"mu_min": float("nan")},
        {"mu_max": float("inf")},
        {"n_points": 1},
        {"dielectric": 0.5},
        {"dielectric": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_cpm_surface([8, 1, 1], water, **kwargs)
    for coords in [water[:-1], water + [1.0], []]:
        with pytest.raises(ValueError):
            sci_form.compute_cpm_surface([8, 1, 1], coords)
    with pytest.raises(ValueError):
        sci_form.compute_cpm_surface([], [])


def test_giao_nmr_validation_and_water_values():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = sci_form.compute_giao_nmr([8, 1, 1], water, nucleus="1H")
    assert result.nucleus == "1H"
    assert result.method == "RHF/GIAO"
    assert result.basis_set == "STO-3G"
    assert result.charge == 0 and result.multiplicity == 1
    assert result.n_basis == 7 and result.n_target_atoms == 2
    assert result.scf_converged is True
    assert result.scf_iterations == 8
    assert result.total_energy_hartree == pytest.approx(-74.96297768393549, abs=1e-12)
    assert result.chemical_shifts == pytest.approx(
        [20.571745539049964, 20.58437132306211], abs=1e-12
    )
    for coords in [water[:-1], water + [1.0], []]:
        with pytest.raises(ValueError):
            sci_form.compute_giao_nmr([8, 1, 1], coords)
    with pytest.raises(ValueError):
        sci_form.compute_giao_nmr([], [])
    with pytest.raises(ValueError):
        sci_form.compute_giao_nmr(
            [8, 1, 1],
            [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0],
        )

    anion = sci_form.compute_giao_nmr(
        [8], [0.0, 0.0, 0.0], nucleus="17O", charge=-2, multiplicity=1, max_scf_iter=50
    )
    assert anion.charge == -2 and anion.multiplicity == 1
    assert anion.total_energy_hartree == pytest.approx(-72.31180548524047, abs=1e-9)
    for kwargs in [
        {"charge": 10},
        {"multiplicity": 0},
        {"max_scf_iter": 0},
        {"max_scf_iter": -1},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_giao_nmr([8], [0.0, 0.0, 0.0], nucleus="17O", **kwargs)


def test_htst_rate_and_sweep_validation():
    rate = sci_form.compute_htst_rate(0.2, -0.1, 300.0)
    assert rate.step_id == "step"
    assert rate.forward_rate_s_inv == pytest.approx(2729583501.679446, abs=1e-3)
    assert rate.reverse_rate_s_inv == pytest.approx(57038792.46247201, abs=1e-3)
    assert rate.equilibrium_constant == pytest.approx(47.85486129418576, abs=1e-12)
    custom = sci_form.compute_htst_rate(
        0.2, -0.1, 300.0, prefactor_s_inv=1.0e12
    )
    assert custom.forward_rate_s_inv == pytest.approx(436664490.35612327, abs=1e-3)
    for kwargs in [
        {"temperature_k": 0.0},
        {"temperature_k": -1.0},
        {"temperature_k": float("nan")},
        {"prefactor_s_inv": 0.0},
        {"prefactor_s_inv": -1.0},
        {"prefactor_s_inv": float("nan")},
        {"prefactor_s_inv": float("inf")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_htst_rate(0.2, -0.1, **kwargs)
    with pytest.raises(ValueError):
        sci_form.compute_htst_rate(-0.1, -0.1, 300.0)
    with pytest.raises(ValueError):
        sci_form.compute_htst_rate(0.2, float("nan"), 300.0)

    sweep = sci_form.compute_htst_sweep(0.2, -0.1, [300.0, 400.0])
    assert len(sweep) == 2
    assert sweep[0].forward_rate_s_inv == pytest.approx(2729583501.679446, abs=1e-3)
    assert sweep[1].forward_rate_s_inv == pytest.approx(25176662146.366444, abs=1e-3)
    for temps in [[], [300.0, 0.0], [300.0, float("nan")], [300.0, -1.0]]:
        with pytest.raises(ValueError):
            sci_form.compute_htst_sweep(0.2, -0.1, temps)


def test_qmmm_mechanical_embedding_and_xtb_spin_gate():
    system = {
        "qm_elements": [8, 1, 1],
        "qm_positions": [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239987, 0.927297, 0.0],
        ],
        "mm_elements": [8],
        "mm_positions": [[0.0, 0.0, 5.0]],
        "mm_charges": [-0.5],
    }
    uhf = json.loads(
        sci_form.compute_qmmm_energy(
            json.dumps(system),
            json.dumps(
                {
                    "method": "uhf",
                    "qm_charge": 0,
                    "qm_multiplicity": 1,
                    "include_mm_mm": True,
                }
            ),
        )
    )
    assert uhf["n_qm"] == 3 and uhf["n_mm"] == 1
    assert uhf["qm_energy_kcal_mol"] == pytest.approx(-47039.97870065027, abs=1e-6)
    assert uhf["qm_mm_energy_kcal_mol"] == pytest.approx(
        uhf["total_energy_kcal_mol"] - uhf["qm_energy_kcal_mol"] - uhf["mm_mm_energy_kcal_mol"],
        abs=1e-9,
    )
    xtb = json.loads(
        sci_form.compute_qmmm_energy(
            json.dumps(system),
            json.dumps(
                {
                    "method": "xtb",
                    "qm_charge": 0,
                    "qm_multiplicity": 1,
                    "include_mm_mm": True,
                }
            ),
        )
    )
    assert xtb["total_energy_kcal_mol"] == pytest.approx(-3181.3724089093485, abs=1e-6)
    for multiplicity in [2, 3]:
        with pytest.raises(RuntimeError):
            sci_form.compute_qmmm_energy(
                json.dumps(system),
                json.dumps(
                    {
                        "method": "xtb",
                        "qm_charge": 0,
                        "qm_multiplicity": multiplicity,
                    }
                ),
            )
    with pytest.raises(ValueError):
        sci_form.compute_qmmm_energy("not-json", "{}")
    with pytest.raises(ValueError):
        sci_form.compute_qmmm_energy(json.dumps(system), "not-json")


def test_thermal_property_chart_rejects_non_finite_ln_k():
    chart = sci_form.compute_thermal_prop_chart(0.2, 10.0, [300.0, 400.0])
    assert chart.title == "Thermal Properties"
    assert [series.series_id for series in chart.series] == [
        "arrhenius",
        "equilibrium_constant",
    ]
    assert all(math.isfinite(value) for series in chart.series for value in series.y)
    assert chart.series[1].y[0] == pytest.approx(-386.81727071834405, abs=1e-9)
    for reaction_free_energy in [100.0, -100.0]:
        with pytest.raises(ValueError):
            sci_form.compute_thermal_prop_chart(
                0.2, reaction_free_energy, [300.0, 400.0]
            )
    with pytest.raises(ValueError):
        sci_form.compute_thermal_prop_chart(0.2, 10.0, [])


def test_gsm_mbh_htst_step_contract_and_measured_barrier():
    # Fixed staggered / 120-degree-rotated ethane endpoints. Using independent
    # embedding seeds here made the test depend on the embedder's hydrogen
    # permutation, which can turn a torsion into a Cartesian clash.
    reactant = [
        -0.7622005939483643, -0.005560997873544693, -0.06853387504816055,
        0.7405127882957458, -0.03335829824209213, 0.02481810934841633,
        -1.1345206499099731, -0.16261477768421173, 0.9831891059875488,
        -1.065557837486267, 1.0133341550827026, -0.3401004374027252,
        -1.2027016878128052, -0.8066222071647644, -0.6562017798423767,
        1.0532429218292236, 0.8923130631446838, 0.5541571974754333,
        1.2244774103164673, 0.046977680176496506, -0.9764147400856018,
        1.1467477083206177, -0.94446861743927, 0.4790864884853363,
    ]
    product = [
        -0.7622005939483643, -0.005560997873544693, -0.06853387504816055,
        0.7405127882957458, -0.03335829824209213, 0.02481810934841633,
        -1.1345206499099731, -0.16261477768421173, 0.9831891059875488,
        -1.065557837486267, 1.0133341550827026, -0.3401004374027252,
        -1.2027016878128052, -0.8066222071647644, -0.6562017798423767,
        1.0166638527471474, -0.9459421551808677, 0.5956059592434211,
        1.138005458612453, 0.8061207930075355, 0.6415978722955222,
        1.2531789627994288, 0.038952066795897966, -0.9413357028920126,
    ]
    result = json.loads(
        sci_form.analyze_gsm_mbh_htst_step(
            "CC",
            reactant,
            product,
            method="uff",
            step_id="ethane-torsion",
            temperature_k=298.15,
            pressure_bar=1.0,
        )
    )
    assert result["method"] == "uff"
    assert result["step_id"] == "ethane-torsion"
    assert result["converged"] is True
    assert result["barrier_kcal_mol"] == pytest.approx(2.712040570744479, abs=1e-9)
    assert result["reverse_barrier_kcal_mol"] == pytest.approx(
        2.7272719088380883, abs=1e-9
    )
    assert result["ts_energy_kcal_mol"] == pytest.approx(6.473669014146754, abs=1e-9)
    assert result["imaginary_frequency_cm1"] == pytest.approx(-130.38377586986303, abs=1e-9)
    assert result["n_blocks"] == 0 and result["n_flexible"] == 8
    assert result["n_nodes"] == 11 and result["energy_evaluations"] > 0
    assert result["forward_rate_s_inv"] == pytest.approx(63873692932.2281, rel=1e-9)
    assert result["reverse_rate_s_inv"] == pytest.approx(62252582853.784546, rel=1e-9)
    assert result["equilibrium_constant"] == pytest.approx(1.0260408484938068, abs=1e-12)

    for args in [
        ("CC", reactant[:-1], product, "uff"),
        ("CC", reactant, product[:-1], "uff"),
        ("CC", reactant, reactant, "uff"),
    ]:
        with pytest.raises(ValueError):
            sci_form.analyze_gsm_mbh_htst_step(
                *args, temperature_k=298.15, pressure_bar=1.0
            )
    with pytest.raises(ValueError):
        sci_form.analyze_gsm_mbh_htst_step(
            "CC", reactant, product, method="foo"
        )
    for kwargs in [
        {"temperature_k": 0.0},
        {"temperature_k": float("nan")},
        {"pressure_bar": 0.0},
        {"pressure_bar": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.analyze_gsm_mbh_htst_step(
                "CC", reactant, product, method="uff", **kwargs
            )
    with pytest.raises(ValueError):
        sci_form.analyze_gsm_mbh_htst_step(
            "not_a_smiles", reactant, product, method="uff"
        )


def test_microkinetic_network_and_steady_state_validation():
    network = json.loads(sci_form.solve_microkinetic_network(n_steps=20))
    assert network["n_steps"] == 20
    assert network["n_rates"] == 1
    assert len(network["final_populations"]) == 2
    assert network["final_populations"][0] + network["final_populations"][1] == pytest.approx(
        1.0, abs=1e-12
    )
    steady = json.loads(
        sci_form.solve_microkinetic_steady_state(n_steps=20, tol=1e-10)
    )
    assert steady["tol"] == 1e-10
    assert len(steady["final_populations"]) == 2
    assert math.isfinite(steady["residual"])

    diagnostics = json.loads(sci_form.extract_kinetics_diagnostics())
    assert diagnostics["is_steady_state"] is False
    assert diagnostics["max_population"] == pytest.approx(0.9800069400037741, abs=1e-15)
    assert diagnostics["total_population"] == pytest.approx(1.0000000000000002, abs=1e-15)
    assert diagnostics["mass_conservation_error"] == pytest.approx(
        2.220446049250313e-16, abs=1e-18
    )
    assert diagnostics["max_rate_of_change"] == pytest.approx(7.94623340044654e-6, rel=1e-12)

    custom = {
        "species": ["A", "B"],
        "steps": [
            {
                "step_id": "A->B",
                "activation_free_energy_ev": 0.5,
                "reaction_free_energy_ev": -0.1,
                "prefactor_s_inv": None,
            }
        ],
        "stoichiometry": [[[0, -1.0], [1, 1.0]]],
        "initial_populations": [1.0, 0.0],
        "total_time_s": 0.001,
        "n_frames": 2,
        "state": {"temperature_k": 298.15, "pressure_bar": 1.0},
    }
    custom_json = json.dumps(custom)
    fast = json.loads(sci_form.extract_kinetics_diagnostics(custom_json, n_steps=2))
    slow = json.loads(sci_form.extract_kinetics_diagnostics(custom_json, n_steps=20))
    assert fast["max_rate_of_change"] == pytest.approx(980.0069400033173, rel=1e-12)
    assert slow["max_rate_of_change"] == pytest.approx(7.94623340044654e-6, rel=1e-12)
    assert json.loads(sci_form.solve_microkinetic_network(custom_json, n_steps=20))[
        "n_steps"
    ] == 20
    assert json.loads(
        sci_form.solve_microkinetic_steady_state(custom_json, n_steps=2, tol=1e-10)
    )["n_steps"] == 2

    for n_steps in [0, 1, -1, 1.5, float("nan"), float("inf")]:
        for function in (
            sci_form.extract_kinetics_diagnostics,
            sci_form.solve_microkinetic_network,
            sci_form.solve_microkinetic_steady_state,
        ):
            with pytest.raises(ValueError):
                function(n_steps=n_steps)
    for tol in [0.0, -1.0, float("nan"), float("inf")]:
        with pytest.raises(ValueError):
            sci_form.solve_microkinetic_steady_state(n_steps=20, tol=tol)
    for function in (
        sci_form.extract_kinetics_diagnostics,
        sci_form.solve_microkinetic_network,
        sci_form.solve_microkinetic_steady_state,
    ):
        with pytest.raises(ValueError):
            function(network_json="not-json")


def test_all_nuclide_nmr_registry_and_driver():
    isotopes = json.loads(sci_form.active_nmr_isotopes(6))
    assert [iso["label"] for iso in isotopes] == ["13C"]
    assert json.loads(sci_form.active_nmr_isotopes(0)) == []

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = json.loads(
        sci_form.compute_all_nmr([8, 1, 1], water, "{}")
    )
    assert [n["nucleus"] for n in result["nuclei"]] == ["1H", "17O"]
    assert all(n["scf_converged"] for n in result["nuclei"])
    assert result["failures"] == []
    assert result["nuclei"][0]["n_target_atoms"] == 2
    assert result["nuclei"][1]["n_target_atoms"] == 1

    with pytest.raises(ValueError):
        sci_form.compute_all_nmr([8, 1, 1], water, json.dumps({"max_scf_iterations": 0}))
    with pytest.raises(ValueError):
        sci_form.compute_all_nmr([8, 1, 1], water, json.dumps({"multiplicity": 0}))
    with pytest.raises(ValueError):
        sci_form.compute_all_nmr(
            [8, 1, 1],
            [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0],
            "{}",
        )
    with pytest.raises(ValueError):
        sci_form.compute_all_nmr([8, 1, 1], [0.0, 0.0], "{}")
    with pytest.raises(ValueError):
        sci_form.compute_all_nmr([8, 1, 1], water, "notjson")


def test_active_learning_proposes_and_validates_requests():
    model = {"trees": [], "n_trees": 0, "oob_score": None}
    request = {
        "model": model,
        "labeled": [
            {"features": [0.0], "target": 0.0},
            {"features": [1.0], "target": 0.0},
        ],
        "candidates": [[0.0], [0.25], [0.5], [0.75], [1.0]],
        "acquisition": {"kind": "distance"},
        "n": 1,
    }
    assert json.loads(sci_form.active_learning_propose(json.dumps(request))) == [2]
    deep_model = {
        "trees": [
            {
                "Split": {
                    "feature": 1,
                    "threshold": 0.5,
                    "left": {"Leaf": {"value": 0.0}},
                    "right": {"Leaf": {"value": 1.0}},
                }
            }
        ],
        "n_trees": 1,
        "oob_score": None,
    }
    with pytest.raises(ValueError):
        sci_form.active_learning_propose(
            json.dumps(
                {
                    **request,
                    "model": deep_model,
                    "labeled": [{"features": [0.0, 0.0], "target": 0.0}],
                    "candidates": [[0.0], [1.0]],
                }
            )
        )
    deep = json.loads(
        sci_form.active_learning_propose(
            json.dumps(
                {
                    **request,
                    "model": deep_model,
                    "labeled": [{"features": [0.0, 0.0], "target": 0.0}],
                    "candidates": [[0.0, 0.0], [1.0, 1.0]],
                }
            )
        )
    )
    assert deep == [1]

    for update in (
        {"n": 0},
        {"candidates": []},
        {"labeled": []},
        {"candidates": [[1.0, 2.0]]},
        {"acquisition": {"kind": "hybrid", "uncertainty_weight": 1.5}},
        {"acquisition": {"kind": "foo"}},
    ):
        with pytest.raises((ValueError, RuntimeError)):
            sci_form.active_learning_propose(json.dumps({**request, **update}))
    with pytest.raises(ValueError):
        sci_form.active_learning_propose("notjson")


def test_md_trajectory_and_uff_conformer_search():
    coords = sci_form.embed("CCO", 42).coords
    trajectory = sci_form.compute_md_trajectory("CCO", coords, 10, 0.25, 7)
    assert len(trajectory.frames) == 11
    assert trajectory.frames[-1].step == 10
    assert math.isclose(trajectory.frames[-1].time_fs, 2.5, abs_tol=1e-12)
    assert math.isfinite(trajectory.energy_drift_percent)

    nvt = sci_form.compute_md_trajectory_nvt(
        "CCO", coords, 100, 0.25, 17, target_temp_k=300.0, thermostat_tau_fs=10.0
    )
    assert len(nvt.frames) == 101
    assert nvt.energy_drift_percent is None
    assert all(math.isfinite(frame.temperature_k) for frame in nvt.frames)

    rigid = sci_form.compute_md_trajectory_nvt(
        "CCO", coords, 200, 2.0, 17, constrain_hydrogens=True
    )
    for h, heavy in ((3, 0), (6, 1), (8, 2)):
        lengths = [
            math.dist(x[3 * h : 3 * h + 3], x[3 * heavy : 3 * heavy + 3])
            for x in (coords, rigid.frames[-1].coords)
        ]
        assert lengths[1] == pytest.approx(lengths[0], abs=1e-8)

    for kwargs in (
        {"n_steps": 0},
        {"dt_fs": 0.0},
        {"dt_fs": float("nan")},
    ):
        with pytest.raises((ValueError, RuntimeError)):
            sci_form.compute_md_trajectory("CCO", coords, **kwargs)
    with pytest.raises((ValueError, RuntimeError)):
        sci_form.compute_md_trajectory_nvt(
            "CCO", coords, 5, 0.25, 7, target_temp_k=0.0
        )
    with pytest.raises((ValueError, RuntimeError)):
        sci_form.compute_md_trajectory_nvt(
            "CCO", coords, 5, 0.25, 7, thermostat_tau_fs=0.0
        )

    search = sci_form.search_conformers_with_uff("CCCC", 5, 42, 0.5)
    assert search.generated >= 1
    assert search.unique >= 1
    assert search.unique == len(search.conformers) == len(search.clusters)
    assert search.rotatable_bonds >= 1
    assert all(
        search.conformers[i - 1].energy_kcal_mol
        <= search.conformers[i].energy_kcal_mol
        for i in range(1, len(search.conformers))
    )
    for threshold in (0.0, -0.5, float("nan")):
        with pytest.raises((ValueError, RuntimeError)):
            sci_form.search_conformers_with_uff("CCCC", 2, 42, threshold)


def test_bond_orders_and_metal_topology():
    h2 = sci_form.compute_bond_orders([1, 1], [0.0, 0.0, 0.0, 0.74, 0.0, 0.0])
    assert h2.atom_pairs == [(0, 1)]
    assert math.isclose(h2.distances[0], 0.74, abs_tol=1e-12)
    assert math.isclose(h2.wiberg[0], 1.0, abs_tol=1e-6)
    assert math.isclose(h2.mayer[0], 1.0, abs_tol=1e-6)
    assert math.isclose(h2.wiberg_valence[0], h2.wiberg[0], abs_tol=1e-12)
    single = sci_form.compute_bond_orders([8], [0.0, 0.0, 0.0])
    assert single.atom_pairs == []
    with pytest.raises(ValueError):
        sci_form.compute_bond_orders([1, 1], [0.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_bond_orders([1], [float("nan"), 0.0, 0.0])
    for invalid_z in (0, 119):
        with pytest.raises(ValueError):
            sci_form.compute_bond_orders([invalid_z], [0.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_bond_orders([104], [0.0, 0.0, 0.0])

    cisplatin = [78, 17, 17, 7, 7, 1, 1, 1, 1, 1, 1]
    positions = [
        0.0, 0.0, 0.0,
        2.32, 0.0, 0.0,
        -2.32, 0.0, 0.0,
        0.0, 2.05, 0.0,
        0.0, -2.05, 0.0,
        0.90, 2.65, 0.0,
        -0.90, 2.65, 0.0,
        0.00, 2.05, 0.95,
        0.90, -2.65, 0.0,
        -0.90, -2.65, 0.0,
        0.00, -2.05, -0.95,
    ]
    topology = sci_form.compute_topology(cisplatin, positions)
    assert len(topology.metal_centers) == 1
    center = topology.metal_centers[0]
    assert center.element == 78
    assert center.coordination_number == 4
    assert center.geometry == "squareplanar"
    assert center.geometry_score > 0.8

    with pytest.raises(ValueError):
        sci_form.compute_topology([78], [0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_topology([78], [float("nan"), 0.0, 0.0])
    for invalid_z in (0, 119):
        with pytest.raises(ValueError):
            sci_form.compute_topology([invalid_z], [0.0, 0.0, 0.0])


def test_refine_barrier_with_gsm_contract():
    config = json.dumps({"max_nodes": 3, "max_iter": 2, "step_size": 0.1})
    result = json.loads(
        sci_form.refine_barrier_with_gsm(
            "[H][H]", [0.0, 0.0, 0.0, 0.74, 0.0, 0.0], [0.0, 0.0, 0.0, 1.2, 0.0, 0.0], "uff", config
        )
    )
    assert result["barrier_ev"] == pytest.approx(4.9578828050863635, abs=1e-12)
    assert result["barrier_kcal_mol"] == pytest.approx(114.33149870355312, abs=1e-12)
    assert result["ts_energy_kcal_mol"] == pytest.approx(114.8172083561935, abs=1e-12)
    assert result["n_nodes"] == 3
    assert result["energy_evaluations"] == 312

    for args in [
        ("[H][H]", [0.0, 0.0, 0.0, 0.74, 0.0, 0.0], [0.0, 0.0, 0.0, 1.2, 0.0, 0.0], "nope", config),
        ("", [0.0, 0.0, 0.0, 0.74, 0.0, 0.0], [0.0, 0.0, 0.0, 1.2, 0.0, 0.0], "uff", config),
        ("[H][H]", [0.0, 0.0, 0.0, 0.74, 0.0], [0.0, 0.0, 0.0, 1.2, 0.0, 0.0], "uff", config),
        ("[H][H]", [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0], [0.0, 0.0, 0.0, 1.2, 0.0, 0.0], "uff", config),
        ("[H][H]", [0.0, 0.0, 0.0, 0.74, 0.0, 0.0], [0.0, 0.0, 0.0, 1.2, 0.0, 0.0], "uff", json.dumps({"max_nodes": 2})),
    ]:
        with pytest.raises(ValueError):
            sci_form.refine_barrier_with_gsm(*args)


def test_ecfp_batch_contract():
    batch = sci_form.compute_ecfp_batch(["CCO", "c1ccccc1"], 2, 1024)
    assert [fp.n_bits for fp in batch] == [1024, 1024]
    single = sci_form.compute_ecfp("CCO", 2, 1024)
    assert batch[0].on_bits == single.on_bits
    assert batch[0].raw_features == single.raw_features
    replay = sci_form.compute_ecfp_batch(["CCO", "c1ccccc1"], 2, 1024)
    assert [fp.on_bits for fp in replay] == [fp.on_bits for fp in batch]
    assert sci_form.compute_ecfp_batch([], 2, 1024) == []
    for n_bits in (0, 63):
        with pytest.raises(ValueError):
            sci_form.compute_ecfp_batch(["CCO"], 2, n_bits)
    with pytest.raises(ValueError):
        sci_form.compute_ecfp_batch(["not_a_smiles"], 2, 1024)


def test_orbital_mesh_validation_and_positive_case():
    water = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]
    mesh = sci_form.compute_orbital_mesh(
        [8, 1, 1], water, "eht", 0, 0.4, 3.0, 0.02
    )
    assert mesh.num_triangles > 0
    assert mesh.gap != 0.0 and math.isfinite(mesh.gap)
    assert len(mesh.vertices) == len(mesh.normals)
    for kwargs in (
        {"padding": -1.0},
        {"padding": float("nan")},
        {"isovalue": float("nan")},
        {"isovalue": float("inf")},
        {"mo_index": 9999},
    ):
        with pytest.raises((ValueError, RuntimeError)):
            sci_form.compute_orbital_mesh([8, 1, 1], water, "eht", **kwargs)
    with pytest.raises(ValueError):
        sci_form.compute_orbital_mesh([8, 1, 1], water, "dft")


def test_beta_kpm_dos_validation_and_spectrum():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = sci_form.beta.beta_compute_kpm_dos([8, 1, 1], water, 100, 0.0)
    assert len(result.energies) == 500
    assert len(result.total_dos) == 500
    assert result.e_min < result.e_max
    assert all(math.isfinite(v) for v in result.total_dos)
    assert max(result.total_dos) > 0.0
    assert result.order == 100

    for order, temperature in [(0, 0.0), (1, -1.0), (100, float("nan"))]:
        with pytest.raises(ValueError):
            sci_form.beta.beta_compute_kpm_dos([8, 1, 1], water, order, temperature)
    with pytest.raises(ValueError):
        sci_form.beta.beta_compute_kpm_dos([8, 1, 1], [0.0, 0.0], 100, 0.0)


def test_beta_kpm_mulliken_aggregates_valence_charges():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    kpm = sci_form.beta.beta_compute_kpm_mulliken([8, 1, 1], water)
    eht = sci_form.compute_population([8, 1, 1], water)

    assert len(kpm.mulliken_charges) == 3
    assert len(kpm.orbital_populations) == 6
    assert kpm.n_electrons_target == 8
    assert abs(kpm.n_electrons_kpm - 8.0) < 0.01
    assert abs(sum(kpm.mulliken_charges)) < 0.01
    assert kpm.mulliken_charges[0] < 0.0  # oxygen
    assert kpm.mulliken_charges[1] > 0.0 and kpm.mulliken_charges[2] > 0.0
    assert max(
        abs(a - b) for a, b in zip(kpm.mulliken_charges, eht.mulliken_charges)
    ) < 0.01
    assert math.isclose(sum(kpm.orbital_populations), 8.0, abs_tol=0.01)

    with pytest.raises(ValueError):
        sci_form.beta.beta_compute_kpm_mulliken([8, 1, 1], [0.0, 0.0])


CCO_UFF_OPT = [
    -0.9138388263062978, 0.1659622778130684, -0.011561960402451719,
    0.4702358374909511, -0.4712504165865102, -0.024641340010557483,
    1.393391232064697, 0.35426466160339426, 0.6314939225924451,
    -0.8934735945395321, 1.1340471859809178, -0.5554826269254093,
    -1.6415841688179094, -0.5097096909833166, -0.5083681971024401,
    -1.241489019262338, 0.341709735175816, 1.034994779195849,
    0.7917249063721054, -0.6608383839339229, -1.0738937659471182,
    0.4254716809142895, -1.4471741715927897, 0.5032422779428478,
    1.6095619520840005, 1.0929888025233394, 0.004216910656836959,
]


def test_beta_mbh_frequencies_validation_and_spectrum():
    beta = pytest.importorskip("sci_form.beta")
    if not hasattr(beta, "beta_compute_mbh_frequencies"):
        pytest.skip("the beta-mbh feature is not built into this wheel")

    result = beta.beta_compute_mbh_frequencies(
        [6, 6, 8, 1, 1, 1, 1, 1, 1], CCO_UFF_OPT, "CCO"
    )
    assert len(result.frequencies) == 27
    assert result.n_blocks == 0
    assert result.n_flexible == 9
    assert result.n_dof_reduced == result.n_dof_full == 27
    assert result.speedup == 1.0
    assert all(math.isfinite(f) for f in result.frequencies)
    assert result.frequencies == sorted(result.frequencies)
    assert result.frequencies[0] == pytest.approx(-2.54, abs=0.1)
    assert result.frequencies[-1] == pytest.approx(3741.52, abs=0.1)

    benzene = sci_form.embed("c1ccccc1", seed=42)
    ring = beta.beta_compute_mbh_frequencies(
        list(benzene.elements), list(benzene.coords), "c1ccccc1"
    )
    assert ring.n_blocks == 1
    assert ring.n_flexible == 6
    assert ring.n_dof_reduced == 24
    assert ring.n_dof_full == 36
    assert ring.speedup == pytest.approx(1.5)
    assert len(ring.frequencies) == 24

    with pytest.raises(ValueError):
        beta.beta_compute_mbh_frequencies(
            [6, 6, 8, 1, 1, 1, 1, 1, 1], CCO_UFF_OPT, "notasmiles"
        )
    with pytest.raises(ValueError):
        beta.beta_compute_mbh_frequencies(
            [6, 6, 26, 1, 1, 1, 1, 1, 1], CCO_UFF_OPT, "CCO"
        )
    with pytest.raises(ValueError):
        beta.beta_compute_mbh_frequencies(
            [6, 6, 8, 1, 1, 1, 1, 1, 1], CCO_UFF_OPT, "CCO", fd_step=0.0
        )
    with pytest.raises(ValueError):
        beta.beta_compute_mbh_frequencies(
            [6, 6, 8, 1, 1, 1, 1, 1, 1], CCO_UFF_OPT[:-1], "CCO"
        )


def test_beta_solve_eht_randnla_validation_and_exact_parity():
    beta = pytest.importorskip("sci_form.beta")
    if not hasattr(beta, "beta_solve_eht_randnla"):
        pytest.skip("the beta-randnla surface is not built into this wheel")

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    exact = sci_form.solve_eht([8, 1, 1], water)
    result = beta.beta_solve_eht_randnla([8, 1, 1], water)
    assert len(result.orbital_energies) == len(exact.energies) == 6
    assert result.k == 6
    assert result.used_fallback is False
    assert result.residual_error < 1e-10
    assert result.homo_index == exact.homo_index
    assert result.homo_energy == pytest.approx(exact.homo_energy, abs=1e-9)
    assert result.lumo_energy == pytest.approx(exact.lumo_energy, abs=1e-9)
    assert result.gap == pytest.approx(exact.gap, abs=1e-9)
    assert all(math.isfinite(e) for e in result.orbital_energies)

    limited = beta.beta_solve_eht_randnla([8, 1, 1], water, sketch_size=4)
    assert limited.k == 4
    assert limited.used_fallback is True
    assert limited.residual_error > 0.001
    assert limited.gap == pytest.approx(exact.gap, abs=1e-9)

    with pytest.raises(ValueError):
        beta.beta_solve_eht_randnla([8, 1, 1], water, sketch_size=0)
    with pytest.raises(ValueError):
        beta.beta_solve_eht_randnla([8, 1, 1], water, max_error=-1.0)
    with pytest.raises(ValueError):
        beta.beta_solve_eht_randnla([8, 1, 1], water[:-1])
    with pytest.raises(RuntimeError):
        beta.beta_solve_eht_randnla([0, 1, 1], water)


def test_beta_cpm_charges_validation_and_canonical_parity():
    beta = pytest.importorskip("sci_form.beta")
    if not hasattr(beta, "beta_compute_cpm_charges"):
        pytest.skip("the beta-cpm surface is not built into this wheel")

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    canonical = sci_form.compute_cpm_charges([8, 1, 1], water, 4.44)
    result = beta.beta_compute_cpm_charges([8, 1, 1], water, potential=4.44)

    assert result.mu_ev == pytest.approx(4.44)
    assert result.converged is True
    assert result.iterations == 1
    assert result.energy == pytest.approx(result.grand_potential)
    assert len(result.charges) == 3
    assert all(math.isfinite(q) for q in result.charges)
    assert math.isfinite(result.grand_potential)
    assert math.isfinite(result.electrostatic_energy)
    assert max(
        abs(a - b) for a, b in zip(result.charges, canonical.charges)
    ) < 1e-12
    assert result.total_charge == pytest.approx(canonical.total_charge, abs=1e-12)
    assert result.grand_potential == pytest.approx(canonical.grand_potential, abs=1e-12)

    default = beta.beta_compute_cpm_charges([8, 1, 1], water)
    assert default.mu_ev == pytest.approx(4.44)
    higher = beta.beta_compute_cpm_charges(
        [8, 1, 1], water, potential=5.44
    )
    assert higher.total_charge > result.total_charge

    for potential in (float("nan"), float("inf"), float("-inf")):
        with pytest.raises(ValueError):
            beta.beta_compute_cpm_charges([8, 1, 1], water, potential=potential)
    with pytest.raises(ValueError):
        beta.beta_compute_cpm_charges([8, 1, 1], water[:-1])
    with pytest.raises(ValueError):
        beta.beta_compute_cpm_charges([0, 1, 1], water)
    with pytest.raises(ValueError):
        beta.beta_compute_cpm_charges([], [])


def test_alpha_dft_water_pyscf_and_validation():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_compute_dft"):
        pytest.skip("the alpha-dft feature is not built into this wheel")

    # H2O geometry from tests/fixtures/validation/dft_pyscf.json.
    water = [0.0, 0.0, 0.0, 0.757, 0.586, 0.0, -0.757, 0.586, 0.0]
    pbe = alpha.alpha_compute_dft([8, 1, 1], water, "pbe")
    assert pbe.converged is True
    assert pbe.n_basis == 7
    assert pbe.n_electrons == 10
    assert pbe.n_alpha == pbe.n_beta == 5
    assert pbe.unrestricted is False
    assert pbe.method == "Pbe"
    assert pbe.total_energy_hartree == pytest.approx(-75.22541345216948, abs=1e-3)
    assert pbe.energy == pytest.approx(pbe.total_energy_hartree * 27.211386, abs=1e-3)
    assert pbe.gap == pytest.approx(pbe.lumo_energy - pbe.homo_energy, abs=1e-10)
    assert pbe.gap == pytest.approx(10.22988878027763, abs=0.05)
    assert len(pbe.orbital_energies) == len(pbe.orbital_energies_ev) == pbe.n_basis
    assert all(math.isfinite(e) for e in pbe.orbital_energies_ev)
    assert len(pbe.mulliken_charges) == 3
    assert abs(sum(pbe.mulliken_charges)) < 0.01

    svwn = alpha.alpha_compute_dft([8, 1, 1], water, "svwn")
    assert svwn.converged is True
    assert svwn.total_energy_hartree == pytest.approx(-74.73189668031885, abs=1e-3)
    assert abs(svwn.total_energy_hartree - pbe.total_energy_hartree) > 0.1

    try:
        pbe0 = alpha.alpha_compute_dft([8, 1, 1], water, "pbe0")
    except ValueError:
        pbe0 = None
    if pbe0 is not None:
        assert pbe0.converged is True
        assert pbe0.method == "Pbe0"
        assert pbe0.total_energy_hartree < pbe.total_energy_hartree

    with pytest.raises(ValueError):
        alpha.alpha_compute_dft([8, 1, 1], water, "foo")
    with pytest.raises(ValueError):
        alpha.alpha_compute_dft([8, 1, 1], water[:-1], "pbe")
    with pytest.raises(ValueError):
        alpha.alpha_compute_dft([8, 1, 1], water + [1.0], "pbe")
    with pytest.raises(ValueError):
        alpha.alpha_compute_dft([0, 1, 1], water, "pbe")
    with pytest.raises(ValueError):
        alpha.alpha_compute_dft([119, 1, 1], water, "pbe")
    with pytest.raises(ValueError):
        alpha.alpha_compute_dft([], [], "pbe")


def test_alpha_reaxff_gradient_validation_and_parity():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_compute_reaxff_gradient"):
        pytest.skip("the alpha-reaxff feature is not built into this wheel")

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    gradient = alpha.alpha_compute_reaxff_gradient([8, 1, 1], water)
    assert gradient.energy_kcal_mol == pytest.approx(-237.06161998107342, abs=1e-6)
    assert len(gradient.gradient) == 9
    assert all(math.isfinite(g) for g in gradient.gradient)
    assert abs(sum(gradient.gradient)) < 1e-9

    h2 = alpha.alpha_compute_reaxff_gradient([1, 1], [0.0, 0.0, 0.0, 0.74, 0.0, 0.0])
    assert h2.energy_kcal_mol == pytest.approx(-105.81156417665, abs=1e-6)
    assert len(h2.gradient) == 6
    assert abs(sum(h2.gradient)) < 1e-9

    methane = [
        0.0, 0.0, 0.0,
        0.629, 0.629, 0.629,
        -0.629, -0.629, 0.629,
        -0.629, 0.629, -0.629,
        0.629, -0.629, -0.629,
    ]
    ch4 = alpha.alpha_compute_reaxff_gradient([6, 1, 1, 1, 1], methane)
    assert ch4.energy_kcal_mol == pytest.approx(-463.1642148380267, abs=1e-6)
    assert len(ch4.gradient) == 15
    assert abs(sum(ch4.gradient)) < 1e-9

    breakdown = alpha.alpha_compute_reaxff_energy([8, 1, 1], water)
    assert all(
        math.isfinite(value)
        for value in (breakdown.bonded, breakdown.coulomb, breakdown.van_der_waals, breakdown.total)
    )
    assert breakdown.total == pytest.approx(
        breakdown.bonded + breakdown.coulomb + breakdown.van_der_waals, abs=1e-9
    )
    assert breakdown.total == pytest.approx(gradient.energy_kcal_mol, abs=1e-9)
    assert len(breakdown.terms) == 12
    assert sum(breakdown.terms.values()) == pytest.approx(breakdown.total, abs=1e-9)
    assert breakdown.charges[0] == pytest.approx(-0.5251510555964243, abs=1e-9)

    for elements, coords in [
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], water + [1.0]),
        ([26, 1, 1], water),
        ([], []),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_compute_reaxff_gradient(elements, coords)
    with pytest.raises(ValueError):
        alpha.alpha_compute_reaxff_gradient([8, 1, 1], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0])


def test_alpha_reaxff_still_accepts_nitrogen_with_a_warning():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_compute_reaxff_energy"):
        pytest.skip("the alpha-reaxff feature is not built into this wheel")
    ammonia = [0.0, 0.0, 0.1162, 0.0, 0.9397, -0.2711, 0.8138, -0.4699, -0.2711, -0.8138, -0.4699, -0.2711]
    with pytest.warns(UserWarning, match="nitrogen"):
        energy = alpha.alpha_compute_reaxff_energy([7, 1, 1, 1], ammonia)
    with pytest.warns(UserWarning, match="nitrogen"):
        gradient = alpha.alpha_compute_reaxff_gradient([7, 1, 1, 1], ammonia)
    assert energy.model == "simplified-chon"
    assert energy.total == pytest.approx(gradient.energy_kcal_mol, abs=1e-9)
    assert energy.charges[0] < 0.0
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    assert alpha.alpha_compute_reaxff_energy([8, 1, 1], water).model == "reaxff-cho"


def test_alpha_gsm_reaxff_backend_is_available():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_gsm_find_ts"):
        pytest.skip("the alpha-gsm feature is not built into this wheel")
    result = alpha.alpha_gsm_find_ts(
        "[H][H]", [0.0, 0.0, 0.0, 0.74, 0.0, 0.0], [0.0, 0.0, 0.0, 1.2, 0.0, 0.0],
        n_nodes=3, method="reaxff",
    )
    assert result.backend == "reaxff"
    assert result.path_energies[0] == pytest.approx(-105.81156417665, abs=1e-6)


def test_alpha_eem_charges_validation_and_parity():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_compute_eem_charges"):
        pytest.skip("the alpha-reaxff feature is not built into this wheel")

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    result = alpha.alpha_compute_eem_charges([8, 1, 1], water)
    assert result.charges == pytest.approx(
        [-0.6172195134017743, 0.30870172875843593, 0.30851778464333834], abs=1e-10
    )
    assert result.total_charge == pytest.approx(0.0, abs=1e-12)
    assert len(result.charges) == 3
    assert all(math.isfinite(q) for q in result.charges)

    h2 = alpha.alpha_compute_eem_charges([1, 1], [0.0, 0.0, 0.0, 0.74, 0.0, 0.0])
    assert h2.charges == pytest.approx([0.0, 0.0], abs=1e-12)
    assert h2.total_charge == pytest.approx(0.0, abs=1e-12)

    co = alpha.alpha_compute_eem_charges([6, 8], [0.0, 0.0, 0.0, 1.13, 0.0, 0.0])
    assert co.charges[1] < 0.0 < co.charges[0]
    assert co.charges[0] == pytest.approx(-co.charges[1], abs=1e-10)

    for elements, coords in [
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], water + [1.0]),
        ([], []),
        ([0, 1, 1], water),
        ([119, 1, 1], water),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_compute_eem_charges(elements, coords)
    with pytest.raises(ValueError):
        alpha.alpha_compute_eem_charges(
            [8, 1, 1], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]
        )


def test_alpha_mlff_aevs_and_validation():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_compute_aevs"):
        pytest.skip("the alpha-mlff feature is not built into this wheel")

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    aev = alpha.alpha_compute_aevs([8, 1, 1], water)
    assert aev.n_atoms == 3
    assert aev.aev_length == 32
    assert [len(v) for v in aev.aevs] == [32, 32, 32]
    assert all(math.isfinite(x) for v in aev.aevs for x in v)
    assert aev.aevs[0][0] == pytest.approx(1.7425422017858958, abs=1e-10)

    for elements, coords, rc, ac in [
        ([8, 1, 1], water[:-1], 6.0, 3.5),
        ([8, 1, 1], water + [1.0], 6.0, 3.5),
        ([], [], 6.0, 3.5),
        ([8, 1, 1], water, 0.0, 3.5),
        ([8, 1, 1], water, float("nan"), 3.5),
        ([0, 1, 1], water, 6.0, 3.5),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_compute_aevs(elements, coords, rc, ac)

    zero_layer = {
        "layers": [
            {
                "in_features": 32,
                "out_features": 1,
                "weights": [0.0] * 32,
                "bias": [0.0],
                "activation": "Linear",
            }
        ]
    }
    net = {"1": zero_layer, "8": zero_layer}
    config = {"aev_params": {}, "element_nets": net}
    mlff = alpha.alpha_compute_mlff([8, 1, 1], water, config)
    assert mlff.energy == 0.0
    assert mlff.atomic_energies == [0.0, 0.0, 0.0]
    assert len(mlff.forces) == 9
    assert all(value == 0.0 for value in mlff.forces)

    with pytest.raises(RuntimeError):
        alpha.alpha_compute_mlff([8, 1, 1], water, {"aev_params": {}, "element_nets": {"8": zero_layer}})
    bad_layer = {
        "layers": [
            {
                "in_features": 10,
                "out_features": 1,
                "weights": [0.0] * 10,
                "bias": [0.0],
                "activation": "Linear",
            }
        ]
    }
    with pytest.raises(RuntimeError):
        alpha.alpha_compute_mlff(
            [8, 1, 1],
            water,
            {"aev_params": {}, "element_nets": {"1": bad_layer, "8": zero_layer}},
        )
    with pytest.raises(RuntimeError):
        alpha.alpha_compute_mlff(
            [8, 1, 1],
            water,
            {"aev_params": {}, "element_nets": {"1": {"layers": []}, "8": {"layers": []}}},
        )


def test_alpha_obara_saika_boys_eri_schwarz_validation():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_boys_function"):
        pytest.skip("the alpha-obara-saika feature is not built into this wheel")

    assert alpha.alpha_boys_function(0, 0.0) == pytest.approx(1.0, abs=1e-15)
    assert alpha.alpha_boys_function(0, 2.5) == pytest.approx(
        0.5462919717851479, abs=1e-14
    )
    assert alpha.alpha_boys_function(1, 2.5) == pytest.approx(
        0.09284139463224986, abs=1e-14
    )
    assert alpha.alpha_boys_function(2, 0.0) == pytest.approx(0.2, abs=1e-15)

    for n, x in [(0, -1.0), (0, float("nan")), (0, float("inf")), (10001, 1.0)]:
        with pytest.raises(ValueError):
            alpha.alpha_boys_function(n, x)

    eri = alpha.alpha_eri_ssss(
        1.0, [0.0, 0.0, 0.0],
        1.0, [1.0, 0.0, 0.0],
        1.0, [0.0, 1.0, 0.0],
        1.0, [0.0, 2.0, 0.0],
    )
    assert eri == pytest.approx(0.8789112566814015, abs=1e-14)
    self_eri = alpha.alpha_eri_ssss(
        1.0, [0.0, 0.0, 0.0],
        1.0, [1.0, 0.0, 0.0],
        1.0, [0.0, 0.0, 0.0],
        1.0, [1.0, 0.0, 0.0],
    )
    bound = alpha.alpha_schwarz_bound(1.0, [0.0, 0.0, 0.0], 1.0, [1.0, 0.0, 0.0])
    assert bound == pytest.approx(1.2684113053880532, abs=1e-14)
    assert bound * bound == pytest.approx(self_eri, abs=1e-14)

    for args in [
        (0.0, [0.0, 0.0, 0.0], 1.0, [1.0, 0.0, 0.0]),
        (1.0, [float("nan"), 0.0, 0.0], 1.0, [1.0, 0.0, 0.0]),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_eri_ssss(*args, *args)
    for args in [
        (0.0, [0.0, 0.0, 0.0], 1.0, [1.0, 0.0, 0.0]),
        (1.0, [float("nan"), 0.0, 0.0], 1.0, [1.0, 0.0, 0.0]),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_schwarz_bound(*args)


def test_alpha_cga_rotation_and_torsion_validation():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_rotate_dihedral_cga"):
        pytest.skip("the alpha-cga feature is not built into this wheel")

    embedded = sci_form.embed("CCCC", seed=42)
    coords = list(embedded.coords)
    elements = list(embedded.elements)

    def dihedral(values):
        def point(index):
            return values[3 * index : 3 * index + 3]

        def sub(a, b):
            return [a[i] - b[i] for i in range(3)]

        def dot(a, b):
            return sum(a[i] * b[i] for i in range(3))

        def cross(a, b):
            return [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]

        p1, p2, p3, p4 = (point(i) for i in range(4))
        b1, b2, b3 = sub(p2, p1), sub(p3, p2), sub(p4, p3)
        n1, n2 = cross(b1, b2), cross(b2, b3)
        b2_norm = math.sqrt(dot(b2, b2))
        m1 = cross(n1, [x / b2_norm for x in b2])
        return math.atan2(-dot(m1, n2), -dot(n1, n2)) + math.pi

    initial = dihedral(coords)
    subtree = list(range(3, embedded.num_atoms))
    rotated = alpha.alpha_rotate_dihedral_cga(
        coords,
        subtree,
        coords[3:6],
        coords[6:9],
        0.5,
    )
    assert len(rotated) == len(coords)
    assert dihedral(rotated) == pytest.approx(initial - 0.5, abs=1e-10)

    for target in [0.0, 1.0, 3.0]:
        refined = alpha.alpha_refine_torsion_cga(
            elements,
            coords,
            [(0, 1), (1, 2), (2, 3)],
            [0, 1, 2, 3],
            target,
        )
        assert dihedral(refined) == pytest.approx(target, abs=1e-10)

    for args in [
        ([], [], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0),
        (coords, [99], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 1.0),
        (coords, [3], [float("nan"), 0.0, 0.0], [1.0, 0.0, 0.0], 1.0),
        (coords, [3], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], float("nan")),
        (coords, [3], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 1.0),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_rotate_dihedral_cga(*args)

    for args in [
        (elements, coords, [(0, 1), (1, 2), (2, 3)], [0, 1, 2, 99], 1.0),
        (elements, coords, [(0, 1), (1, 2), (2, 3)], [0, 1, 2, 3], float("nan")),
        (elements, coords, [(0, 99)], [0, 1, 2, 3], 1.0),
        (elements, [float("nan")] + coords[1:], [(0, 1), (1, 2), (2, 3)], [0, 1, 2, 3], 1.0),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_refine_torsion_cga(*args)


def test_alpha_gsm_interpolation_plan_and_ts_contract():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_gsm_find_ts"):
        pytest.skip("the alpha-gsm feature is not built into this wheel")

    assert alpha.alpha_gsm_interpolate([0.0, 0.0, 0.0], [2.0, 2.0, 2.0], 0.5) == [1.0, 1.0, 1.0]
    for args in [
        ([0.0, 0.0, 0.0], [1.0, 1.0], 0.5),
        ([], [], 0.5),
        ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], float("nan")),
        ([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], 2.0),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_gsm_interpolate(*args)

    plan = alpha.alpha_gsm_backend_plan("CCCC")
    assert plan
    assert any(capability.backend == "uff" and capability.available for capability in plan)
    evaluations = alpha.alpha_gsm_compare_backends("CCCC", sci_form.embed("CCCC", seed=42).coords, ["uff"])
    assert len(evaluations) == 1
    assert evaluations[0].backend == "uff"
    assert evaluations[0].energy_kcal_mol is not None
    assert math.isfinite(evaluations[0].energy_kcal_mol)

    reactant = list(sci_form.embed("CCCC", seed=42).coords)
    product = list(sci_form.embed("CCCC", seed=3).coords)
    result = alpha.alpha_gsm_find_ts("CCCC", reactant, product, n_nodes=5, method="uff")
    assert result.backend == "uff"
    assert result.n_nodes == 5
    assert len(result.path_energies) == 5
    assert len(result.path_coords) == 5
    assert len(result.ts_coords) == len(reactant)
    assert 0 <= result.ts_node_index < result.n_nodes
    assert result.energy_evaluations > 0
    assert math.isfinite(result.ts_energy)
    assert result.activation_energy == pytest.approx(
        result.ts_energy - result.path_energies[0], abs=1e-9
    )
    assert result.reverse_barrier == pytest.approx(
        result.ts_energy - result.path_energies[-1], abs=1e-9
    )

    mmff = alpha.alpha_gsm_find_ts(
        "CCCC", reactant, product, n_nodes=5, method="mmff94"
    )
    assert mmff.backend == "mmff94"
    assert math.isfinite(mmff.ts_energy)
    assert mmff.activation_energy == pytest.approx(
        mmff.ts_energy - mmff.path_energies[0], abs=1e-9
    )
    assert mmff.reverse_barrier == pytest.approx(
        mmff.ts_energy - mmff.path_energies[-1], abs=1e-9
    )
    with pytest.raises(RuntimeError):
        alpha.alpha_gsm_find_ts("CCCC", reactant, product, n_nodes=5, method="eht")

    h2 = alpha.alpha_gsm_find_ts(
        "[H][H]",
        [0.0, 0.0, 0.0, 0.74, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.20, 0.0, 0.0],
        n_nodes=3,
        method="pm3",
    )
    assert h2.backend == "pm3"
    assert len(h2.path_energies) == 3
    assert math.isfinite(h2.ts_energy)

    xtb = alpha.alpha_gsm_find_ts(
        "[H][H]",
        [0.0, 0.0, 0.0, 0.74, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.20, 0.0, 0.0],
        n_nodes=3,
        method="xtb",
    )
    assert xtb.backend == "xtb"
    assert xtb.ts_energy == pytest.approx(-608.6761839829519, abs=1e-9)
    assert xtb.activation_energy == pytest.approx(7.52788780133983, abs=1e-9)
    assert xtb.reverse_barrier == pytest.approx(-18.702151615450816, abs=1e-9)
    assert xtb.energy_evaluations == 3840
    replay = alpha.alpha_gsm_find_ts(
        "[H][H]",
        [0.0, 0.0, 0.0, 0.74, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.20, 0.0, 0.0],
        n_nodes=3,
        method="xtb",
    )
    assert replay.ts_energy == xtb.ts_energy
    assert replay.path_energies == xtb.path_energies
    assert h2.energy_evaluations > 0

    with pytest.raises(ValueError):
        alpha.alpha_gsm_find_ts("CCCC", reactant, product, n_nodes=2)
    with pytest.raises(ValueError):
        alpha.alpha_gsm_find_ts("notasmiles", reactant, product, n_nodes=5)
    with pytest.raises(ValueError):
        alpha.alpha_gsm_find_ts("CCCC", reactant[:-1], product, n_nodes=5)
    with pytest.raises(ValueError):
        alpha.alpha_gsm_find_ts("CCCC", reactant, product, n_nodes=5, method="foo")


def test_alpha_sdr_embedding_and_validation():
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_sdr_embed"):
        pytest.skip("the alpha-sdr feature is not built into this wheel")

    pairs = [(0, 1, 1.5), (0, 2, 1.5), (1, 2, 1.5)]
    result = alpha.alpha_sdr_embed(pairs, 3)
    assert result.num_atoms == 3
    assert len(result.coords) == 9
    assert all(math.isfinite(value) for value in result.coords)
    for i, j, target in pairs:
        dx = result.coords[3 * i] - result.coords[3 * j]
        dy = result.coords[3 * i + 1] - result.coords[3 * j + 1]
        dz = result.coords[3 * i + 2] - result.coords[3 * j + 2]
        assert math.sqrt(dx * dx + dy * dy + dz * dz) == pytest.approx(target, abs=1e-10)
    assert result.convergence.converged is True
    assert result.convergence.iterations >= 1
    assert result.convergence.final_residual < 1e-8
    assert result.max_distance_error < 1e-10
    assert result.retries_avoided == 0

    for args, kwargs in [
        (([], 0), {}),
        (([], 3), {}),
        (([(0, 3, 1.0)], 3), {}),
        (([(1, 1, 1.0)], 3), {}),
        (([(0, 1, 0.0)], 3), {}),
        (([(0, 1, float("nan"))], 3), {}),
        (([(0, 1, 1.0)], 2), {"max_iterations": 0}),
        (([(0, 1, 1.0)], 2), {"tolerance": 0.0}),
    ]:
        with pytest.raises(ValueError):
            alpha.alpha_sdr_embed(*args, **kwargs)


def test_malformed_smiles_are_errors():
    for smiles in ["CC)CCO", "C#", "C1C1", "Sn", "C..C"]:
        with pytest.raises(ValueError):
            sci_form.parse(smiles)


def test_compute_uv_vis_spectrum_limits_and_values():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    # The first EHT excitation of water is at 14.55 eV, above the default window.
    result = sci_form.compute_uv_vis_spectrum([8, 1, 1], water, e_max=20.0)
    assert len(result.energies_ev) == len(result.intensities) == 600
    assert result.energies_ev[0] == pytest.approx(0.5)
    assert result.energies_ev[-1] == pytest.approx(20.0)
    assert result.sigma == pytest.approx(0.25)
    assert result.peaks
    assert len(result.peaks) <= 24
    assert all(math.isfinite(value) for value in result.energies_ev + result.intensities)
    assert max(result.intensities) == pytest.approx(0.4748685328804671, abs=1e-9)
    assert all(0.0 <= peak.from_mo < peak.to_mo for peak in result.peaks)
    assert all(peak.energy_ev > 0.0 and peak.wavelength_nm > 0.0 for peak in result.peaks)

    for kwargs in [
        {"sigma": 0.0},
        {"sigma": -0.25},
        {"sigma": float("nan")},
        {"n_points": 0},
        {"n_points": 1},
        {"e_min": 2.0, "e_max": 1.0},
        {"e_min": float("nan")},
        {"e_max": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_uv_vis_spectrum([8, 1, 1], water, **kwargs)
    for elements, coords in [
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], water + [1.0]),
        ([], []),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_uv_vis_spectrum(elements, coords)
    with pytest.raises(RuntimeError):
        sci_form.compute_uv_vis_spectrum([0, 1, 1], water)


def test_compute_stda_uvvis_limits_and_values():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    # Water has no EHT excitation inside the default 8 eV window.
    assert sci_form.compute_stda_uvvis([8, 1, 1], water).excitations == []
    spectrum = sci_form.compute_stda_uvvis([8, 1, 1], water, e_max=20.0)
    assert len(spectrum.energies_ev) == 500
    assert len(spectrum.wavelengths_nm) == 500
    assert len(spectrum.absorptivity) == 500
    assert len(spectrum.excitations) == 3
    assert spectrum.sigma == pytest.approx(0.3)
    assert spectrum.broadening == "Gaussian"
    assert all(
        math.isfinite(value)
        for value in spectrum.energies_ev + spectrum.wavelengths_nm + spectrum.absorptivity
    )
    assert max(spectrum.absorptivity) == pytest.approx(11357.613944813142, abs=1e-9)
    assert all(0.0 < ex.energy_ev <= 20.0 + 2.0 * spectrum.sigma for ex in spectrum.excitations)
    assert all(ex.from_mo < ex.to_mo for ex in spectrum.excitations)
    assert all(ex.transition_dipole >= 0.0 for ex in spectrum.excitations)

    lorentz = sci_form.compute_stda_uvvis([8, 1, 1], water, e_max=20.0, broadening="lorentzian")
    assert lorentz.broadening == "Lorentzian"
    assert lorentz.absorptivity != spectrum.absorptivity

    for kwargs in [
        {"sigma": 0.0},
        {"sigma": -0.3},
        {"sigma": float("nan")},
        {"n_points": 0},
        {"n_points": 1},
        {"e_min": 2.0, "e_max": 1.0},
        {"e_min": float("nan")},
        {"e_max": float("nan")},
        {"broadening": "foo"},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_stda_uvvis([8, 1, 1], water, **kwargs)
    for elements, coords in [
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], water + [1.0]),
        ([], []),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_stda_uvvis(elements, coords)
    with pytest.raises(RuntimeError):
        sci_form.compute_stda_uvvis([0, 1, 1], water)


def test_compute_fluorescence_limits_and_values():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    with pytest.raises(RuntimeError, match="below 8.500 eV"):
        sci_form.compute_fluorescence([8, 1, 1], water)
    spectrum = sci_form.compute_fluorescence([8, 1, 1], water, e_max=20.0)
    assert len(spectrum.energies_ev) == 400
    assert len(spectrum.wavelengths_nm) == 400
    assert len(spectrum.intensity) == 400
    assert spectrum.absorption_energy_ev == pytest.approx(15.21335452140932, abs=1e-9)
    assert spectrum.emission_energy_ev == pytest.approx(15.21335452140932, abs=1e-9)
    assert spectrum.emission_wavelength_nm == pytest.approx(81.49694942395548, abs=1e-9)
    assert spectrum.radiative_rate_hz == pytest.approx(1662778788.9119468, abs=1e-3)
    assert spectrum.radiative_lifetime_ns == pytest.approx(0.6014029085939678, abs=1e-9)
    assert spectrum.kasha is False
    assert len(spectrum.notes) >= 5
    assert max(spectrum.intensity) == pytest.approx(1.0, abs=1e-12)
    assert all(math.isfinite(value) for value in spectrum.energies_ev + spectrum.intensity)

    shifted = sci_form.compute_fluorescence([8, 1, 1], water, e_max=20.0, stokes_ev=0.5)
    assert shifted.emission_energy_ev == pytest.approx(
        spectrum.emission_energy_ev - 0.5, abs=1e-12
    )
    assert shifted.emission_wavelength_nm > spectrum.emission_wavelength_nm

    for kwargs in [
        {"sigma": 0.0},
        {"sigma": -0.25},
        {"sigma": float("nan")},
        {"n_points": 0},
        {"n_points": 1},
        {"e_min": 2.0, "e_max": 1.0},
        {"e_min": float("nan")},
        {"stokes_ev": float("nan")},
        {"stokes_ev": -1.0},
        {"refractive_index": float("nan")},
        {"refractive_index": 0.5},
        {"dark_threshold": float("nan")},
        {"dark_threshold": -1.0},
        {"broadening": "foo"},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_fluorescence([8, 1, 1], water, **kwargs)
    for elements, coords in [
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], water + [1.0]),
        ([], []),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_fluorescence(elements, coords)
    with pytest.raises(RuntimeError):
        sci_form.compute_fluorescence([0, 1, 1], water)


def test_vibrational_analysis_and_ir_spectrum_limits():
    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    analysis = sci_form.compute_vibrational_analysis([8, 1, 1], water, method="eht")
    assert analysis.n_atoms == 3
    assert len(analysis.modes) == 9
    assert analysis.n_real_modes == 3
    assert analysis.method == "EHT"
    assert analysis.zpve_ev == pytest.approx(0.527535537277996, abs=1e-6)
    # Bend and both stretches are real; translations and rotations are at zero.
    frequencies = sorted(mode.frequency_cm1 for mode in analysis.modes)
    assert frequencies[-3:] == pytest.approx([1304.479536, 3581.439731, 3623.802909], abs=1e-2)
    assert all(abs(value) < 1.0 for value in frequencies[:-3])
    for kwargs in [
        {"step_size": 0.0},
        {"step_size": -0.005},
        {"step_size": float("nan")},
        {"method": "foo"},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_vibrational_analysis([8, 1, 1], water, **kwargs)
    with pytest.raises(ValueError):
        sci_form.compute_vibrational_analysis([8], [0.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_vibrational_analysis(
            [8, 1, 1], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]
        )

    uff = sci_form.compute_vibrational_analysis(
        [8, 1, 1], water, method="uff", smiles="O"
    )
    assert uff.method == "UFF"
    assert uff.n_atoms == 3
    assert uff.n_real_modes == 3
    assert uff.elements == [8, 1, 1]
    assert uff.n_imaginary_modes == 0
    real = [mode for mode in uff.modes if mode.is_real]
    assert [mode.frequency_cm1 for mode in real] == pytest.approx(
        [1757.4598999427346, 3706.0462968790475, 3759.6865897106463], abs=1e-9
    )
    assert [mode.ir_intensity for mode in real] == pytest.approx(
        [53.54736588595092, 38.67119987475052, 60.185558680804775], abs=1e-9
    )
    for elements, coords, smiles in [
        ([6, 6, 6], water, "O"),
        ([8, 1, 1], water, "not_a_smiles"),
        ([8, 1], water[:6], "O"),
        ([8, 1, 1], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0], "O"),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_vibrational_analysis(
                elements, coords, method="uff", smiles=smiles
            )
    with pytest.raises(ValueError):
        sci_form.compute_vibrational_analysis(
            [8, 1, 1], water, method="uff", smiles="O", step_size=0.0
        )

    spectrum = sci_form.compute_ir_spectrum([8, 1, 1], water)
    assert len(spectrum.wavenumbers) == 1000
    assert spectrum.wavenumbers[0] == pytest.approx(400.0)
    assert spectrum.wavenumbers[-1] == pytest.approx(4000.0)
    assert spectrum.gamma == pytest.approx(15.0)
    assert len(spectrum.peaks) == 3
    assert max(spectrum.intensities) == pytest.approx(8.328845830911437, rel=1e-6)
    assert all(
        math.isfinite(value)
        for value in spectrum.wavenumbers + spectrum.intensities
    )
    assert spectrum.peaks[0].frequency_cm1 == pytest.approx(1304.4795355214978, abs=1e-3)
    assert spectrum.peaks[0].ir_intensity == pytest.approx(392.4758873972047, abs=1e-3)

    for kwargs in [
        {"gamma": 0.0},
        {"gamma": -1.0},
        {"gamma": float("nan")},
        {"n_points": 0},
        {"n_points": 1},
        {"wn_min": 4000.0, "wn_max": 400.0},
        {"wn_min": float("nan")},
        {"method": "foo"},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_ir_spectrum([8, 1, 1], water, **kwargs)
    with pytest.raises(ValueError):
        sci_form.compute_ir_spectrum([8], [0.0, 0.0, 0.0])
    with pytest.raises(ValueError):
        sci_form.compute_ir_spectrum(
            [8, 1, 1], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]
        )


def test_assign_peaks_validation_and_matches():
    result = sci_form.assign_peaks([1640.0, 3000.0, 3600.0], [12.0, 20.0, 25.0], [8, 1, 1])
    assert result.functional_groups == ["H-O-H bend", "O-H (free)"]
    assert len(result.assignments) == 3
    assert result.assignments[0].frequency == 1640.0
    assert result.assignments[0].intensity == 12.0
    assert result.assignments[0].confidence == pytest.approx(0.6753246753246753)
    assert result.assignments[0].assignments[0].group == "H-O-H bend"
    assert result.assignments[1].assignments == []

    for args in [
        ([], [], [8, 1, 1]),
        ([1640.0, 3000.0], [12.0], [8, 1, 1]),
        ([float("nan")], [1.0], [8, 1, 1]),
        ([1640.0], [1.0], []),
    ]:
        with pytest.raises(ValueError):
            sci_form.assign_peaks(*args)
    for modes in [
        [[[0.0, 0.0, 0.0]]],
        [[[0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]],
        [[[float("nan"), 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]],
    ]:
        with pytest.raises(ValueError):
            sci_form.assign_peaks([1640.0], [1.0], [8, 1, 1], modes)


def test_esp_grid_metadata_values_and_buffer_contract():
    from array import array

    water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0]
    grid = sci_form.compute_esp_grid([8, 1, 1], water, spacing=0.5, padding=2.0)
    assert grid.dims == (12, 11, 9)
    assert grid.origin == pytest.approx((-2.239987, -2.0, -2.0))
    assert grid.spacing == 0.5
    assert len(grid.values) == 12 * 11 * 9
    assert all(math.isfinite(value) for value in grid.values)
    assert grid.values[0] == pytest.approx(-0.01732937014880641, abs=1e-12)
    assert min(grid.values) == pytest.approx(-1.4954640777633044, abs=1e-12)
    assert max(grid.values) == pytest.approx(2.0254684020148606, abs=1e-12)

    default = sci_form.compute_esp_grid([8, 1, 1], water)
    assert default.dims == (16, 15, 13)
    assert default.origin == pytest.approx((-3.239987, -3.0, -3.0))
    assert len(default.values) == 16 * 15 * 13

    buffer = array("d", [0.0]) * len(grid.values)
    written = sci_form.compute_esp_grid_into([8, 1, 1], water, buffer, 0.5, 2.0)
    assert written == len(grid.values)
    assert list(buffer) == grid.values

    for kwargs in [
        {"spacing": 0.0},
        {"spacing": -1.0},
        {"spacing": float("nan")},
        {"spacing": 1.0e-9},
        {"padding": -1.0},
        {"padding": float("nan")},
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_esp_grid([8, 1, 1], water, **kwargs)
    for elements, coords in [
        ([8, 1, 1], water[:-1]),
        ([8, 1, 1], water + [1.0]),
        ([], []),
        ([0, 1, 1], water),
        ([8, 1, 1], [0.0, 0.0, 0.0, float("nan"), 0.0, 0.0, -0.24, 0.93, 0.0]),
    ]:
        with pytest.raises(ValueError):
            sci_form.compute_esp_grid(elements, coords)
    with pytest.raises(ValueError):
        sci_form.compute_esp_grid_into(
            [8, 1, 1], water, array("d", [0.0]) * (len(grid.values) - 1), 0.5, 2.0
        )


def test_optimize_framework():
    coords = list(sci_form.embed("CCO", 42).coords)
    result = sci_form.optimize_framework("CCO", coords, max_iter=3)
    assert result.energy == pytest.approx(0.13283561584490322, rel=1e-8)
    assert result.n_iterations == 3
    assert result.converged is False
    assert len(result.positions) == len(coords) // 3
    assert len(result.forces) == len(result.positions)
    assert all(finite(value) for value in result.energy_history)

    for kwargs in (
        {"max_iter": 0},
        {"max_iter": -1},
        {"max_iter": 1.5},
        {"force_tol": 0.0},
        {"energy_tol": float("nan")},
        {"max_step": -1.0},
        {"fixed_atoms": [-1]},
        {"fixed_atoms": [99]},
        {"method": "nope"},
    ):
        with pytest.raises(ValueError):
            sci_form.optimize_framework("CCO", coords, **kwargs)

    with pytest.raises(ValueError):
        sci_form.optimize_framework("CCO", coords[:-1], max_iter=2)
    bad_coords = coords[:]
    bad_coords[0] = float("nan")
    with pytest.raises(ValueError):
        sci_form.optimize_framework("CCO", bad_coords, max_iter=2)


# ─── Reactions and transport ─────────────────────────────────────────────────


def test_smirks_roundtrip():
    transform = sci_form.parse_smirks(
        "[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]"
    )
    assert transform.atom_map == {1: 1, 2: 2}
    assert transform.bond_changes == []

    result = sci_form.apply_smirks(
        "[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]", "CC(=O)O"
    )
    assert result.success is True
    assert result.products == ["CC([O-])=O"]
    assert result.atom_mapping == {1: 1, 2: 3}
    assert result.n_transforms == 1
    assert result.is_ok() is True

    chlorination = sci_form.apply_smirks(
        "[c:1][H:2]>>[c:1][Cl:2]", "c1ccccc1"
    )
    assert chlorination.products == ["Clc1ccccc1"]
    assert chlorination.atom_mapping == {1: 0, 2: 6}

    reduction = sci_form.apply_smirks("[C:1]=[O:2]>>[C:1][OH:2]", "CC=O")
    assert reduction.products == ["CCO"]

    oxidation = sci_form.parse_smirks(
        "[C:1][C:2]([OH:3])[H:4]>>[C:1][C:2](=[O:3])"
    )
    change = next(
        change
        for change in oxidation.bond_changes
        if change.atom1_map == 2 and change.atom2_map == 3
    )
    assert change.old_order == "SINGLE"
    assert change.new_order == "DOUBLE"
    assert all(change.atom2_map != 0 for change in oxidation.bond_changes)

    multi = sci_form.apply_smirks(
        "[C:1](=[O:2])[OH:3].[C:4][OH:5]>>[C:1](=[O:2])[O:5][C:4]",
        "CC(=O)O.CO",
    )
    assert multi.success is True
    assert multi.products == ["COC(C)=O"]

    no_match = sci_form.apply_smirks("[N:1]>>[N:1]", "CCO")
    assert no_match.success is False
    assert no_match.products == []

    for bad_smiles in ("", "  "):
        with pytest.raises(ValueError):
            sci_form.apply_smirks("[C:1]>>[C:1]", bad_smiles)
    with pytest.raises(ValueError):
        sci_form.parse_smirks("")
    with pytest.raises(ValueError):
        sci_form.parse_smirks("CC>>CC")
    with pytest.raises(ValueError):
        sci_form.apply_smirks("[C:1]>>[C:1]", "CCO.O")


def test_transport():
    results = [sci_form.embed("CCO", seed=42), sci_form.embed("C", seed=42)]
    batch = sci_form.pack_conformers(results)
    assert batch.column_names == ["success", "num_atoms", "time_ms", "coords", "elements"]
    assert batch.num_rows == 2
    assert batch.num_columns == 5
    assert batch.int_data["num_atoms"] == [9, 5]
    assert batch.int_data["success"] == [1, 1]
    assert len(batch.float_data["coords"]) == 3 * (9 + 5)
    assert len(batch.uint8_data["elements"]) == 14
    assert batch.byte_size == (
        2 * 8 + 3 * (9 + 5) * 8 + 2 * 4 + 2 * 4 + (9 + 5)
    )

    failed = sci_form.embed_batch(["CCO", "not_a_smiles"])
    failed_batch = sci_form.pack_conformers(failed)
    assert failed_batch.num_rows == 2
    assert failed_batch.int_data["success"] == [1, 0]
    assert failed_batch.int_data["num_atoms"] == [9, 0]
    assert len(failed_batch.float_data["coords"]) == 27
    assert len(failed_batch.uint8_data["elements"]) == 9

    empty = sci_form.pack_conformers([])
    assert empty.num_rows == 0
    assert empty.column_names == ["success", "num_atoms", "time_ms", "coords", "elements"]
    assert empty.float_data == {"coords": [], "time_ms": []}

    assert "coords" in batch.column_names
    tasks = sci_form.split_worker_tasks(["CCO", "CCC"], 4, 42)
    assert len(tasks) >= 1
    assert sci_form.split_worker_tasks([], 4, 42) == []
    for n_workers in (0, -1):
        with pytest.raises(ValueError):
            sci_form.split_worker_tasks(["CCO"], n_workers, 42)
    for n_items, max_workers in ((-1, 8), (100, -1)):
        with pytest.raises(ValueError):
            sci_form.estimate_workers(n_items, max_workers)
    assert sci_form.estimate_workers(100) >= 1
    escaped = sci_form.split_worker_tasks(['C"C'], 2, 42)
    assert json.loads(escaped[0]["smiles"]) == ['C"C']


# ─── Dynamics and planning ───────────────────────────────────────────────────


def test_md_trajectory():
    trajectory = sci_form.md_trajectory("CCO", CCO, 10, 1.0, 42)
    # The trajectory stores the initial frame plus one frame per step.
    assert len(trajectory.frames) == 11
    # Flat coordinate buffer: 3 floats per atom (9 atoms).
    assert len(trajectory.frames[0].coords) == 27


def test_search_conformers():
    result = sci_form.search_conformers("CCO", 3, 42, 0.5)
    assert result.generated >= 1


def test_simplified_neb_path():
    path = sci_form.simplified_neb_path("CCO", CCO, CCO, 5)
    assert len(path.images) == 5
    assert [image.index for image in path.images] == [0, 1, 2, 3, 4]
    assert all(math.isfinite(image.potential_energy_kcal_mol) for image in path.images)
    assert len(path.notes) == 2

    for n_images, n_iter in [(0, 1), (1, 1), (-1, 1), (1001, 1), (5, 0), (5, -1)]:
        with pytest.raises(ValueError):
            sci_form.compute_simplified_neb_path(
                "CCO", CCO, CCO, n_images=n_images, n_iter=n_iter
            )
    with pytest.raises(ValueError):
        sci_form.compute_simplified_neb_path("", CCO, CCO, 5)
    with pytest.raises(ValueError):
        sci_form.compute_simplified_neb_path("CCO", CCO[:-1], CCO, 5)
    with pytest.raises(ValueError):
        sci_form.compute_simplified_neb_path(
            "CCO", [float("nan")] + CCO[1:], CCO, 5
        )


def test_system_capabilities_and_plan():
    capabilities = sci_form.system_capabilities(E)
    assert capabilities.embed.available
    assert capabilities.uff.unsupported_elements == []
    plan = sci_form.system_method_plan(E)
    assert plan.geometry.recommended is not None

    empty = sci_form.system_capabilities([])
    for capability in (
        empty.embed,
        empty.uff,
        empty.eht,
        empty.population,
        empty.orbital_grid,
    ):
        assert capability.available is False
    empty_plan = sci_form.system_method_plan([])
    assert empty_plan.geometry.recommended is None
    assert empty_plan.force_field_energy.recommended is None
    assert empty_plan.orbitals.recommended is None

    invalid = sci_form.system_capabilities([0])
    assert invalid.embed.available is False
    assert invalid.uff.available is False
    assert invalid.eht.available is False
    assert invalid.uff.unsupported_elements == [0]
    assert invalid.eht.unsupported_elements == [0]


def test_compare_methods():
    result = sci_form.compare_methods("CCO", E, C)
    assert len(result.comparisons) >= 2

    methane = sci_form.embed("C", 42)
    comparison = sci_form.compare_methods(
        "C", list(methane.elements), list(methane.coords), True
    )
    rows = {row.method: row for row in comparison.comparisons}
    assert rows["uff"].status == "success"
    assert rows["uff"].energy_kcal_mol == pytest.approx(0.5300345157442865, abs=1e-12)
    assert rows["eht"].status == "success"
    assert rows["eht"].gap == pytest.approx(18.660708237493097, abs=1e-12)
    assert comparison.plan.geometry.recommended == "embed"

    for elements, coords in [([], []), ([6, 1, 1, 1, 1], [float("nan")] * 15)]:
        with pytest.raises(ValueError):
            sci_form.compare_methods("C", elements, coords, True)


# ─── Submodules ──────────────────────────────────────────────────────────────


def test_potentials_submodule():
    assert finite(sci_form.potentials.muller_brown_2d(0.0, 0.0))
    assert finite(sci_form.potentials.double_well_1d(0.0))


def test_alpha_and_beta_submodules_are_attributes():
    # Regression: the submodules used to be registered under the invalid
    # identifier "sci_form.alpha" / "sci_form.beta", which made
    # `sci_form.alpha` unreachable as an attribute.
    assert hasattr(sci_form, "alpha")
    assert hasattr(sci_form, "beta")
    assert hasattr(sci_form, "potentials")


def test_alpha_submodule_import():
    # The `alpha` tier is feature-gated: a wheel built without the
    # `alpha-*` features ships the (empty) submodule but not its functions.
    alpha = pytest.importorskip("sci_form.alpha")
    if not hasattr(alpha, "alpha_boys_function"):
        pytest.skip("the alpha tier is not built into this wheel")

    assert finite(alpha.alpha_boys_function(0, 2.0))


def test_beta_submodule_import():
    # The `beta` tier is feature-gated in the same way.
    beta = pytest.importorskip("sci_form.beta")
    if not hasattr(beta, "kpm_dos"):
        pytest.skip("the beta tier is not built into this wheel")

    assert len(beta.kpm_dos(E, C).energies) > 0
