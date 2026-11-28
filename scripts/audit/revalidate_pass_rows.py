#!/usr/bin/env python3
"""Run one named check for every PASS row in the LIB and CLI audits.

The report is written to docs/audit/pass-revalidation.md. The script exits
non-zero if any row fails, so it can be used as a release gate.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "docs" / "audit"
LIB_AUDIT = AUDIT / "library-audit.md"
CLI_AUDIT = AUDIT / "functional-audit.md"
CATALOG = ROOT / "crates" / "cli" / "src" / "catalog.tsv"
CLI_BIN = ROOT / "target" / "numeric" / "sci-form"
REPORT = AUDIT / "pass-revalidation.md"

CORE_FEATURES = "alpha-redox-pka alpha-dft-hybrid alpha-mp2 experimental-eeq experimental-d4"


def run(command: list[str] | str, *, env: dict[str, str] | None = None, timeout: int = 900):
    merged = os.environ.copy()
    if env:
        merged.update(env)
    result = subprocess.run(
        command,
        cwd=ROOT,
        shell=isinstance(command, str),
        executable="/bin/bash" if isinstance(command, str) else None,
        capture_output=True,
        text=True,
        timeout=timeout,
        env=merged,
    )
    output = (result.stdout or "") + (result.stderr or "")
    return result.returncode, output.strip()


def one_line(text: str, limit: int = 180) -> str:
    line = next((line.strip() for line in text.splitlines() if line.strip()), "")
    line = line.replace("|", "\\|")
    return line[:limit] + ("…" if len(line) > limit else "")


def pytest_check(name: str) -> tuple[bool, str]:
    code, output = run(
        [sys.executable, "-m", "pytest", "tests/integration/test_python_integration.py", "-q", "-k", name]
    )
    return code == 0 and "failed" not in output.lower().split("passed")[-1][:20], one_line(output)


def node_check(name: str) -> tuple[bool, str]:
    code, output = run(
        ["node", "tests/integration/test_wasm_integration.js"],
        env={"SCI_FORM_TEST_FILTER": name},
    )
    return code == 0 and "0 failed" in output and "[PASS]" in output, one_line(output)


def rust_check(name: str) -> tuple[bool, str]:
    code, output = run(
        [
            "cargo",
            "test",
            "--profile",
            "numeric",
            "-p",
            "sci-form",
            "--features",
            CORE_FEATURES,
            "--lib",
            name,
        ]
    )
    return code == 0 and "1 passed" in output, one_line(output)


def lib_rows() -> list[tuple[str, str, str, bool, str]]:
    return [
        (
            "LIB-083",
            "compute_dos_chart (Python)",
            "pytest -k test_chart_builders_validate_and_report_series",
            *pytest_check("test_chart_builders_validate_and_report_series"),
        ),
        (
            "LIB-083",
            "compute_dos_chart (WASM)",
            "node with SCI_FORM_TEST_FILTER='Chart builders validate inputs and return real series'",
            *node_check("Chart builders validate inputs and return real series"),
        ),
        (
            "LIB-097",
            "compute_eht_gradient (Python)",
            "pytest -k test_eht_gradient",
            *pytest_check("test_eht_gradient"),
        ),
        (
            "LIB-097",
            "compute_eht_gradient (WASM)",
            "node with SCI_FORM_TEST_FILTER='EHT gradient agrees with the Python surface and is translation invariant'",
            *node_check("EHT gradient agrees with the Python surface and is translation invariant"),
        ),
        (
            "LIB-110",
            "compute_esp_with_config (Rust)",
            "cargo test --lib test_compute_esp_with_config_applies_min_distance_and_validates",
            *rust_check("test_compute_esp_with_config_applies_min_distance_and_validates"),
        ),
        (
            "LIB-111",
            "compute_gb_solvation (Python)",
            "pytest -k gb_solvation",
            *pytest_check("gb_solvation"),
        ),
        (
            "LIB-111",
            "compute_gb_solvation (WASM)",
            "node with SCI_FORM_TEST_FILTER='GB solvation'",
            *node_check("GB solvation"),
        ),
        (
            "LIB-171",
            "parse_smiles / eht_volumetric_grid_info (WASM)",
            "node with SCI_FORM_TEST_FILTER='SMILES parsing and volumetric grid extents report stable payloads'",
            *node_check("SMILES parsing and volumetric grid extents report stable payloads"),
        ),
        (
            "LIB-171",
            "compute_neb_path_with_method / neb single point (WASM)",
            "node with SCI_FORM_TEST_FILTER='NEB single-point energy and gradient validate input'",
            *node_check("NEB single-point energy and gradient validate input"),
        ),
        (
            "LIB-171",
            "compute_neb_path_with_method (WASM)",
            "node with SCI_FORM_TEST_FILTER='Configurable NEB validates image and iteration counts'",
            *node_check("Configurable NEB validates image and iteration counts"),
        ),
        (
            "LIB-176",
            "compute_pm3 (Rust)",
            "cargo test --lib test_compute_pm3_single_point",
            *rust_check("test_compute_pm3_single_point"),
        ),
        (
            "LIB-177",
            "compute_xtb (Rust)",
            "cargo test --lib test_compute_xtb_matches_gfn2",
            *rust_check("test_compute_xtb_matches_gfn2"),
        ),
        (
            "LIB-178",
            "compute_gfn1 (Rust)",
            "cargo test --lib test_compute_gfn1_single_point",
            *rust_check("test_compute_gfn1_single_point"),
        ),
        (
            "LIB-179",
            "compute_gfn2 (Rust)",
            "cargo test --lib test_compute_gfn2_single_point",
            *rust_check("test_compute_gfn2_single_point"),
        ),
    ]



def _close(value, expected, tol=1e-6):
    assert abs(float(value) - expected) <= tol, f"{value} != {expected}"


def _check_embed(value):
    assert value["num_atoms"] == 9, value["num_atoms"]
    assert len(value["coords"]) == 27, len(value["coords"])
    assert value["elements"][:3] == [6, 6, 8], value["elements"][:3]


def _check_sssr(value):
    assert len(value["rings"]) == 2, len(value["rings"])
    assert sorted(int(ring["size"]) for ring in value["rings"]) == [6, 6]
    assert value["atom_ring_count"][3] == 2


def _check_stereo(value):
    assert value["n_stereocenters"] == 1
    assert value["n_double_bonds"] == 0
    assert value["stereocenters"][0]["configuration"] is None


def _check_charges(value):
    assert value["iterations"] == 12
    assert value["converged"] is False
    assert len(value["charges"]) == 9
    _close(value["total_charge"], 0.0, 1e-12)


def _check_ecfp(value):
    assert value["n_bits"] == 2048
    assert value["radius"] == 2
    assert value["on_bits"] and value["raw_features"]


def _check_ecfp_batch(value):
    assert len(value) == 2
    for record in value:
        assert record["n_bits"] == 2048 and record["radius"] == 2
        assert record["on_bits"] == sorted(set(record["on_bits"]))
        assert record["raw_features"]


def _check_rmsd(value):
    _close(value["rmsd"], 0.0, 1e-6)
    assert len(value["rotation"]) == 3 and all(len(row) == 3 for row in value["rotation"])


def _check_eht(value):
    assert value["n_electrons"] == 8
    _close(value["homo_energy"], -14.800000000000024)
    _close(value["lumo_energy"], -8.43736333327947)
    _close(value["gap"], 6.3626366667205545)


def _check_pm3(value):
    _close(value["total_energy"], -324.8987548272898, 1e-9)
    _close(value["heat_of_formation"], -53.234594942110505, 1e-9)
    _close(value["gap"], 16.410434936900526, 1e-9)
    assert value["scf_iterations"] == 11 and value["converged"]


def _check_xtb(value):
    _close(value["total_energy"], -137.97181114461645, 1e-9)
    _close(value["gap"], 14.629711256177073, 1e-9)
    assert value["converged"]


def _check_gfn1(value):
    _close(value["total_energy"], -156.97270581210833, 1e-9)
    _close(value["gap"], 9.327144586131357, 1e-9)
    assert value["converged"]


def _check_gfn2(value):
    _close(value["total_energy"], -137.97181114461645, 1e-9)
    _close(value["gap"], 14.629711256177073, 1e-9)
    assert value["converged"]


def _check_uhf(value):
    _close(value["total_energy"], -39.06969115534437, 1e-9)
    _close(value["gap_ev"], 18.89786868022439, 1e-9)
    _close(value["s2_expectation"], 0.7586289855325434, 1e-9)
    assert value["scf_iterations"] == 33 and value["converged"]


def _check_xtb_gradient(value):
    _close(value["energy"], -137.97181114461645, 1e-9)
    assert len(value["gradients"]) == 3
    for axis in range(3):
        assert abs(sum(vector[axis] for vector in value["gradients"])) < 1e-6


def _check_uff_breakdown(value):
    terms = {name: float(amount) for name, amount in value}
    _close(terms["bond"], 0.5979784639429583)
    _close(terms["angle"], 5.446583632606365)
    _close(terms["torsion"], 0.021754201971758553)
    _close(terms["vdw"], 0.926732134382798)
    _close(sum(terms.values()), 6.993048432903878)


def _check_mmff94_breakdown(value):
    terms = {name: float(amount) for name, amount in value}
    _close(terms["bond"], 1.3913486280932996)
    _close(terms["angle"], 3.1273972497932854)
    _close(terms["stretch_bend"], -0.7329293668360718)
    _close(terms["torsion"], -2.21633624454027)
    _close(terms["vdw"], 0.7559088091148465)
    _close(sum(terms.values()), 2.3253890756250906)


def _check_diagnostics(value):
    assert value["is_steady_state"] is False
    _close(value["mass_conservation_error"], 2.220446049250313e-16, 1e-18)
    _close(value["max_population"], 0.9800069400037741, 1e-15)
    _close(value["max_rate_of_change"], 7.94623340044654e-6, 1e-15)
    _close(value["total_population"], 1.0000000000000002, 1e-15)


def _check_network(value):
    assert value["n_steps"] == 5 and value["n_steps_requested"] == 5
    assert value["n_rates"] == 1
    _close(value["final_time_s"], 0.001, 1e-12)
    _close(sum(value["final_populations"]), 1.0, 1e-12)


def _check_space_groups(value):
    assert len(value) == 230
    assert value[0] == [1, "P 1"] and value[-1] == [230, "I a -3 d"]


def _check_trajectory(value):
    ids = [series["series_id"] for series in value["series"]]
    assert ids == ["path_energy", "path_distance"], ids
    assert all(len(series["x"]) == 5 for series in value["series"])
    _close(value["series"][0]["y"][0], 6.993048432903878)


def _check_reaction_coordinate(value):
    ids = [series["series_id"] for series in value["series"]]
    assert ids == ["reaction_coordinate"], ids
    series = value["series"][0]
    assert len(series["x"]) == 5
    _close(series["x"][0], 0.0)
    _close(series["x"][-1], 0.4)
    _close(series["y"][0], 6.993048432903878)


CLI_VALUE_CHECKS = {
    "embed": _check_embed,
    "sssr": _check_sssr,
    "stereo": _check_stereo,
    "charges-configured": _check_charges,
    "ecfp": _check_ecfp,
    "ecfp-batch": _check_ecfp_batch,
    "rmsd": _check_rmsd,
    "eht": _check_eht,
    "pm3": _check_pm3,
    "xtb": _check_xtb,
    "gfn1": _check_gfn1,
    "gfn2": _check_gfn2,
    "uhf": _check_uhf,
    "xtb-gradient": _check_xtb_gradient,
    "uff-breakdown": _check_uff_breakdown,
    "mmff94-breakdown": _check_mmff94_breakdown,
    "extract-kinetics-diagnostics": _check_diagnostics,
    "solve-microkinetic-network": _check_network,
    "all-space-groups": _check_space_groups,
    "trajectory-chart": _check_trajectory,
    "reaction-coordinate-chart": _check_reaction_coordinate,
}


def check_cli(command: str, output: str) -> tuple[bool, str]:
    text = output.strip()
    try:
        if command == "canonical-smiles":
            assert text == "FC(Cl)(Br)I", text
        elif command == "tpsa":
            _close(float(text), 20.23, 1e-9)
        elif command == "tanimoto":
            value = json.loads(text)
            _close(value["tanimoto"], 0.333333, 1e-6)
        else:
            value = json.loads(text)
            checker = CLI_VALUE_CHECKS.get(command)
            if checker is None:
                raise AssertionError(f"no value checker for {command}")
            checker(value)
        return True, "published value asserted"
    except Exception as error:  # noqa: BLE001 - report the exact failed assertion
        return False, str(error)


def cli_pass_rows() -> list[tuple[str, str, str, bool, str]]:
    text = CLI_AUDIT.read_text()
    rows = []
    for line in text.splitlines():
        if re.match(r"\| CLI-\d+ \|", line) and "| PASS |" in line:
            cells = [cell.strip() for cell in line.split("|")]
            rows.append((cells[1], cells[2].strip().strip("`")))
    catalog = {}
    for line in CATALOG.read_text().splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 3:
            catalog[parts[1].strip().strip("`")] = parts[2].strip()
    binary = str(CLI_BIN)
    if not CLI_BIN.exists():
        raise SystemExit(f"missing CLI binary {CLI_BIN}; build it with cargo build --profile numeric -p sci-form-cli --features 'alpha-kinetics alpha-render-bridge alpha-gsm'")
    checks = []
    for row_id, command in rows:
        placed = catalog.get(command)
        if not placed:
            checks.append((row_id, command, "catalog example missing", False, ""))
            continue
        command_line = placed.replace("sci-form", binary)
        code, output = run(command_line)
        if code != 0:
            checks.append((row_id, command, command_line, False, one_line(output)))
            continue
        ok, detail = check_cli(command, output)
        checks.append((row_id, command, command_line, ok, detail))
    return checks


def table(checks, *, cli: bool = False) -> list[str]:
    header = "| Row | Command / check | Result | Output |" if cli else "| Row | Surface | Check | Result | Output |"
    sep = "|---|---|---|---|---|" if cli else "|---|---|---|---|---|"
    lines = [header, sep]
    for check in checks:
        if cli:
            row, command, command_line, ok, output = check
            lines.append(f"| {row} | `{command}` | {'PASS' if ok else 'FAIL'} | `{output}` |")
        else:
            row, surface, description, ok, output = check
            lines.append(f"| {row} | {surface} | `{description}` | {'PASS' if ok else 'FAIL'} | `{output}` |")
    return lines


def main() -> int:
    lib = lib_rows()
    cli = cli_pass_rows()
    failures = [row for row in lib if not row[3]] + [row for row in cli if not row[3]]
    now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    lines = [
        "# PASS-row revalidation",
        "",
        f"Generated {now} by `scripts/audit/revalidate_pass_rows.py`.",
        "",
        "Each `PASS` row in the LIB and CLI audits is run individually here; the",
        "script exits non-zero on the first failing row. The CLI commands are the",
        "exact examples from `crates/cli/src/catalog.tsv`, executed with the built",
        "`target/numeric/sci-form` binary, and their output is parsed and compared",
        "with the values published in `functional-audit.md`.",
        "",
        "## LIB PASS rows",
        "",
        *table(lib),
        "",
        "## CLI PASS rows",
        "",
        *table(cli, cli=True),
        "",
    ]
    if failures:
        lines += ["## Failures", ""]
        for row in failures:
            lines.append(f"- `{row[0]}`: {row[1]} — {row[-1]}")
    REPORT.write_text("\n".join(lines).rstrip() + "\n")
    print(f"LIB checks: {len(lib)}, CLI checks: {len(cli)}, failures: {len(failures)}")
    print(f"Report: {REPORT}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
