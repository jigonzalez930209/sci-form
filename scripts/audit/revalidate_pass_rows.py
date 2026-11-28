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
            "LIB-176–LIB-179",
            "compute_pm3 / compute_xtb / compute_gfn1 / compute_gfn2 (Rust)",
            "cargo test --lib test_semiempirical_single_point_contracts",
            *rust_check("test_semiempirical_single_point_contracts"),
        ),
    ]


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
        checks.append((row_id, command, command_line, code == 0 and bool(output), one_line(output)))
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
        "`target/numeric/sci-form` binary.",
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
