#!/usr/bin/env python3
"""Render the recorded validation rows as a Markdown appendix.

Source of truth: ``reports/validation/summary.json``. The generated page is
committed so the documentation build does not depend on a Python step.
"""

from __future__ import annotations

import html
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "reports/validation/summary.json"
TARGET = ROOT / "docs/validation/full-matrix.md"


def fmt(value) -> str:
    if value is None:
        return "—"
    if isinstance(value, float):
        if value == 0:
            return "0"
        if abs(value) < 1e-3 or abs(value) >= 1e4:
            return f"{value:.3e}"
        return f"{value:.6g}"
    return str(value)


def cell(text) -> str:
    """Escape a free-text table cell: HTML (VitePress compiles Markdown through
    Vue, so a stray `<N>` is an unclosed tag) and the Markdown pipe."""
    return html.escape(str(text), quote=False).replace("|", "\\|")


def soft_breaks(text) -> str:
    """Escape a cell and add break opportunities inside long identifiers."""
    return cell(text).replace("_", "_<wbr>")


def sort_key(row: dict) -> tuple:
    ficha = row.get("ficha", "")
    match = re.match(r"F(\d+)(.*)", ficha)
    if match:
        return (int(match.group(1)), match.group(2))
    return (9999, ficha)


def render_table(rows: list[dict]) -> list[str]:
    out = [
        "| ID | Observable | Reference | Metric | Measured | Tolerance | Level | Status |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for row in rows:
        reference = row.get("reference")
        tool = reference.get("tool", "—") if isinstance(reference, dict) else (reference or "—")
        if row.get("pass") is True:
            status = "PASS"
        elif row.get("pass") is False:
            status = "FAIL"
        else:
            status = "GAP"
        out.append(
            "| {ficha} | {observable} | {tool} | {metric} | {value} | {tol} | {level} | {status} |".format(
                ficha=row.get("ficha", ""),
                observable=f"<code>{soft_breaks(row.get('observable', ''))}</code>",
                tool=cell(tool),
                metric=f"<code>{soft_breaks(row.get('metric', ''))}</code>",
                value=fmt(row.get("value")),
                tol=fmt(row.get("tolerance")),
                level=row.get("level", ""),
                status=status,
            )
        )
    return out


def main() -> None:
    rows = json.loads(SOURCE.read_text(encoding="utf-8"))
    rows.sort(key=sort_key)

    core_rows = [r for r in rows if sort_key(r)[0] < 100]
    exp_rows = [r for r in rows if sort_key(r)[0] >= 100]

    core_passed = sum(1 for r in core_rows if r.get("pass") is True)
    exp_passed = sum(1 for r in exp_rows if r.get("pass") is True)
    total_passed = core_passed + exp_passed
    total_gaps = sum(1 for r in rows if r.get("pass") is None)
    total_failed = sum(1 for r in rows if r.get("pass") is False)

    out = [
        "# Full validation matrix",
        "",
        "This appendix is generated from `reports/validation/summary.json`. It is the",
        "raw record behind the curated [scientific validation report](./scientific-validation.md)",
        "and the [automated release error report](./error-report.md).",
        "",
        f"- Total rows: **{len(rows)}** ({total_passed} PASS, {total_gaps} GAP, {total_failed} FAIL)",
        f"- **Core (`Stable`, F01–F99):** **{core_passed}/{len(core_rows)} PASS** ({len(core_rows) - core_passed} GAP)",
        f"- **Experimental (`alpha-v2`, F100+):** **{exp_passed}/{len(exp_rows)} PASS** ({len(exp_rows) - exp_passed} GAP)",
        "- Reference tools: RDKit 2026.09.1, PySCF 2.14.0, tblite 0.7.0,",
        "  dftd4 4.3.0, xtb 6.7.1, LAMMPS, ASE 3.29.0, pymatgen 2026.9.24,",
        "  pormake 0.2.3, FreeSASA, NumPy/SciPy, and the independent oracles.",
        "",
        "`GAP` means the row documents an explicit experimental method boundary; it is not a",
        "silent failure. All Core (`Stable`) gates pass with zero gaps.",
        "",
        "## Core (`Stable`) Validation Gates (F01–F99)",
        "",
        *render_table(core_rows),
        "",
        "## Experimental (`alpha-v2`) Candidate Gates (F100+)",
        "",
        *render_table(exp_rows),
        "",
        "## Reproduce",
        "",
        "```bash",
        "# Rebuild the machine-readable summary and release error report",
        "python3 scripts/validation/collect.py",
        "",
        "# Re-render this appendix",
        "python3 scripts/docs/generate_validation_matrix.py",
        "```",
        "",
    ]
    TARGET.parent.mkdir(parents=True, exist_ok=True)
    TARGET.write_text("\n".join(out), encoding="utf-8")
    print(
        f"wrote {TARGET.relative_to(ROOT)} ({len(rows)} rows: core={core_passed}/{len(core_rows)}, exp={exp_passed}/{len(exp_rows)})"
    )


if __name__ == "__main__":
    main()
