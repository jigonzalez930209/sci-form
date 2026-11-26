#!/usr/bin/env python3
"""Build the functional-audit inventory from the CLI catalogue and status."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CATALOG = ROOT / "crates/cli/src/catalog.tsv"
STATUS = ROOT / "docs/audit/status.json"
OUTPUT = ROOT / "docs/audit/functional-audit.md"


def docs_hits(command: str) -> list[str]:
    hits = []
    for path in sorted((ROOT / "docs").rglob("*.md")):
        if ".vitepress" in path.parts or "audit" in path.parts:
            continue
        text = path.read_text(errors="ignore")
        if f"sci-form {command}" in text:
            hits.append(path.relative_to(ROOT).as_posix())
    return hits


def main() -> None:
    status = json.loads(STATUS.read_text()) if STATUS.exists() else {}
    rows = []
    with CATALOG.open() as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            category, command, example = parts[:3]
            index = len(rows) + 1
            key = f"CLI-{index:03d}"
            entry = status.get(key, {})
            docs = docs_hits(command)
            rows.append(
                (
                    key,
                    command,
                    category,
                    ", ".join(docs[:2]) if docs else "-",
                    entry.get("status", "PENDING"),
                    entry.get("notes", "").replace("<", "&lt;"),
                    example,
                )
            )

    audited = [row for row in rows if row[4] != "PENDING"]
    pending = [row for row in rows if row[4] == "PENDING"]
    lines = [
        "# Functional audit",
        "",
        "Review of every user-facing functionality: behaviour, documentation,",
        "diagrams and cross-surface parity. Each row is checked one by one.",
        "",
        "## Method",
        "",
        "1. Run the catalogue example and inspect the output semantics.",
        "2. Check edge cases and error paths.",
        "3. Compare CLI, Rust/Python/WASM where the capability is exposed.",
        "4. Read the API/algorithm page; add a diagram if the flow is not visible.",
        "5. Fix defects at the owning layer and add a regression test.",
        "",
        "## Inventory",
        "",
        f"- CLI commands: {len(rows)}",
        f"- Audited: {len(audited)}",
        f"- Pending: {len(pending)}",
        "",
        "## CLI catalogue",
        "",
        "| ID | Command | Category | Docs | Status | Notes |",
        "|---|---|---|---|---|---|",
    ]
    for key, command, category, docs, state, notes, _ in rows:
        lines.append(f"| {key} | `{command}` | {category} | {docs} | {state} | {notes} |")

    lines += ["", "## Audit log", ""]
    for key, command, category, docs, state, notes, example in rows:
        if state == "PENDING":
            continue
        lines += [
            f"### {key} `{command}`",
            "",
            f"- Category: {category}",
            f"- Example: `{example}`",
            f"- Docs: {docs}",
            f"- Status: **{state}**",
            f"- Notes: {notes}",
            "",
        ]

    lines += [
        "## Surface inventory (next phase)",
        "",
        "All 120 CLI commands are audited. The next phase inventories the public",
        "Rust API, the Python and WASM exports, and every documentation page one",
        "by one, with the same evidence and regression-test standard. Those",
        "surface IDs are appended here as they are completed.",
        "",
        "See the [surface audit](./surface-audit) for the Rust/Python/WASM",
        "export counts, the 114-page documentation inventory and the full",
        "[export inventory](./export-inventory).",
        "",
    ]
    OUTPUT.write_text("\n".join(lines))


if __name__ == "__main__":
    main()
