#!/usr/bin/env python3
"""Merge validation metrics into summary.json and render docs/validation/error-report.md.

The oracle scripts historically wrote placeholder provenance rows (`value: null`);
the Rust tests write `target/validation/F*.json` with measured values. This script:
1. Merges `target/validation/F*.json` into `reports/validation/summary.json`,
   superseding any `value: null` provenance placeholder when a ficha already has
   measured rows.
2. Computes Core (`F01`-`F99`) vs Experimental (`F100+`) quantitative metrics
   (`MAE`, `RMSE`, `Max Error`, `Pass Rate %`).
3. Renders `docs/validation/error-report.md` deterministically.
4. Supports `--check` for release gating (fails if `FAIL > 0`, if any Core row
   is `GAP`/`FAIL`, or if `docs/validation/error-report.md` is stale/missing).
"""

from __future__ import annotations

import argparse
import html
import json
import math
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TARGET = REPO / "target" / "validation"
SUMMARY = REPO / "reports" / "validation" / "summary.json"
ERROR_REPORT = REPO / "docs" / "validation" / "error-report.md"
CAMPAIGN_JSON = REPO / "reports" / "validation" / "experimental-campaign-2026-12-02.json"


def ficha_number(ficha: str) -> tuple[int, str]:
    match = re.match(r"F(\d+)(.*)", ficha or "")
    if match:
        return (int(match.group(1)), match.group(2))
    return (9999, ficha or "")


def is_core_ficha(ficha: str) -> bool:
    num, _ = ficha_number(ficha)
    return num < 100


def merge_rows(existing_rows: list[dict], target_rows: list[dict]) -> list[dict]:
    """Merge target validation rows into existing summary rows and drop superseded placeholders."""
    by_key: dict[tuple[str, str], dict] = {
        (r.get("ficha", ""), r.get("observable", "")): dict(r) for r in existing_rows
    }

    for row in target_rows:
        key = (row["ficha"], row["observable"])
        base = dict(by_key.get(key, {}))
        base.update(
            {
                "ficha": row["ficha"],
                "observable": row["observable"],
                "metric": row["metric"],
                "value": row["value"],
                "tolerance": row["tolerance"],
                "pass": row["pass"],
                "n_cases": row["n_cases"],
                "source": row.get("source", base.get("source", "tests/cross_validation.rs")),
            }
        )
        for field in ("status", "level", "units", "reference", "notes"):
            if field in row:
                base[field] = row[field]
        if "status" not in row and base.get("status") == "gap":
            del base["status"]
        base.setdefault("reference", {})
        base.setdefault("level", "L2")
        by_key[key] = base

    # Collect reference metadata from placeholder rows before superseding them.
    placeholder_refs: dict[str, dict | str] = {}
    measured_fichas: set[str] = set()
    for row in by_key.values():
        ficha = row.get("ficha", "")
        ref = row.get("reference")
        has_ref = (isinstance(ref, dict) and bool(ref.get("tool"))) or (isinstance(ref, str) and bool(ref.strip()))
        if row.get("value") is not None:
            measured_fichas.add(ficha)
        elif has_ref:
            placeholder_refs.setdefault(ficha, ref)

    cleaned: list[dict] = []
    for row in by_key.values():
        ficha = row.get("ficha", "")
        if row.get("value") is None:
            if ficha in measured_fichas:
                # Provenance placeholder is superseded by measured Rust gate row(s).
                continue
            row["pass"] = None
            row["status"] = "tracked"
        else:
            ref = row.get("reference")
            has_ref = (isinstance(ref, dict) and bool(ref.get("tool"))) or (isinstance(ref, str) and bool(ref.strip()))
            if not has_ref and ficha in placeholder_refs:
                pr = placeholder_refs[ficha]
                row["reference"] = dict(pr) if isinstance(pr, dict) else pr
        cleaned.append(row)

    cleaned.sort(key=lambda r: (*ficha_number(r.get("ficha", "")), r.get("observable", "")))
    return cleaned


def _bucket_metrics(rows: list[dict]) -> dict:
    total = len(rows)
    passed = sum(1 for r in rows if r.get("pass") is True)
    failed = sum(1 for r in rows if r.get("pass") is False)
    gaps = sum(1 for r in rows if r.get("pass") is None)
    vals = [
        abs(float(r["value"]))
        for r in rows
        if isinstance(r.get("value"), (int, float)) and math.isfinite(float(r["value"]))
    ]
    n_vals = len(vals)
    mae = sum(vals) / n_vals if n_vals else 0.0
    rmse = math.sqrt(sum(v * v for v in vals) / n_vals) if n_vals else 0.0
    max_error = max(vals) if n_vals else 0.0
    pass_rate = (100.0 * passed / total) if total else 100.0
    return {
        "total": total,
        "passed": passed,
        "failed": failed,
        "gaps": gaps,
        "pass_rate_pct": pass_rate,
        "n_measured": n_vals,
        "mae": mae,
        "rmse": rmse,
        "max_error": max_error,
    }


def compute_metrics(rows: list[dict]) -> dict:
    """Compute overall, Core (F01-F99), Experimental (F100+), and per-level metrics."""
    core_rows = [r for r in rows if is_core_ficha(r.get("ficha", ""))]
    exp_rows = [r for r in rows if not is_core_ficha(r.get("ficha", ""))]
    levels = sorted({r.get("level", "L2") for r in rows})
    by_level = {lvl: _bucket_metrics([r for r in rows if r.get("level", "L2") == lvl]) for lvl in levels}
    return {
        "overall": _bucket_metrics(rows),
        "core": _bucket_metrics(core_rows),
        "experimental": _bucket_metrics(exp_rows),
        "by_level": by_level,
    }


def _fmt(v: float) -> str:
    if v == 0.0:
        return "0"
    if abs(v) < 1e-3 or abs(v) >= 1e4:
        return f"{v:.3e}"
    return f"{v:.6g}"


def render_error_report(rows: list[dict], campaign_json_path: Path | None = None) -> str:
    """Render a deterministic Markdown error report from summary rows."""
    m = compute_metrics(rows)
    ov = m["overall"]
    core = m["core"]
    exp = m["experimental"]

    lines = [
        "# Automated Release Error Report",
        "",
        "This report is auto-generated by `scripts/validation/collect.py` from",
        "`reports/validation/summary.json` and gated by `.github/workflows/release.yml`.",
        "",
        "## Cross-Library Gate Summary",
        "",
        "| Scope | Rows | PASS | GAP | FAIL | Pass Rate | Mean Metric | RMSE | Max Metric |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        f"| **Core (`Stable`, F01–F99)** | {core['total']} | {core['passed']} | {core['gaps']} | {core['failed']} | {core['pass_rate_pct']:.1f}% | {_fmt(core['mae'])} | {_fmt(core['rmse'])} | {_fmt(core['max_error'])} |",
        f"| **Experimental (`alpha-v2`, F100+)** | {exp['total']} | {exp['passed']} | {exp['gaps']} | {exp['failed']} | {exp['pass_rate_pct']:.1f}% | {_fmt(exp['mae'])} | {_fmt(exp['rmse'])} | {_fmt(exp['max_error'])} |",
        f"| **Total** | {ov['total']} | {ov['passed']} | {ov['gaps']} | {ov['failed']} | {ov['pass_rate_pct']:.1f}% | {_fmt(ov['mae'])} | {_fmt(ov['rmse'])} | {_fmt(ov['max_error'])} |",
        "",
        "## Breakdown by Validation Level",
        "",
        "| Level | Rows | PASS | GAP | FAIL | Pass Rate |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for lvl, bm in m["by_level"].items():
        lines.append(
            f"| {lvl} | {bm['total']} | {bm['passed']} | {bm['gaps']} | {bm['failed']} | {bm['pass_rate_pct']:.1f}% |"
        )

    if campaign_json_path and campaign_json_path.exists():
        try:
            camp = json.loads(campaign_json_path.read_text(encoding="utf-8"))
            summary = camp.get("summary") or {}
            dhf = summary.get("pm3_dhf") or {}
            ip_map = summary.get("ip") or {}
            dip_map = summary.get("dipole") or {}
            geom = summary.get("geometry_bonds") or {}
            if dhf or ip_map or dip_map:
                lines += [
                    "",
                    "## 75-Molecule Experimental Benchmark Summary (NIST WebBook / CCCBDB)",
                    "",
                    "| Observable | Method | n | MAE | RMSE | Max Abs |",
                    "|---|---|---:|---:|---:|---:|",
                ]
                if dhf:
                    lines.append(
                        f"| ΔHf (kcal/mol) | PM3 | {dhf.get('n', 0)} | {dhf.get('mae', 0.0):.2f} | {dhf.get('rmse', 0.0):.2f} | {dhf.get('max_abs', 0.0):.2f} |"
                    )
                for method, st in ip_map.items():
                    lines.append(
                        f"| IP vertical (eV, Koopmans) | {method.upper()} | {st.get('n', 0)} | {st.get('mae', 0.0):.2f} | {st.get('rmse', 0.0):.2f} | {st.get('max_abs', 0.0):.2f} |"
                    )
                for method, st in dip_map.items():
                    lines.append(
                        f"| Dipole (D) | {method.upper()} | {st.get('n', 0)} | {st.get('mae', 0.0):.2f} | {st.get('rmse', 0.0):.2f} | {st.get('max_abs', 0.0):.2f} |"
                    )
                if geom:
                    lines.append(
                        f"| Bond length (Å) | ETKDGv2 | {geom.get('n', 0)} | {geom.get('mae', 0.0):.4f} | {geom.get('rmse', 0.0):.4f} | {geom.get('max_abs', 0.0):.4f} |"
                    )
        except Exception:
            pass

    gap_rows = [r for r in rows if r.get("pass") is None]
    if gap_rows:
        lines += [
            "",
            "## Tracked Experimental Gaps (`F100+`)",
            "",
            "| ID | Observable | Measured | Tolerance | Notes |",
            "|---|---|---:|---:|---|",
        ]
        for r in gap_rows:
            val_s = "—" if r.get("value") is None else _fmt(float(r["value"]))
            tol_s = "—" if r.get("tolerance") is None else _fmt(float(r["tolerance"]))
            notes = html.escape(str(r.get("notes") or ""), quote=False).replace("|", "\\|")
            lines.append(
                f"| {r.get('ficha', '')} | `{r.get('observable', '')}` | {val_s} | {tol_s} | {notes} |"
            )

    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify summary.json & docs/validation/error-report.md without modifying files.",
    )
    args = parser.parse_args(argv)

    existing: list[dict] = []
    if SUMMARY.exists():
        try:
            existing = json.loads(SUMMARY.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            existing = []

    target_rows: list[dict] = []
    if TARGET.exists():
        for path in sorted(TARGET.glob("F*.json")):
            data = json.loads(path.read_text(encoding="utf-8"))
            file_rows = data if isinstance(data, list) else [data]
            target_rows.extend(file_rows)

    rows = merge_rows(existing, target_rows)
    report_text = render_error_report(rows, CAMPAIGN_JSON)
    metrics = compute_metrics(rows)

    if args.check:
        failures: list[str] = []
        upper_bound_metrics = {
            "max_abs",
            "mae",
            "rmse",
            "max_rel",
            "mean_abs",
            "max_abs_vs_experiment",
        }
        for row in rows:
            if (
                row.get("pass") is True
                and row.get("metric") in upper_bound_metrics
                and isinstance(row.get("value"), (int, float))
                and isinstance(row.get("tolerance"), (int, float))
                and row["value"] > row["tolerance"]
            ):
                failures.append(
                    f"{row.get('ficha')}/{row.get('observable')} marked pass=true with value "
                    f"{row['value']} > tolerance {row['tolerance']}"
                )
        if metrics["overall"]["failed"] > 0:
            failures.append(f"{metrics['overall']['failed']} failing gate(s) recorded")
        if metrics["core"]["gaps"] > 0 or metrics["core"]["failed"] > 0:
            failures.append(
                f"Core baseline (F01-F99) has {metrics['core']['gaps']} GAP and {metrics['core']['failed']} FAIL rows"
            )
        if not ERROR_REPORT.exists():
            failures.append(f"{ERROR_REPORT.relative_to(REPO)} is missing")
        elif ERROR_REPORT.read_text(encoding="utf-8") != report_text:
            failures.append(f"{ERROR_REPORT.relative_to(REPO)} is out of date (re-run collect.py)")
        if failures:
            for msg in failures:
                print(f"ERROR: {msg}", file=sys.stderr)
            return 1
        print(
            f"OK  core={metrics['core']['passed']}/{metrics['core']['total']} PASS (0 GAP, 0 FAIL); "
            f"experimental={metrics['experimental']['passed']}/{metrics['experimental']['total']} PASS "
            f"({metrics['experimental']['gaps']} GAP); error-report.md up to date"
        )
        return 0

    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY.write_text(json.dumps(rows, indent=1) + "\n", encoding="utf-8")
    ERROR_REPORT.parent.mkdir(parents=True, exist_ok=True)
    ERROR_REPORT.write_text(report_text, encoding="utf-8")

    ov = metrics["overall"]
    core = metrics["core"]
    print(
        f"validation summary: {ov['total']} rows ({ov['passed']} pass, {ov['failed']} fail, {ov['gaps']} gap); "
        f"core={core['passed']}/{core['total']} PASS"
    )
    return 1 if ov["failed"] > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
