#!/usr/bin/env python3
"""CPU-vs-GPU parity and timing probe for the sci-form CLI.

The script runs the *same* GPU-enabled binary twice:

  - `SCIFORM_DISABLE_GPU=1` forces the explicit CPU fallback;
  - without the variable, the wgpu adapter (Vulkan/Metal/DX12) is used when
    available.

This isolates the adapter effect from build differences.  For every molecule
and method it records the numeric observables and the wall time, then reports
the maximum absolute difference and the speed-up.  It also prints the
`gpu-status` report of both runs so the selected backend is part of the
evidence.

Usage
-----
    python scripts/validation/gpu_cpu_campaign.py
    python scripts/validation/gpu_cpu_campaign.py --cli target/release/sci-form
    python scripts/validation/gpu_cpu_campaign.py --repeats 5
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CLI = REPO / "target" / "release" / "sci-form"
DEFAULT_TAG = "2026-12-02"
HF3C_ELEMENTS = {1, 6, 7, 8, 9, 15, 16, 17}

CASES = [
    # name, SMILES, methods
    ("water", "O", ["pm3", "gfn2", "hf3c", "eht"]),
    ("methane", "C", ["pm3", "gfn2", "hf3c", "eht"]),
    ("benzene", "c1ccccc1", ["pm3", "gfn2", "hf3c", "eht"]),
    ("pyridine", "c1ccncc1", ["pm3", "gfn2", "hf3c", "eht"]),
    ("bromomethane", "CBr", ["pm3", "gfn2", "eht"]),
    ("iodomethane", "CI", ["pm3", "gfn2", "eht"]),
    ("bromobenzene", "Brc1ccccc1", ["pm3", "gfn2", "eht"]),
    ("iodobenzene", "Ic1ccccc1", ["pm3", "gfn2", "eht"]),
    ("1-bromopropane", "CCCBr", ["pm3", "gfn2", "eht"]),
    ("naphthalene", "c1ccc2ccccc2c1", ["pm3", "gfn2", "eht"]),
]


def run(cli: Path, args: list[str], disable_gpu: bool, timeout: float) -> dict:
    env = dict(os.environ)
    if disable_gpu:
        env["SCIFORM_DISABLE_GPU"] = "1"
    else:
        env.pop("SCIFORM_DISABLE_GPU", None)
    started = time.perf_counter()
    try:
        proc = subprocess.run(
            [str(cli), *args], capture_output=True, text=True, timeout=timeout,
            env=env,
        )
    except subprocess.TimeoutExpired:
        return {"ok": False, "error": f"timeout {timeout:.0f}s",
                "seconds": time.perf_counter() - started}
    elapsed = time.perf_counter() - started
    if proc.returncode != 0:
        return {"ok": False, "error": (proc.stderr or proc.stdout).strip()[-500:],
                "seconds": elapsed}
    try:
        return {"ok": True, "data": json.loads(proc.stdout), "seconds": elapsed}
    except json.JSONDecodeError as exc:
        return {"ok": False, "error": f"invalid JSON: {exc}", "seconds": elapsed}


def best_of(cli: Path, args: list[str], disable_gpu: bool, repeats: int,
            timeout: float) -> dict:
    runs = [run(cli, args, disable_gpu, timeout) for _ in range(repeats)]
    ok = [r for r in runs if r["ok"]]
    if not ok:
        return runs[-1]
    return {
        "ok": True,
        "data": ok[-1]["data"],
        "seconds": min(r["seconds"] for r in ok),
        "all_seconds": [r["seconds"] for r in runs],
    }


def embedding(cli: Path, smiles: str, disable_gpu: bool, timeout: float) -> dict:
    result = run(cli, ["embed", smiles, "--seed", "42", "--format", "json"],
                 disable_gpu, timeout)
    if not result["ok"]:
        raise SystemExit(f"embedding failed for {smiles}: {result['error']}")
    return result["data"]


def numeric_fields(method: str, data: dict) -> dict:
    if method == "pm3":
        keys = ("heat_of_formation", "total_energy", "homo_energy", "gap")
    elif method == "gfn2":
        keys = ("total_energy", "electronic_energy", "homo_energy", "gap")
    elif method == "hf3c":
        keys = ("energy", "hf_energy", "homo_energy", "gap")
    else:
        keys = ("homo_energy", "gap")
    return {key: data.get(key) for key in keys if data.get(key) is not None}


def rel_delta(cpu, gpu) -> float | None:
    if cpu is None or gpu is None:
        return None
    scale = max(abs(cpu), 1e-12)
    return abs(cpu - gpu) / scale


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cli", type=Path, default=DEFAULT_CLI)
    parser.add_argument("--repeats", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=900.0)
    parser.add_argument("--tag", default=DEFAULT_TAG)
    parser.add_argument("--json-out", type=Path)
    parser.add_argument("--md-out", type=Path)
    args = parser.parse_args()

    if not args.cli.exists():
        print(f"CLI not found: {args.cli}", file=sys.stderr)
        return 1

    status = {
        "cpu": run(args.cli, ["gpu-status"], True, args.timeout),
        "gpu": run(args.cli, ["gpu-status"], False, args.timeout),
    }
    print("gpu-status (CPU fallback):", json.dumps(status["cpu"].get("data"), indent=1))
    print("gpu-status (GPU path):    ", json.dumps(status["gpu"].get("data"), indent=1))

    records = []
    for name, smiles, methods in CASES:
        geom = embedding(args.cli, smiles, True, args.timeout)
        elements = json.dumps(geom["elements"])
        coords = json.dumps(geom["coords"])
        heavy = sum(1 for z in geom["elements"] if z != 1)
        for method in methods:
            if method == "hf3c":
                if not set(geom["elements"]).issubset(HF3C_ELEMENTS):
                    continue
                if heavy > 7:
                    continue
                cmd = ["hf3c", elements, coords, "--cis-states", "0"]
            else:
                cmd = [method, elements, coords]
            cpu = best_of(args.cli, cmd, True, args.repeats, args.timeout)
            gpu = best_of(args.cli, cmd, False, args.repeats, args.timeout)
            entry = {
                "molecule": name,
                "smiles": smiles,
                "method": method,
                "heavy_atoms": heavy,
                "cpu_ok": cpu["ok"],
                "gpu_ok": gpu["ok"],
                "cpu_seconds": cpu.get("seconds"),
                "gpu_seconds": gpu.get("seconds"),
                "cpu_converged": cpu["data"].get("converged") if cpu["ok"] else None,
                "gpu_converged": gpu["data"].get("converged") if gpu["ok"] else None,
                "speedup": (
                    cpu["seconds"] / gpu["seconds"]
                    if cpu.get("seconds") and gpu.get("seconds") else None
                ),
            }
            if cpu["ok"] and gpu["ok"]:
                cpu_fields = numeric_fields(method, cpu["data"])
                gpu_fields = numeric_fields(method, gpu["data"])
                deltas = {
                    key: abs(cpu_fields[key] - gpu_fields[key])
                    for key in cpu_fields
                    if key in gpu_fields and isinstance(cpu_fields[key], (int, float))
                }
                rel = {
                    key: rel_delta(cpu_fields.get(key), gpu_fields.get(key))
                    for key in cpu_fields
                    if key in gpu_fields and isinstance(cpu_fields[key], (int, float))
                }
                entry["cpu_values"] = cpu_fields
                entry["gpu_values"] = gpu_fields
                entry["abs_delta"] = deltas
                entry["rel_delta"] = rel
                entry["max_abs_delta"] = max(deltas.values()) if deltas else None
                entry["max_rel_delta"] = max(rel.values()) if rel else None
            else:
                entry["error"] = {
                    "cpu": cpu.get("error"),
                    "gpu": gpu.get("error"),
                }
            records.append(entry)
            speed = f"{entry['speedup']:.2f}x" if entry.get("speedup") else "n/a"
            delta = entry.get("max_abs_delta")
            print(
                f"  {name:<16} {method:<5} cpu={entry['cpu_seconds']:.3f}s "
                f"gpu={entry['gpu_seconds']:.3f}s speedup={speed} "
                f"max|delta|={delta if delta is None else f'{delta:.3e}'}"
            )

    payload = {
        "meta": {
            "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "cli": str(args.cli),
            "repeats": args.repeats,
            "gpu_status": status,
        },
        "records": records,
    }
    json_out = args.json_out or REPO / "reports" / "validation" / f"gpu-cpu-campaign-{args.tag}.json"
    md_out = args.md_out or REPO / "reports" / "validation" / f"gpu-cpu-campaign-{args.tag}.md"
    json_out.parent.mkdir(parents=True, exist_ok=True)
    json_out.write_text(json.dumps(payload, indent=1), encoding="utf-8")

    lines = ["# CPU vs GPU — campaña de paridad y tiempos\n"]
    status_gpu = status["gpu"].get("data") or {}
    lines.append(f"- Backend GPU: {status_gpu.get('backend')} "
                 f"(state={status_gpu.get('state')}, available={status_gpu.get('gpu_available')})")
    lines.append(f"- Razón del fallback CPU: {(status['cpu'].get('data') or {}).get('reason')}")
    lines.append(f"- Repeticiones por medida: {args.repeats}\n")
    lines.append("| Molécula | Método | CPU (s) | GPU (s) | Speed-up | max abs Δ | max rel Δ | conv CPU/GPU |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for e in records:
        delta = e.get("max_abs_delta")
        rel = e.get("max_rel_delta")
        conv = f"{e.get('cpu_converged')}/{e.get('gpu_converged')}" if e.get("cpu_converged") is not None else "—"
        lines.append(
            f"| {e['molecule']} | {e['method']} | {e['cpu_seconds']:.3f} | "
            f"{e['gpu_seconds']:.3f} | "
            f"{e['speedup']:.2f}x | "
            f"{'—' if delta is None else f'{delta:.3e}'} | "
            f"{'—' if rel is None else f'{rel:.3e}'} | {conv} |"
        )
    lines.append("")
    lines.append("## Detalle por campo\n")
    lines.append("| Molécula | Método | Campo | CPU | GPU | abs Δ | rel Δ |")
    lines.append("|---|---|---|---|---|---|---|")
    for e in records:
        if not e.get("abs_delta"):
            continue
        for key, delta in e["abs_delta"].items():
            lines.append(
                f"| {e['molecule']} | {e['method']} | {key} | "
                f"{e['cpu_values'][key]:.8g} | {e['gpu_values'][key]:.8g} | "
                f"{delta:.3e} | {e['rel_delta'][key]:.3e} |"
            )
    lines.append("")
    lines.append(
        "Interpretación: un `max abs Δ` distinto de cero en PM3/HF-3c es la "
        "diferencia numérica entre el kernel f32 de la GPU y el camino f64 de "
        "la CPU. En GFN2-xTB y EHT el resultado debe ser idéntico (no hay "
        "adaptador GPU conectado en esas rutas); una diferencia indicaría una "
        "regresión."
    )
    md_out.write_text("\n".join(lines), encoding="utf-8")
    print(f"\nWrote {json_out}")
    print(f"Wrote {md_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
