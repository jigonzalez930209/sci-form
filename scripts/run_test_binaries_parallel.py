#!/usr/bin/env python3
"""Run Cargo test binaries concurrently.

`cargo test --workspace` runs one test binary at a time. Many integration
binaries contain a single expensive test, so the default gate leaves most
cores idle. This helper builds the test targets once, then runs the resulting
executables in a bounded process pool.

Usage:
    python3 scripts/run_test_binaries_parallel.py --jobs 8 -- \
        cargo test --workspace --exclude sci-form-python --tests \
        --release --no-fail-fast --features "alpha-v2"

The `--no-run` and `--message-format=json` flags are added by this script.
Each test binary runs with `--test-threads=1`; concurrency comes from running
different binaries at the same time. The working directory is the package
root, matching Cargo's normal test invocation.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def build(cargo_args: list[str]) -> list[tuple[str, Path, str]]:
    command = ["cargo", "test", *cargo_args, "--no-run", "--message-format=json"]
    result = subprocess.run(
        command,
        cwd=ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    sys.stderr.write(result.stderr)
    if result.returncode != 0:
        return []

    seen: set[str] = set()
    binaries: list[tuple[str, Path, str]] = []
    for line in result.stdout.splitlines():
        try:
            message = json.loads(line)
        except json.JSONDecodeError:
            continue
        if message.get("reason") != "compiler-artifact":
            continue
        executable = message.get("executable")
        profile = message.get("profile") or {}
        target = message.get("target") or {}
        if not executable or not profile.get("test"):
            continue
        # Examples and Criterion benches have their own harness and do not
        # accept `--test-threads`; `cargo test --tests` only builds them.
        if not target.get("test"):
            continue
        if any(kind in ("bench", "example") for kind in target.get("kind", [])):
            continue
        if executable in seen:
            continue
        seen.add(executable)
        binaries.append(
            (
                target.get("name", Path(executable).name),
                Path(message["manifest_path"]).parent,
                executable,
            )
        )
    return binaries


def run_one(name: str, manifest: Path, executable: str, threads: int) -> tuple[str, int, str]:
    command = [executable]
    if threads > 0:
        command.append(f"--test-threads={threads}")
    result = subprocess.run(
        command,
        cwd=manifest,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env={**os.environ, "RUST_BACKTRACE": "1"},
    )
    return name, result.returncode, result.stdout


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--threads", type=int, default=3)
    parser.add_argument(
        "--serial",
        default="sci_form",
        help="comma-separated test binary names to run alone with the default test threads",
    )
    parser.add_argument("cargo_command", nargs=argparse.REMAINDER)
    args = parser.parse_args()

    command = args.cargo_command
    if command and command[0] == "--":
        command = command[1:]
    if len(command) < 2 or command[0] != "cargo" or command[1] != "test":
        parser.error("pass `-- cargo test ...` after the options")

    cargo_args = [
        arg for arg in command[2:] if arg not in ("--no-run", "--message-format=json")
    ]
    binaries = build(cargo_args)
    if not binaries:
        print("no test binaries were built", file=sys.stderr)
        return 1

    serial_names = {name.strip() for name in args.serial.split(",") if name.strip()}
    serial = [entry for entry in binaries if entry[0] in serial_names]
    parallel = [entry for entry in binaries if entry[0] not in serial_names]
    jobs = max(1, min(args.jobs, len(parallel), os.cpu_count() or 1))
    print(
        f"running {len(serial)} serial + {len(parallel)} parallel test binaries "
        f"with {jobs} concurrent processes x {args.threads} test threads",
        file=sys.stderr,
    )

    failures: list[tuple[str, str]] = []
    for name, manifest, executable in serial:
        _, code, output = run_one(name, manifest, executable, 0)
        if code == 0:
            print(f"[PASS] {name} (serial)", file=sys.stderr)
        else:
            failures.append((name, output))
            print(f"[FAIL] {name} (serial)\n{output}", file=sys.stderr)

    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {
            pool.submit(run_one, name, manifest, executable, args.threads): name
            for name, manifest, executable in parallel
        }
        for future in concurrent.futures.as_completed(futures):
            name = futures[future]
            try:
                _, code, output = future.result()
            except Exception as error:  # pragma: no cover - defensive
                failures.append((name, str(error)))
                print(f"[FAIL] {name}: {error}", file=sys.stderr)
                continue
            if code == 0:
                print(f"[PASS] {name}", file=sys.stderr)
            else:
                failures.append((name, output))
                print(f"[FAIL] {name}\n{output}", file=sys.stderr)

    if failures:
        print(
            f"\n{len(failures)} test binary/binaries failed:",
            file=sys.stderr,
        )
        for name, _ in failures:
            print(f"  - {name}", file=sys.stderr)
        return 1
    print(f"\nall {len(binaries)} test binaries passed", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
