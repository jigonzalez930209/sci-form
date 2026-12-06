"""Trained ANI-2x models for ``sci_form.compute_ani``.

The weights are TorchANI's ANI-2x network:

    C. Devereux, J. S. Smith, K. K. Huddleston, K. Barros, R. Zubatyuk,
    O. Isayev, A. E. Roitberg, J. Chem. Theory Comput. 2020, 16, 4192-4202,
    doi:10.1021/acs.jctc.0c00121

converted unchanged from ``aiqm/ani-model-zoo`` (MIT licence, (c) 2020 AIQM)
and published as a sci-form release asset. They are not bundled with the
package: :func:`load_ani2x` downloads them once, checks their SHA-256 and
caches them.

Example::

    import sci_form
    from sci_form.ani import load_ani2x

    model = load_ani2x()  # 8-network ensemble, ~55 MB on first use
    result = sci_form.compute_ani([8, 1, 1], coords, model)
    print(result.energy, result.model)
"""

from __future__ import annotations

import hashlib
import os
import sys
import urllib.request
from pathlib import Path

from . import sci_form as _native

__all__ = ["load_ani2x", "cache_dir"]


def cache_dir() -> Path:
    """Directory where downloaded weights are kept.

    ``$SCI_FORM_CACHE`` if set, else ``%LOCALAPPDATA%\\sci-form`` on Windows,
    else ``$XDG_CACHE_HOME/sci-form`` or ``~/.cache/sci-form``.
    """
    explicit = os.environ.get("SCI_FORM_CACHE")
    if explicit:
        return Path(explicit)
    if sys.platform == "win32" and os.environ.get("LOCALAPPDATA"):
        return Path(os.environ["LOCALAPPDATA"]) / "sci-form"
    base = os.environ.get("XDG_CACHE_HOME") or str(Path.home() / ".cache")
    return Path(base) / "sci-form"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _download(url: str, target: Path, expected: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    part = target.with_name(target.name + ".part")
    try:
        with urllib.request.urlopen(url) as response, open(part, "wb") as out:
            while True:
                chunk = response.read(1 << 20)
                if not chunk:
                    break
                out.write(chunk)
        actual = _sha256(part)
        if actual != expected:
            raise RuntimeError(
                f"downloaded {url} has SHA-256 {actual}, expected {expected}; "
                "the file was deleted, try again"
            )
        os.replace(part, target)
    finally:
        if part.exists():
            part.unlink()


def load_ani2x(path: str | os.PathLike | None = None, *, member0: bool = False,
               cache_dir: str | os.PathLike | None = None) -> "_native.AniModel":
    """Load the trained ANI-2x model.

    With ``path``, load that file. Otherwise use the cached official file,
    downloading it first from the sci-form ``ani2x-weights-1`` release and
    verifying its SHA-256. ``member0=True`` selects the single-network file
    (~7 MB; one member of the ensemble, less accurate). ``cache_dir``
    overrides :func:`cache_dir`.
    """
    if path is not None:
        return _native.AniModel.from_path(os.fspath(path))
    if member0:
        name, expected = _native.ANI2X_MEMBER0_FILE, _native.ANI2X_MEMBER0_SHA256
    else:
        name, expected = _native.ANI2X_8X_FILE, _native.ANI2X_8X_SHA256
    folder = Path(cache_dir) if cache_dir is not None else globals()["cache_dir"]()
    target = folder / name
    if not target.exists() or _sha256(target) != expected:
        _download(_native.ANI2X_WEIGHTS_RELEASE + name, target, expected)
    return _native.AniModel.from_path(str(target))
