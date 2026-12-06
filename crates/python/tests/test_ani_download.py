"""sci_form.ani: download, checksum and cache behaviour (no network)."""

import hashlib
import io
import os
from pathlib import Path

import pytest

import sci_form
from sci_form import ani

pytestmark = pytest.mark.skipif(not hasattr(sci_form, "AniModel"), reason="built without experimental-ani")

ROOT = Path(__file__).resolve().parents[3]
TOY = ROOT / "tests" / "fixtures" / "ani_toy.safetensors"
WATER = [0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692]


class _Response(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def test_cache_hit_skips_download(tmp_path, monkeypatch):
    toy = TOY.read_bytes()
    monkeypatch.setattr(sci_form.sci_form, "ANI2X_8X_SHA256", hashlib.sha256(toy).hexdigest(), raising=False)
    monkeypatch.setattr(ani._native, "ANI2X_8X_SHA256", hashlib.sha256(toy).hexdigest(), raising=False)
    (tmp_path / sci_form.ANI2X_8X_FILE).write_bytes(toy)

    def boom(*_args, **_kwargs):
        raise AssertionError("must not download when the cache is valid")

    monkeypatch.setattr(ani.urllib.request, "urlopen", boom)
    model = ani.load_ani2x(cache_dir=tmp_path)
    assert model.model_id == "toy-untrained"
    assert not model.verified


def test_bad_checksum_deletes_partial(tmp_path, monkeypatch):
    monkeypatch.setattr(ani.urllib.request, "urlopen", lambda url: _Response(b"not the weights"))
    with pytest.raises(RuntimeError, match="SHA-256"):
        ani.load_ani2x(cache_dir=tmp_path)
    assert list(tmp_path.iterdir()) == []


def test_compute_ani_requires_model():
    with pytest.raises(TypeError):
        sci_form.compute_ani([8, 1, 1], WATER)


def test_toy_model_is_unverified_and_labelled():
    model = ani.load_ani2x(TOY)
    result = sci_form.compute_ani([8, 1, 1], WATER, model)
    assert result.verified is False
    assert "not an official" in result.model
    assert len(result.forces) == 3
    with pytest.raises(ValueError):
        sci_form.compute_ani([26], [0.0, 0.0, 0.0], model)


@pytest.mark.skipif("SCI_FORM_ANI2X_WEIGHTS" not in os.environ, reason="SCI_FORM_ANI2X_WEIGHTS not set")
def test_official_weights_match_torchani():
    import json

    fixture = json.loads((ROOT / "tests" / "fixtures" / "ani2x_parity.json").read_text())
    water = next(m for m in fixture["molecules"] if m["name"] == "water")
    model = ani.load_ani2x(os.environ["SCI_FORM_ANI2X_WEIGHTS"])
    assert model.verified and model.ensemble_size == 8
    flat = [x for p in water["positions"] for x in p]
    result = sci_form.compute_ani(water["elements"], flat, model)
    assert abs(result.energy - water["energy"]) < 1e-7
    assert "ANI-2x" in result.model and "MIT" in result.model
