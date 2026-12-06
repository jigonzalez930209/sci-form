#!/usr/bin/env python3
"""Write tests/fixtures/ani_toy.safetensors: an UNTRAINED 1008-4-1 network per
ANI-2x element with ANI-2x constants, model_id "toy-untrained". It exists only
so contract tests can run without the 55 MB official weights; it loads as an
unverified custom model and its energies are meaningless.

Usage: python3 -I scripts/ani/make_toy_fixture.py tests/fixtures/ani_toy.safetensors
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import convert_ani2x as conv  # noqa: E402
from test_convert_ani2x import make_zoo  # noqa: E402

with tempfile.TemporaryDirectory() as tmp:
    make_zoo(Path(tmp), sizes=(1008, 4, 1))
    conv.convert(Path(tmp), Path(sys.argv[1]), [0], "toy-untrained")
