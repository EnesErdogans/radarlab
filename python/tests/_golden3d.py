"""Helpers: compare a freshly generated golden dict with the stored file (tolerance-aware)."""
import json
from pathlib import Path

import numpy as np
import pytest

GOLDEN = Path(__file__).resolve().parents[2] / "golden"


def compare(stored, fresh, rel=1e-10, abs_=1e-12, path=""):
    if isinstance(stored, dict):
        assert stored.keys() == fresh.keys(), path
        for k in stored:
            compare(stored[k], fresh[k], rel, abs_, f"{path}.{k}")
    elif isinstance(stored, list):
        assert len(stored) == len(fresh), path
        if stored and all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in stored):
            np.testing.assert_allclose(fresh, stored, rtol=rel, atol=abs_, err_msg=path)
        else:
            for i, (a, b) in enumerate(zip(stored, fresh)):
                compare(a, b, rel, abs_, f"{path}[{i}]")
    elif isinstance(stored, float) and not isinstance(stored, bool):
        assert fresh == pytest.approx(stored, rel=rel, abs=abs_), path
    else:
        assert stored == fresh, path


def load(name):
    p = GOLDEN / f"{name}.json"
    if not p.exists():
        pytest.skip(f"golden {name} not exported")
    return json.loads(p.read_text())


def fresh(case):
    return json.loads(json.dumps(case))
