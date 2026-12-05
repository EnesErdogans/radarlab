"""Smoke-run every example script (S2-F12 / S4-F8: published figures must regenerate).
Slow-marked: ``pytest -m slow tests/test_examples.py``. real_data/ scripts need the public captures and
are skipped when the data folder is absent."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

EX = Path(__file__).resolve().parents[1] / "examples"
SCRIPTS = sorted(p for p in EX.glob("*.py") if not p.name.startswith("_")) + \
    sorted(p for p in (EX / "paper").glob("fig_*.py"))


@pytest.mark.slow
@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: str(p.relative_to(EX)))
def test_example_runs(script):
    env = dict(os.environ, MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, script.name], cwd=script.parent, env=env, capture_output=True, text=True,
                       timeout=1800)
    assert r.returncode == 0, r.stderr[-3000:]


def test_example_list_not_empty():
    names = {p.name for p in SCRIPTS}
    assert {"micro_doppler.py", "rcs_validation.py", "micro_doppler_regimes.py"} <= names
