r"""Pedestrian gait tables (``shared/gait_boulic.json``): evaluation of the Fourier channels and
the segment chain (docs/design/3d.md §2.8 Pedestrian). Shared by the runtime model and by
``scripts/fit_boulic.py``.

Channel value at phase ϕ (cycles): x(ϕ) = a0 + Σ_{n=1..8} a_n·cos(2πnϕ) + b_n·sin(2πnϕ); derivative
dx/dϕ = Σ 2πn·(−a_n·sin + b_n·cos). Coefficients are linearly interpolated in RV between the
breakpoints (clamped at the ends). Angles in degrees; translations in units of H_T = 0.53·H.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np

from ..shared import load_shared

CHANNELS = ("hipFlex", "kneeFlex", "ankleFlex", "shoulderFlex", "elbowFlex", "pelvisRot", "pelvisList",
            "pelvisTilt", "pelvisVert", "pelvisLat", "pelvisFwd")


@lru_cache(maxsize=None)
def _table():
    g = load_shared("gait_boulic.json")
    rv = np.asarray(g["rvBreakpoints"], float)
    coef = {}
    for ch in CHANNELS:
        rows = g["channels"][ch]
        coef[ch] = (np.array([r["a0"] for r in rows]), np.array([r["a"] for r in rows]), np.array([r["b"] for r in rows]))
    return rv, coef, g


def gait_table() -> dict:
    return _table()[2]


def coefficients(channel: str, rv: float) -> tuple[float, np.ndarray, np.ndarray]:
    """(a0, a[1..8], b[1..8]) linearly interpolated in RV (clamped)."""
    bp, coef, _ = _table()
    a0, a, b = coef[channel]
    r = float(np.clip(rv, bp[0], bp[-1]))
    i = int(np.clip(np.searchsorted(bp, r, side="right") - 1, 0, len(bp) - 2))
    w = (r - bp[i]) / (bp[i + 1] - bp[i])
    return (1 - w) * a0[i] + w * a0[i + 1], (1 - w) * a[i] + w * a[i + 1], (1 - w) * b[i] + w * b[i + 1]


def fourier(c: tuple, phase) -> tuple[np.ndarray, np.ndarray]:
    """(x(ϕ), dx/dϕ) for coefficients ``c`` at phases ϕ (cycles)."""
    a0, a, b = c
    ph = np.asarray(phase, float)[..., None]
    n = np.arange(1, len(a) + 1)
    arg = 2 * np.pi * n * ph
    ca, sa = np.cos(arg), np.sin(arg)
    return a0 + (a * ca + b * sa).sum(-1), (2 * np.pi * n * (-a * sa + b * ca)).sum(-1)


def channel(name: str, rv: float, phase) -> tuple[np.ndarray, np.ndarray]:
    return fourier(coefficients(name, rv), phase)
