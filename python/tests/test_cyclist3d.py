"""Cyclist (3d.md §2.8; §7 row S2-F10)."""
import numpy as np
import pytest

from radarlab.geom import MountPose
from radarlab.targets import from_spec


def _rim_vr(v0, p0, h, dur=0.5):
    cy = from_spec({"class": "cyclist", "seed": 4, "trajectory": {"type": "cv", "p0": p0, "v0": v0}})
    t = np.linspace(0, dur, 200)
    s = cy.samples(t, MountPose([0, 0, h]), 77e9)
    idx = [i for i, n in enumerate(s.names) if n.startswith("rim")]
    pr = cy.primitives_world(t)
    vr = []
    for i in idx:
        u = pr[i].c - np.array([0, 0, h])
        u /= np.linalg.norm(u, axis=-1, keepdims=True)
        vr.append(np.sum(u * pr[i].v, -1))
    return np.abs(np.array(vr))


def test_rim_doppler():
    V = 5.0
    vr = _rim_vr([0, -V, 0], [0, 20, 0], 0.34)
    assert vr.max() == pytest.approx(2 * V, rel=0.02)
    assert vr.min() < 0.02 * 2 * V
    cross = _rim_vr([V, 0, 0], [-0.25, 20, 0], 0.34, dur=0.1)     # passes broadside (x = ±0.25 m)
    assert cross.max() < 0.5


def test_cadence_and_spokes():
    cy = from_spec({"class": "cyclist", "trajectory": {"type": "cv", "p0": [0, 0, 0], "v0": [0, 5, 0]}})
    names = [p.spec["name"] for p in cy.primitives_world(np.array([0.0]))]
    assert sum(n.startswith("spoke_front") for n in names) == 32 and sum(n.startswith("rim_rear") for n in names) == 24
    # pedal period = 2π·r_w·G / V
    T = 2 * np.pi * 0.34 * 2.8 / 5.0
    a = {p.spec["name"]: p.c for p in cy.primitives_world(np.array([0.1, 0.1 + T]))}
    np.testing.assert_allclose(a["pedalR"][0] - [0, 0.5, 0], a["pedalR"][1] - [0, 0.5 + 5 * T, 0], atol=1e-9)
    # legs stay connected: thigh + shank reach the pedal
    pr = {p.spec["name"]: p for p in cy.primitives_world(np.linspace(0, T, 50))}
    for tag in ("R", "L"):
        assert np.all(np.linalg.norm(pr["shank" + tag].c - pr["pedal" + tag].c, axis=-1) < 0.25)
