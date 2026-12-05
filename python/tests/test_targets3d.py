"""3-D targets: spec handling, primitive evaluation, kinematics, golden M3 (3d.md §2)."""
import numpy as np
import pytest

from radarlab.em.batch import evaluate_batch
from radarlab.em.primitives import evaluate_local
from radarlab.geom import MountPose
from radarlab.golden_3d import TARGET_CASES, case_targets3d
from radarlab.targets import from_spec

from _golden3d import compare, fresh, load

SPECS = [
    {"kind": "iso", "rcs": 2.0}, {"kind": "line", "rcs": 1.0, "seg": [0.05, 0.02, 0.0]},
    {"kind": "sphere", "radius": 0.1, "material": "skin"}, {"kind": "ellipsoid", "semiAxes": [0.1, 0.2, 0.05], "material": "abs"},
    {"kind": "plate", "a": 0.1, "b": 0.05, "material": "cfrp"},
    {"kind": "plate", "a": 0.1, "b": 0.05, "material": "glass", "twoSided": True},
    {"kind": "curvedPanel", "a": 1.7, "b": 0.6, "rho1": 3, "rho2": 1.5, "material": "paint_steel"},
    {"kind": "cylinder", "radius": 0.02, "length": 0.3, "material": "aluminium"},
    {"kind": "wire", "length": 0.12, "radius": 0.001, "material": "cfrp"},
    {"kind": "blade", "length": 0.1, "chord": 0.02, "edgeRadius": 0.001, "material": "abs_2mm"},
    {"kind": "dihedral", "a": 0.1, "b": 0.1, "material": "pec"}, {"kind": "trihedral", "a": 0.05, "material": "feathers"}]


@pytest.mark.parametrize("spec", SPECS, ids=lambda s: s["kind"])
def test_batch_equals_scalar(spec):
    rng = np.random.default_rng(1)
    s = rng.normal(size=(150, 3))
    s /= np.linalg.norm(s, axis=1)[:, None]
    et, er = rng.normal(size=(150, 3)), rng.normal(size=(150, 3))
    et /= np.linalg.norm(et, axis=1)[:, None]
    er /= np.linalg.norm(er, axis=1)[:, None]
    sg, m, q, v = evaluate_batch(spec, s, 77e9, et, er)
    for i in range(len(s)):
        r = evaluate_local(spec, s[i], 77e9, et[i], er[i])
        assert r.visible == v[i]
        assert np.sqrt(sg[i]) * m[i] == pytest.approx(np.sqrt(r.sigma) * r.m, rel=1e-9, abs=1e-14)
        np.testing.assert_allclose(q[i], r.q, atol=1e-14)


def test_signed_amplitude_reproduces_line_integral():
    """A blade's coherent return (sign·√σ, phase centre at the blade middle) equals the discretised
    PEC line integral of its length factor (Martin & Mulgrew), including the sinc sign flips."""
    spec = {"kind": "line", "rcs": 1.0, "seg": [0.1, 0.0, 0.0]}
    lam = 299792458.0 / 24e9
    k = 2 * np.pi / lam
    ang = np.linspace(0.0, 0.3, 61)
    s = np.stack([np.sin(ang), np.cos(ang), 0 * ang], -1)
    sg, m, q, v, sgn = evaluate_batch(spec, s, 24e9, s, s, with_sign=True)
    x = np.linspace(-0.05, 0.05, 4001)
    integ = np.trapezoid(np.exp(2j * k * np.outer(s[:, 0], x)), x, axis=1) / 0.1
    np.testing.assert_allclose(sgn * np.sqrt(sg), integ.real, atol=2e-6)
    assert np.any(sgn < 0)


@pytest.mark.parametrize("spec,f", TARGET_CASES, ids=lambda x: x["class"] if isinstance(x, dict) else "")
def test_velocity_is_derivative_of_position(spec, f):
    tg = from_spec(spec)
    t = np.array([0.05, 0.4])
    h = 1e-7
    for a, b, c in zip(tg.primitives_world(t + h), tg.primitives_world(t - h), tg.primitives_world(t)):
        scale = max(1.0, float(np.max(np.abs(c.v))))
        np.testing.assert_allclose((a.c - b.c) / (2 * h), c.v, atol=2e-5 * scale)


@pytest.mark.parametrize("cls,traj", [("pedestrian", {"type": "cv", "p0": [0, 10, 0], "v0": [0, 1.4, 0]}),
                                      ("cyclist", {"type": "cv", "p0": [0, 10, 0], "v0": [0, 5, 0]}),
                                      ("car", {"type": "cv", "p0": [0, 10, 0], "v0": [0, 10, 0]})])
def test_ground_reference(cls, traj):
    tg = from_spec({"class": cls, "trajectory": traj})
    lows = []
    for pr in tg.primitives_world(np.array([0.0])):
        R, c, sp = pr.R[0], pr.c[0], pr.spec
        k = sp["kind"]
        if k in ("ellipsoid", "sphere"):
            a = np.full(3, sp["radius"]) if k == "sphere" else np.asarray(sp["semiAxes"])
            lows.append(c[2] - np.sqrt(np.sum((a * R[2]) ** 2)))
        elif k in ("cylinder", "wire"):
            r = sp["radius"]
            lows.append(c[2] - abs(R[2, 0]) * sp["length"] / 2 - r * np.hypot(R[2, 1], R[2, 2]))
        elif k in ("plate", "curvedPanel"):
            lows.append(c[2] - abs(R[2, 0]) * sp["a"] / 2 - abs(R[2, 1]) * sp["b"] / 2)
        else:
            lows.append(c[2])
    assert tg.body_state(np.array([0.0]))[0][0, 2] == 0.0
    assert -0.01 <= min(lows) <= 0.05


def test_spec_validation():
    with pytest.raises(ValueError):
        from_spec({"class": "drone", "trajectory": {"type": "cv", "p0": [0, 1, 0]}, "bogus": 1})
    with pytest.raises(ValueError):
        from_spec({"class": "drone", "trajectory": {"type": "cv", "p0": [0, 1, 0]}, "params": {"nRotorz": 3}})
    with pytest.raises(ValueError):
        from_spec({"class": "bird"})
    with pytest.raises(ValueError):
        from_spec({"class": "drone", "trajectory": {"type": "cv", "p0": [0, 1, 0]}, "swerling": 2})
    with pytest.raises(ValueError):
        from_spec({"class": "pedestrian", "trajectory": {"type": "ca", "p0": [0, 1, 0], "v0": [0, 1, 0], "a": [0, 0.5, 0]}})


def test_rcs_scale_db():
    base = {"class": "sphere", "trajectory": {"type": "cv", "p0": [0, 10, 0]}}
    a = from_spec(base).samples(np.array([0.0]), MountPose(), 77e9).amp
    b = from_spec(dict(base, rcsScaleDb=6.0)).samples(np.array([0.0]), MountPose(), 77e9).amp
    assert abs(b[0, 0]) ** 2 / abs(a[0, 0]) ** 2 == pytest.approx(10 ** 0.6)


def test_golden_targets3d():
    compare(load("targets3d"), fresh(case_targets3d()), rel=1e-10, abs_=1e-12)
