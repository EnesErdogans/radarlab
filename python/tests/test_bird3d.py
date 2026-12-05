"""3-D bird (3d.md §2.8; §7 rows S2-F2, S2-F3)."""
import numpy as np
import pytest

from radarlab.geom import MountPose
from radarlab.targets import from_spec

D = np.deg2rad


def _analytic(tg, t, R, p, v):
    """Independent §2.8 evaluation of the hand/upper-wing reference points (world)."""
    P = tg.params
    f = 6.0 * (P["mass"] / 0.35) ** (-1 / 3)
    tau = t + tg.tau0
    Ph = 2 * np.pi * f * tau
    w = 2 * np.pi * f
    ps1 = D(P["psi10Deg"]) + D(P["A1Deg"]) * np.sin(Ph)
    ps2 = D(P["A2Deg"]) * np.sin(Ph + D(P["phi2Deg"]))
    xi = D(P["AxiDeg"]) * np.sin(Ph + D(P["phixiDeg"]))
    d1s, d2s, xis = D(P["A1Deg"]) * w * np.cos(Ph), D(P["A2Deg"]) * w * np.cos(Ph + D(P["phi2Deg"])), \
        D(P["AxiDeg"]) * w * np.cos(Ph + D(P["phixiDeg"]))
    out = {}
    for sg, tag in ((1, "R"), (-1, "L")):
        def dd(a, ad):
            return (np.array([-sg * np.sin(a) * np.cos(xi), -np.sin(a) * np.sin(xi), np.cos(a)]) * ad
                    + np.array([-sg * np.cos(a) * np.sin(xi), np.cos(a) * np.cos(xi), 0.0]) * xis)
        d1 = np.array([sg * np.cos(ps1) * np.cos(xi), np.cos(ps1) * np.sin(xi), np.sin(ps1)])
        d2 = np.array([sg * np.cos(ps1 + ps2) * np.cos(xi), np.cos(ps1 + ps2) * np.sin(xi), np.sin(ps1 + ps2)])
        S = np.array([sg * 0.04, 0.03, 0.01])
        hand = S + 0.10 * d1 + 0.10 * d2
        hv = 0.10 * dd(ps1, d1s) + 0.10 * dd(ps1 + ps2, d1s + d2s)
        out["hand" + tag] = (p + R @ hand, v + R @ hv)
        out["upper" + tag] = (p + R @ (S + 0.05 * d1), v + R @ (0.05 * dd(ps1, d1s)))
    return out


def _vr_rel(tg, m, t):
    """(model, analytic) radial velocity of each wing reference point relative to the body."""
    mod, ana = [], []
    for ti in t:
        prims = {pr.spec["name"]: pr for pr in tg.primitives_world(np.array([ti]), m)}
        p, v, R, w = tg.body_state(np.array([ti]))
        a = _analytic(tg, ti, R[0], p[0], v[0])
        b = prims["body"]
        ub = (b.c[0] - m.position) / np.linalg.norm(b.c[0] - m.position)
        vb = ub @ b.v[0]
        for k in ("handR", "handL", "upperR", "upperL"):
            u = (prims[k].c[0] - m.position) / np.linalg.norm(prims[k].c[0] - m.position)
            mod.append(u @ prims[k].v[0] - vb)
            ua = (a[k][0] - m.position) / np.linalg.norm(a[k][0] - m.position)
            ana.append(ua @ a[k][1] - vb)
    return np.array(mod), np.array(ana)


def test_headon_at_radar_height():
    tg = from_spec({"class": "bird", "seed": 2, "trajectory": {"type": "cv", "p0": [0, 30, 0], "v0": [0, -8, 0]}})
    m = MountPose([0, 0, 0])
    t = np.linspace(0, 1 / 6.0, 97)
    mod, ana = _vr_rel(tg, m, t)
    np.testing.assert_allclose(mod, ana, rtol=1e-9, atol=1e-12)
    assert mod.max() - mod.min() > 1.5


def test_elevation_term():
    """Side-on bird at ε = 0° vs 20°: the extra relative v_r is the vertical wing velocity
    (L·ψ̇·cos ψ terms) times sin ε, the horizontal part times cos ε (far field)."""
    t = np.linspace(0, 1 / 6.0, 41)
    res = {}
    for eps in (0.0, 20.0):
        Rng = 1e6
        p0 = [0.0, Rng * np.cos(D(eps)), Rng * np.sin(D(eps))]
        tg = from_spec({"class": "bird", "seed": 2, "trajectory": {"type": "cv", "p0": p0, "v0": [8, 0, 0]}})
        m = MountPose([0, 0, 0])
        mod, _ = _vr_rel(tg, m, t)
        res[eps] = mod.reshape(len(t), 4)
        wing_v = []
        for ti in t:
            prims = {pr.spec["name"]: pr for pr in tg.primitives_world(np.array([ti]), m)}
            vb = prims["body"].v[0]
            wing_v.append([prims[k].v[0] - vb for k in ("handR", "handL", "upperR", "upperL")])
        res[f"v{eps}"] = np.array(wing_v)
    vz = res["v20.0"][..., 2]
    vy = res["v20.0"][..., 1]
    np.testing.assert_allclose(res[20.0], vy * np.cos(D(20)) + vz * np.sin(D(20)), atol=1e-5)
    np.testing.assert_allclose(res[0.0], res["v0.0"][..., 1], atol=1e-5)
    extra = (res[20.0] - np.cos(D(20)) * res[0.0])
    np.testing.assert_allclose(extra, vz * np.sin(D(20)), atol=1e-5)
    assert np.ptp(res[20.0]) > np.ptp(res[0.0]) * 1.05


def test_flap_frequency_and_glide():
    tg = from_spec({"class": "bird", "trajectory": {"type": "cv", "p0": [0, 30, 5], "v0": [0, -8, 0]},
                    "params": {"mass": 2.8, "glideSeconds": 0.5, "nFlap": 2, "tau0": 0.0}})
    assert tg.f == pytest.approx(3.0)
    tau, dtau = tg.flap_time(np.array([0.1, 0.7, 0.9, 1.2]))      # flap 0..0.667 s, glide 0.667..1.167
    np.testing.assert_allclose(dtau, [1, 0, 0, 1])
    np.testing.assert_allclose(tau, [0.1, 2 / 3, 2 / 3, 2 / 3 + 1.2 - 7 / 6], atol=1e-12)
