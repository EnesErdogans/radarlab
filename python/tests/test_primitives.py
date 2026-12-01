"""G1b scattering primitives (docs/design/3d.md §2.4, §7 rows S8-F1/F2/F3/F11)."""
import numpy as np
import pytest

import radarlab as rl
from radarlab import dsp
from radarlab.em.primitives import PRIMITIVE_KINDS, coherent_rcs, evaluate_primitive as ev

C0 = 299792458.0
Z = np.array([0.0, 0.0, 1.0])


def dbsm(r):
    return 10 * np.log10(r.sigma * abs(r.m) ** 2)


def _about_e2(deg):
    t = np.deg2rad(deg)
    return np.array([np.sin(t), 0.0, np.cos(t)])


def test_plate_pattern():
    plate = {"kind": "plate", "a": 0.1, "b": 0.1, "material": "pec"}
    assert dbsm(ev(plate, Z, 77e9)) == pytest.approx(19.1855, abs=0.01)
    assert dbsm(ev(plate, _about_e2(5.0), 77e9)) == pytest.approx(-3.83, abs=0.01)
    # first null: minimum of σ over a fine grid near asin(λ/(2a)) = 1.11545° (3d.md §2.4 quotes 1.1157)
    null = np.arcsin(C0 / 77e9 / 0.2)
    g = np.linspace(null - 2e-4, null + 2e-4, 4001)
    sig = [ev(plate, [np.sin(x), 0, np.cos(x)], 77e9).sigma for x in g]
    assert abs(g[int(np.argmin(sig))] - null) < 1e-6
    assert np.rad2deg(null) == pytest.approx(1.1157, abs=5e-4)
    # back face invisible, two-sided visible
    assert not ev(plate, -Z, 77e9).visible and ev(dict(plate, twoSided=True), -Z, 77e9).visible


def test_frequency_scaling():
    tri = {"kind": "trihedral", "a": 0.0435, "material": "pec"}
    sph = {"kind": "sphere", "radius": 0.1, "material": "pec"}
    vals = {}
    for cfg in (rl.drone_24ghz(), rl.automotive_77ghz()):
        f = cfg.fc
        peaks = []
        for prim in (tri, sph):
            r = ev(prim, Z, f)
            tg = rl.PointTarget((0.0, 10.0, 0.0), (0, 0, 0), rcs=r.sigma * abs(r.m) ** 2)
            c = rl.synthesize_cube(cfg, [tg], noise=False, amplitude_mode="snr")
            peaks.append(dsp.rd_power(dsp.doppler_fft(dsp.range_fft(c))).max())
        vals[round(f / 1e9)] = (dbsm(ev(tri, Z, f)), dbsm(ev(sph, Z, f)), 10 * np.log10(peaks[0] / peaks[1]))
    (t24, s24, d24), (t77, s77, d77) = vals[24], vals[77]
    # presets start at 24.0 / 77.0 GHz exactly?
    assert rl.drone_24ghz().fc == 24e9 and rl.automotive_77ghz().fc == 77e9
    assert t24 == pytest.approx(-10.1717, abs=0.01) and t77 == pytest.approx(-0.0461, abs=0.01)
    assert s24 == pytest.approx(-15.03, abs=0.01) and s77 == pytest.approx(-15.03, abs=0.01)
    assert d77 - d24 == pytest.approx(10.1256, abs=0.01)           # end to end, snr mode


def test_blade():
    bl = {"kind": "blade", "length": 0.12, "chord": 0.015, "edgeRadius": 0.001, "material": "pec"}
    assert dbsm(ev(bl, Z, 77e9)) == pytest.approx(4.2909, abs=0.05)
    assert dbsm(ev(bl, Z, 24e9)) == pytest.approx(-5.8346, abs=0.05)
    edge = ev(bl, [0.0, 1.0, 0.0], 77e9)
    assert edge.term == "wire" and dbsm(edge) == pytest.approx(-17.5921, abs=0.05)
    d = dbsm(ev(dict(bl, material="cfrp"), Z, 77e9)) - dbsm(ev(dict(bl, material="abs_2mm"), Z, 77e9))
    assert d == pytest.approx(-0.254 + 8.066, abs=0.05)
    # wire polarization filter: cos^4 of the angle between E and the wire
    w = {"kind": "wire", "length": 0.12, "radius": 0.001}
    s = [0.0, 1.0, 0.0]
    for a in (0.0, 30.0, 60.0):
        e = [np.cos(np.deg2rad(a)), 0.0, np.sin(np.deg2rad(a))]
        r, r0 = ev(w, s, 77e9, e, e), ev(w, s, 77e9)
        assert abs(r.m) ** 2 == pytest.approx(np.cos(np.deg2rad(a)) ** 4 * abs(r0.m) ** 2, rel=1e-12)


def test_two_sphere_scintillation():
    f = 77e9
    k = 2 * np.pi * f / C0
    for yaw in np.linspace(0, np.pi / 2, 31):
        x = np.array([np.cos(yaw), -np.sin(yaw), 0.0])             # body x rotated by yaw
        prims = [{"kind": "sphere", "radius": 0.05, "material": "pec", "c": list(-0.15 * x)},
                 {"kind": "sphere", "radius": 0.05, "material": "pec", "c": list(0.15 * x)}]
        s = np.array([0.0, -1.0, 0.0])                             # radar along −y of the frame
        sig = ev(prims[0], s, f).sigma
        delta = 0.3 * float(x @ s)
        ref = abs(np.sqrt(sig) + np.sqrt(sig) * np.exp(2j * k * delta)) ** 2
        assert coherent_rcs(prims, s, f) == pytest.approx(ref, rel=1e-9)


def test_all_kinds_evaluate():
    specs = {"iso": {"rcs": 1}, "line": {"rcs": 1, "seg": [0.1, 0, 0]}, "sphere": {"radius": 0.1},
             "ellipsoid": {"semiAxes": [0.1, 0.2, 0.3]}, "plate": {"a": 0.1, "b": 0.1},
             "curvedPanel": {"a": 1, "b": 0.5, "rho1": 3, "rho2": 1.5}, "cylinder": {"radius": 0.05, "length": 0.5},
             "wire": {"length": 0.1, "radius": 0.001}, "blade": {"length": 0.1, "chord": 0.02, "edgeRadius": 0.001},
             "dihedral": {"a": 0.1, "b": 0.1}, "trihedral": {"a": 0.1}}
    assert set(specs) == set(PRIMITIVE_KINDS)
    s = np.array([0.1, 0.2, 0.97])
    s /= np.linalg.norm(s)
    for kind, d in specs.items():
        r = ev(dict(d, kind=kind, material="pec"), s, 77e9)
        assert r.visible and r.sigma > 0 and np.isfinite(r.m), kind
    # PEC co-pol single bounce: m = 1
    assert ev({"kind": "sphere", "radius": 0.1}, s, 77e9).m == pytest.approx(1.0, abs=1e-12)
    # hidden → σ = m = q = 0
    h = ev({"kind": "trihedral", "a": 0.1}, -Z, 77e9)
    assert (h.sigma, h.m, h.visible) == (0.0, 0j, False) and not h.q.any()
