"""3-D synthesis (3d.md §1.8, §2.6; §7 row S1-F9) and golden M4."""
import numpy as np
import pytest

import radarlab as rl
from radarlab.golden_3d import case_microdoppler_drone, case_scene3d_cube
from radarlab.scene3d import Scene3D

from _golden3d import compare, fresh, load

C = 299792458.0


def test_exact_path_3d():
    """Mounted radar (h 1.2 m, pitch 5°), point climbing 2 m/s while moving 5 m/s at 35° azimuth:
    the synthesiser phase agrees with an independent bistatic retarded-time model (< 0.05 rad)."""
    # slope/ADC chosen so that the documented λ_c approximation of the element term (S1-F7, out of scope:
    # 2π·d·u·S·t_f/c) stays below 0.04 rad; everything else (mount, elevation, TDM, retarded time) is exact
    cfg = rl.awr1843_like().replace(n_chirps=16, slope=15e12, n_samples=128,
                                    mount={"position": [0, 0, 1.2], "pitch": float(np.deg2rad(5))})
    az = np.deg2rad(35)
    p0 = np.array([12 * np.sin(az), 12 * np.cos(az), 2.0])
    v = np.array([5 * np.sin(az), 5 * np.cos(az), 2.0])
    sc = Scene3D([{"class": "point", "trajectory": {"type": "cv", "p0": p0.tolist(), "v0": v.tolist()}}])
    cube = rl.synthesize_cube(cfg, sc, 0.0, noise=False)
    m = cfg.mount_pose
    lam = cfg.wavelength
    tm = cfg.chirp_start_times(0.0)
    tf = cfg.fast_times()
    txz = cfg.tx_pos_z if cfg.tx_pos_z is not None else np.zeros(cfg.n_tx)
    worst = 0.0
    for t in range(cfg.n_tx):
        Et = m.to_world(np.array([cfg.tx_pos[t] * lam, 0, txz[t] * lam]))
        for r in range(cfg.n_rx):
            Er = m.to_world(np.array([cfg.rx_pos[r] * lam, 0, 0.0]))
            k = t * cfg.n_rx + r
            for mm in (0, 7, 15):
                ta = tm[t, mm] + tf
                ts = ta.copy()
                for _ in range(6):                       # retarded reflection time
                    ts = ta - np.linalg.norm(p0 + np.outer(ts, v) - Er, axis=1) / C
                P = p0 + np.outer(ts, v)
                tt = ts.copy()
                for _ in range(6):                       # emission time
                    tt = ts - np.linalg.norm(p0 + np.outer(ts, v) - Et, axis=1) / C
                tau = ta - tt
                psi = 2 * np.pi * (cfg.fc * tau + cfg.slope * tau * tf - 0.5 * cfg.slope * tau ** 2)
                d = np.angle(cube[k, mm] * np.exp(-1j * psi))
                worst = max(worst, np.max(np.abs(d - d.mean())), abs(d.mean()))
    assert worst < 0.05


def test_legacy_scene_through_scene3d_identity():
    cfg = rl.micro_doppler_24ghz()
    sc = rl.Scene([rl.PointTarget((2, 10, 0.5), (0, 1, 0), rcs=2.0)])
    a = rl.synthesize_cube(cfg, sc, noise=False)
    b = rl.synthesize_cube(cfg, Scene3D(sc.targets), noise=False)
    np.testing.assert_allclose(b, a, atol=1e-12 * np.abs(a).max())


def test_occlusion_constant_within_frame():
    cfg = rl.micro_doppler_24ghz()
    sc = Scene3D([{"class": "car", "trajectory": {"type": "cv", "p0": [0, 20, 0], "v0": [3, 0, 0]}}], mount={"position": [0, 0, 0.6]})
    s = sc.samples(cfg, cfg.chirp_start_times(0.0).reshape(-1), t_occ=0.0026)
    zero = np.all(s.amp == 0, axis=1)
    assert zero.any() and not zero.all()


def test_golden_scene3d_cube():
    st, fr = load("scene3d_cube"), fresh(case_scene3d_cube())
    mx = np.max(np.abs(np.array(st["cube"]["re"])))
    np.testing.assert_allclose(fr["cube"]["re"], st["cube"]["re"], atol=1e-9 * mx)
    np.testing.assert_allclose(fr["cube"]["im"], st["cube"]["im"], atol=1e-9 * mx)
    compare(st["samples"], fr["samples"], rel=1e-10, abs_=1e-12)


def test_golden_microdoppler_drone_v3():
    st, fr = load("microdoppler_drone"), fresh(case_microdoppler_drone())
    mx = np.max(np.abs(np.array(st["cube"]["re"])))
    np.testing.assert_allclose(fr["cube"]["re"], st["cube"]["re"], atol=1e-9 * mx)
    np.testing.assert_allclose(fr["slowTime"]["re"], st["slowTime"]["re"], atol=1e-9 * mx)
    compare(st["microDoppler"], fr["microDoppler"], rel=1e-10, abs_=1e-12)
    assert st["conventionVersion"] == 3 and len(set(np.round(st["microDoppler"]["rpm"], 6))) == 4
