"""3-D drone micro-Doppler (3d.md §2.8; §7 rows S2-F1, S8-F7; S2 brief §2, R7)."""
import numpy as np
import pytest

import radarlab as rl
from radarlab import dsp
from radarlab.geom import MountPose
from radarlab.rng import mulberry32
from radarlab.scene3d import Scene3D
from radarlab.targets import from_spec

C = 299792458.0


def test_beta_tilt():
    dr = from_spec({"class": "drone", "trajectory": {"type": "cv", "p0": [0, 30, 30], "v0": [0, -10, 0]}})
    m = MountPose([0, 0, 1])
    t = np.array([0.0, 0.0011])
    p, v, R, w = dr.body_state(t)
    n = R[0][:, 2]
    s = (m.position - p[0]) / np.linalg.norm(m.position - p[0])
    beta = np.rad2deg(np.arcsin(abs(s @ n)))
    assert beta == pytest.approx(24.39, abs=0.01)
    assert np.rad2deg(np.arcsin(abs(s[2]))) == pytest.approx(44.03, abs=0.01)
    np.testing.assert_allclose(w, 0, atol=1e-12)
    om = dr.omega(t)[:, 0]
    L, rc = 0.12, 0.07
    for pr in dr.primitives_world(t):
        if not pr.spec["name"].startswith("blade"):
            continue
        k = int(pr.spec["name"][5])
        v_tip = (pr.v - v) * L / rc                    # tip velocity relative to the body
        assert np.linalg.norm(v_tip, axis=1) == pytest.approx(om[k] * L, rel=1e-9)
        np.testing.assert_allclose(v_tip @ n, 0, atol=1e-9)
    # max over the blade angle of ŝ·v_tip = Ω·L·cos β (tip velocity is in the disc plane)
    ang = np.linspace(0, 2 * np.pi, 20001)
    e1 = np.cross(n, [1.0, 0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    vt = np.outer(np.cos(ang), e1) + np.outer(np.sin(ang), e2)
    assert np.max(vt @ s) == pytest.approx(np.cos(np.deg2rad(beta)), rel=1e-7)


def _spread(beta_deg, thr=-25.0, nfr=4):
    cfg = rl.micro_doppler_24ghz()
    spec = {"class": "drone", "seed": 3, "trajectory": {"type": "cv", "p0": [0, 20, 0], "v0": [0, 0, 0]},
            "attitude": {"mode": "fixed", "pitch0": float(np.deg2rad(beta_deg))}, "params": {"bladeMaterial": "cfrp"}}
    sc = Scene3D([spec])
    frames = [dsp.range_fft(rl.synthesize_cube(cfg, sc, i * cfg.frame_period, noise=False)) for i in range(nfr)]
    rb = int(round(20 / cfg.range_resolution))
    y = sum(dsp.slow_time(frames, b, 0, cfg) for b in (rb - 1, rb, rb + 1))
    sp = dsp.spectrogram(y, 1 / cfg.te, cfg.wavelength, nperseg=64, noverlap=48)
    lo, hi = dsp.doppler_extent(sp, thr)
    return hi, -lo, sp.velocity[1] - sp.velocity[0]


def test_beta_sweep_spectrogram():
    """Fixed attitude β = 0/30/60/90° (horizontal LOS): tip extent ∝ cos β within ±1 Doppler bin."""
    vt = 2 * np.pi * 6000 / 60 * 0.12
    for b in (0, 30, 60, 90):
        hi, lo, dv = _spread(b)
        assert abs(hi - vt * np.cos(np.deg2rad(b))) <= dv + 1e-9
        assert abs(lo - vt * np.cos(np.deg2rad(b))) <= dv + 1e-9


def test_rotor_phases_seeded_and_rpm():
    dr = from_spec({"class": "drone", "seed": 7, "trajectory": {"type": "cv", "p0": [0, 10, 5]},
                    "params": {"rpmOffsets": [0.0, 0.05, -0.05, 0.1]}})
    np.testing.assert_array_equal(dr.psi0, 2 * np.pi * np.array(mulberry32(7).draws(4)))
    rpm = dr.rpm(0.0)[:, 0]
    np.testing.assert_allclose(rpm, 6000 * np.array([1, 1.05, 0.95, 1.1]), rtol=1e-12)   # hover: |f| = g
    fwd = from_spec({"class": "drone", "trajectory": {"type": "cv", "p0": [0, 10, 5], "v0": [0, 10, 0]}})
    f = np.hypot(3.5, 9.80665)
    np.testing.assert_allclose(fwd.rpm(0.0)[:, 0], 6000 * np.sqrt(f / 9.80665), rtol=1e-12)


def _blade_slow_time(spec, cfg, n, t0=0.0, mount=None):
    """Phase-only slow time Σ a·exp(−j4πR/λ) of the 3-D samples (TX 0) — the range-bin signal."""
    tg = from_spec(spec)
    t = t0 + np.arange(n) * cfg.te
    s = tg.samples(t, mount or MountPose(), cfg.fc)
    R = np.linalg.norm(s.pos, axis=-1)
    return (s.amp * np.exp(-4j * np.pi * R / cfg.wavelength)).sum(0), s


def test_herm_line_spacing_odd_blades():
    """N_b = 3 at 50 Hz: long-window lines every N_b·f_rot = 150 Hz (not the 300 Hz flash rate)."""
    cfg = rl.micro_doppler_24ghz()
    spec = {"class": "drone", "trajectory": {"type": "cv", "p0": [0, 15, 0]}, "attitude": {"mode": "fixed"},
            "params": {"nRotors": 1, "nBlades": 3, "rpmHover": 3000.0, "bladeMaterial": "pec", "psi0": [0.3]}}
    y, _ = _blade_slow_time(spec, cfg, 10000)
    Y = np.abs(np.fft.fftshift(np.fft.fft(y * np.hanning(y.size)))) ** 2
    f = np.fft.fftshift(np.fft.fftfreq(y.size, cfg.te))
    df = f[1] - f[0]
    for kk in (1, 2, 3):
        i = int(round(kk * 150 / df)) + y.size // 2
        j = int(round(kk * 75 / df)) + y.size // 2 if kk % 2 else None
        assert Y[i - 2:i + 3].max() > 1e3 * np.median(Y)
        if j is not None:
            assert Y[j - 2:j + 3].max() < 1e-4 * Y[i - 2:i + 3].max()


def _flash_width(beta_deg):
    cfg = rl.micro_doppler_24ghz().replace(chirp_period=2e-6, idle_time=0.5e-6, adc_start_time=0.2e-6,
                                          n_samples=4, fs=4e6, frame_period=1.0)
    spec = {"class": "drone", "trajectory": {"type": "cv", "p0": [0, 15, 0]},
            "attitude": {"mode": "fixed", "pitch0": float(np.deg2rad(beta_deg))},
            "params": {"nRotors": 1, "nBlades": 2, "rpmHover": 3000.0, "bladeMaterial": "pec", "psi0": [0.0]}}
    tg = from_spec(spec)
    t = np.arange(10000) * cfg.te                  # 20 ms = one rotation
    s = tg.samples(t, MountPose(), cfg.fc)
    a = np.abs(s.amp[[s.names.index("blade0_0")]][0]) ** 2
    i = np.argmax(a)
    half = a > a[i] / 2
    l = i
    while l > 0 and half[l - 1]:
        l -= 1
    r = i
    while r < a.size - 1 and half[r + 1]:
        r += 1
    return (r - l + 1) * cfg.te


def test_flash_duration_vs_beta():
    """Flash duration ∝ 1/cos β (S2 brief §2.2): β = 60° doubles the 3-dB flash width."""
    w0, w60 = _flash_width(0.0), _flash_width(60.0)
    assert w60 / w0 == pytest.approx(2.0, rel=0.06)
    lam = C / 24e9
    assert w0 == pytest.approx(0.6 * lam / (2 * np.pi * 50 * 0.10), rel=0.35)


def test_aliasing_wrap():
    """PRF < 2·f_tip: the blade band wraps over the whole Doppler axis (no silent low-pass)."""
    base = rl.micro_doppler_24ghz()
    cfg = base.replace(chirp_period=1 / 4250, idle_time=1 / 4250 - 16e-6, frame_period=base.n_chirps / 4250)
    chk = dsp.blade_alias_check(cfg, 2 * np.pi * 100 * 0.12)
    assert chk["aliased"] and chk["foldFactor"] > 5
    spec = {"class": "drone", "trajectory": {"type": "cv", "p0": [0, 15, 0]}, "attitude": {"mode": "fixed"},
            "params": {"nRotors": 1, "rpmHover": 6000.0, "bladeMaterial": "pec", "hullSemiAxes": [0.001, 0.001, 0.001],
                       "coreSemiAxes": [0.001, 0.001, 0.001], "cameraRadius": 0.001, "motorRadius": 0.0001, "armRadius": 0.0001}}
    y, _ = _blade_slow_time(spec, cfg, 4096)
    Y = np.abs(np.fft.fft(y * np.hanning(y.size))) ** 2
    Yb = Y.reshape(64, -1).sum(1)                   # 64 coarse Doppler bands
    assert np.all(Yb > 10 ** -4.5 * Yb.max())        # folded HERM lines everywhere on the axis
    f = np.abs(np.fft.fftfreq(y.size, cfg.te))
    Yn = Y.copy()
    Yn[0] = 0                                        # without the DC (static parts) line
    assert Yn[f > 0.25 / cfg.te].sum() > 0.2 * Yn.sum()
    assert not dsp.blade_alias_check(rl.micro_doppler_24ghz(), 75.4)["aliased"]
