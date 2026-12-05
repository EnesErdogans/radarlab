import numpy as np
import pytest

import radarlab as rl
from radarlab import dsp


def _spec(target, n_frames=8, snr_ref_db=60.0, seed=0):
    cfg = rl.micro_doppler_24ghz()
    rng = np.random.default_rng(seed)
    frames = [dsp.range_fft(rl.synthesize_cube(cfg, target, t_frame=i * cfg.frame_period, rng=rng,
                                               snr_ref_db=snr_ref_db)) for i in range(n_frames)]
    R = float(np.linalg.norm(target.center([0.0])[0]))
    rb = int(round(R / cfg.range_resolution))
    y = dsp.slow_time(frames, rb, channels=0, cfg=cfg)
    return cfg, dsp.spectrogram(y, 1 / cfg.te, cfg.wavelength, nperseg=128)


def test_blade_tip_doppler_extent():
    """Max micro-Doppler = 2·v_tip/λ = 4π·f_rot·L/λ, within one spectrogram bin."""
    L, rpm = 0.12, 6000.0
    dr = rl.Drone((0, 15, 0), n_rotors=1, n_blades=2, rpm=rpm, blade_length=L,
                  rotor_offsets=[[0, 0, 0]], body_rcs=0.0, blade_rcs=0.05)
    cfg, sp = _spec(dr, snr_ref_db=80.0)
    f_rot = rpm / 60
    f_max = 4 * np.pi * f_rot * L / cfg.wavelength
    df = sp.freq[1] - sp.freq[0]
    vlo, vhi = dsp.doppler_extent(sp, threshold_db=-10.0)
    to_f = 2 / cfg.wavelength
    assert abs(vhi * to_f - f_max) <= df
    assert abs(-vlo * to_f - f_max) <= df


def test_drone_vs_bird_spread_3d():
    """S2-F9: 3-D drone vs bird seen at a non-trivial aspect (45° azimuth of the flight path, 15°
    elevation). The bird's spectrogram extent matches its analytic wing radial velocities within one
    bin, and the drone's blade extent is several times larger."""
    from radarlab.scene3d import Scene3D
    from radarlab.targets import from_spec
    cfg = rl.micro_doppler_24ghz()
    h = 1.0
    el = np.deg2rad(15)
    p0 = [0.0, 20 * np.cos(el), h + 20 * np.sin(el)]
    v = [4 * np.sin(np.pi / 4), -4 * np.cos(np.pi / 4), 0.0]
    bird = {"class": "bird", "seed": 3, "trajectory": {"type": "cv", "p0": p0, "v0": v}, "params": {"mass": 0.6}}
    drone = {"class": "drone", "seed": 3, "trajectory": {"type": "cv", "p0": p0, "v0": v}}
    mount = {"position": [0, 0, h]}
    out = {}
    for name, spec in (("bird", bird), ("drone", drone)):
        n_fr = 40 if name == "bird" else 4
        sc = Scene3D([spec], mount=mount)
        frames = [dsp.range_fft(rl.synthesize_cube(cfg, sc, i * cfg.frame_period, noise=False)) for i in range(n_fr)]
        rb = int(round(20 / cfg.range_resolution))
        y = sum(dsp.slow_time(frames, b, 0, cfg) for b in (rb - 1, rb, rb + 1))
        sp = dsp.spectrogram(y, 1 / cfg.te, cfg.wavelength, nperseg=1024 if name == "bird" else 64,
                             noverlap=768 if name == "bird" else 48)
        out[name] = (sp, dsp.doppler_extent(sp, -40.0))
    tg = from_spec(bird)
    t = np.linspace(0, 40 * cfg.frame_period, 2000)
    s = tg.samples(t, rl.MountPose([0, 0, h]), cfg.fc)
    vr = np.sum(s.pos * s.vel, -1) / np.linalg.norm(s.pos, axis=-1)
    sp, (lo, hi) = out["bird"]
    dv = sp.velocity[1] - sp.velocity[0]
    assert np.ptp(vr) > 2.0                                      # real wing spread at this aspect
    assert lo >= vr.min() - 1.5 * dv and hi <= vr.max() + 1.5 * dv  # no energy beyond the kinematics
    assert hi - lo > 1.0                                         # wing micro-Doppler visible (not ≈ 0)
    wd = np.diff(out["drone"][1])[0]
    assert wd > 5 * (hi - lo)


def test_spectrogram_true_time_axis_with_gaps():
    """S2-F7: a 1 Hz tone-phase modulation sampled in frames with frame_period = 10·M·Te reads 1.0 s
    (±5 %) on the true time axis; concatenating without times warns."""
    cfg = rl.micro_doppler_24ghz().replace(n_chirps=64)
    cfg = cfg.replace(frame_period=10 * cfg.n_chirps * cfg.te)
    n_fr = 200
    t = dsp.slow_time_times(cfg, n_fr)
    # Doppler f_D = 8 kHz·sin(2π·1 Hz·t): phase φ = −(8000/1 Hz)·cos(2πt) (exact on the gapped grid)
    ph = -8000.0 / 1.0 * np.cos(2 * np.pi * t)
    y = np.exp(1j * ph)
    frames = [y[i * cfg.n_chirps:(i + 1) * cfg.n_chirps][None, :, None] for i in range(n_fr)]
    with pytest.warns(dsp.MicroDopplerWarning):
        dsp.slow_time(frames, 0, 0, cfg)
    ys, ts = dsp.slow_time(frames, 0, 0, cfg, return_times=True)
    np.testing.assert_allclose(ts, t)
    sp = dsp.spectrogram(ys, 1 / cfg.te, cfg.wavelength, nperseg=64, noverlap=0, times=ts)
    ok = sp.coverage > 0.99
    f_peak = sp.freq[np.argmax(sp.power, axis=0)]
    tt, ff = sp.times[ok], f_peak[ok]
    # the Doppler track repeats with the true 1 s period
    P = np.arange(0.3, 2.0, 0.001)
    amp = [abs(np.sum((ff - ff.mean()) * np.exp(-2j * np.pi * tt / p))) for p in P]
    period = P[int(np.argmax(amp))]
    assert period == pytest.approx(1.0, rel=0.05)
    assert sp.times[-1] == pytest.approx(t[-1], abs=cfg.frame_period)
    assert np.all(sp.coverage[~ok] < 0.99)


@pytest.mark.parametrize("n_blades", [2, 3, 4, 5])
def test_blade_flash_rate(n_blades):
    """Flash rate N_b·f_rot (even N_b) or 2·N_b·f_rot (odd N_b); fidelity §12.1."""
    from radarlab.validation import _rotor_slow_time, flash_times
    cfg = rl.micro_doppler_24ghz()
    dr = rl.Drone((0, 15, 0), n_rotors=1, n_blades=n_blades, rpm=2400.0, rotor_offsets=[[0, 0, 0]],
                  body_rcs=0.0, blade_rcs=0.05)
    rate = float(dr.flash_rate()[0])
    f_rot = 2400 / 60
    assert rate == pytest.approx(f_rot * n_blades * (1 if n_blades % 2 == 0 else 2))
    y = _rotor_slow_time(dr, cfg, 16, noise=False)
    tf = flash_times(y, cfg.te, 0.5 / rate)
    period = np.polyfit(np.arange(len(tf)), tf, 1)[0]
    assert 1 / period == pytest.approx(rate, rel=0.01)


def test_line_blade_matches_discretised_blade():
    """Analytic sinc line-blade (a) ≈ discretised point blade (b) for L ≪ ΔR."""
    cfg = rl.micro_doppler_24ghz().replace(n_chirps=64)
    kw = dict(n_rotors=1, n_blades=2, rpm=3000.0, rotor_offsets=[[0, 0, 0]], body_rcs=0.0, blade_rcs=0.05,
              random_blade_phase=False)
    a = rl.synthesize_cube(cfg, rl.Drone((0, 15, 0), blade_model="line", **kw), noise=False)
    b = rl.synthesize_cube(cfg, rl.Drone((0, 15, 0), blade_model="points", points_per_blade=200, **kw), noise=False)
    rb = int(round(15 / cfg.range_resolution))
    ya, yb = dsp.range_fft(a)[0, :, rb], dsp.range_fft(b)[0, :, rb]
    corr = np.abs(np.vdot(ya, yb)) / (np.linalg.norm(ya) * np.linalg.norm(yb))
    assert corr > 0.99
    assert np.linalg.norm(ya) == pytest.approx(np.linalg.norm(yb), rel=0.05)
