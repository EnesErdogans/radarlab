"""G1b fluctuation (docs/design/3d.md §4, §7 rows S8-F4/S4-F1 and S8-F5)."""
import numpy as np
import pytest
import scipy.stats

import radarlab as rl
from radarlab import dsp, metrics
from radarlab import impairments as imp
from radarlab.golden import tiny_config
from radarlab.scene import Scene


def test_doppler_coherence():
    cfg = rl.automotive_77ghz()
    tg = rl.PointTarget((0.0, 20.0, 0.0), (0.0, 5.0, 0.0))
    rng = np.random.default_rng(11)
    for model in (1, 3):
        for fr in range(50):
            c = rl.synthesize_cube(cfg, [tg], t_frame=fr * cfg.frame_period, noise=False, swerling=model, rng=rng)
            P = dsp.rd_power(dsp.doppler_fft(dsp.range_fft(c)))
            r, d = np.unravel_index(np.argmax(P), P.shape)
            row = P[r]
            idx = (d + np.arange(-1, 2)) % row.size
            assert row[idx].sum() >= 0.9 * row.sum(), (model, fr)
    for model in (2, 4):
        with pytest.raises(ValueError):
            rl.synthesize_cube(cfg, [tg], noise=False, swerling=model)
        with pytest.raises(ValueError):
            imp.swerling_gains(model, 1, 1, 4, rng)


def _ten_scatterer_target():
    sc = Scene([rl.PointTarget((0.3 * i, 15.0 + 0.2 * i, 0.0), (0.0, 1.0, 0.0), rcs=0.1 + 0.05 * i)
                for i in range(10)])

    def fn(t):
        s = sc.scatterers(t)
        s.label = np.zeros_like(s.label)                         # one target, 10 primitives
        return s
    return fn


def test_per_target_gain():
    cfg = tiny_config()
    fn = _ten_scatterer_target()
    ref = rl.synthesize_cube(cfg, fn, noise=False)
    for seed in range(3):
        c = rl.synthesize_cube(cfg, fn, noise=False, swerling=1, rng=seed)
        g = imp.swerling_gains(1, 10, cfg.n_tx, cfg.n_chirps, np.random.default_rng(seed), np.zeros(10, int))
        assert np.all(g == g[0, 0, 0])                           # identical on all primitives
        np.testing.assert_allclose(c, g[0, 0, 0] * ref, rtol=1e-12, atol=1e-12 * np.abs(ref).max())
    # total σ over 2000 frames is exponential (Swerling 1)
    rng = np.random.default_rng(5)
    p = np.array([abs(imp.swerling_gains(1, 10, 1, 1, rng, np.zeros(10, int))[0, 0, 0]) ** 2 for _ in range(2000)])
    assert scipy.stats.kstest(p, "expon").pvalue > 0.01
    # labels ascending = draw order; distinct labels keep the Rev 1 per-scatterer draws
    a = imp.swerling_gains(1, 3, 1, 2, np.random.default_rng(9), np.array([5, 2, 5]))
    b = imp.swerling_gains(1, 2, 1, 2, np.random.default_rng(9))
    assert a[1, 0, 0] == b[0, 0, 0] and a[0, 0, 0] == a[2, 0, 0] == b[1, 0, 0]


def test_pd_swerling4():
    pfa = 1e-4
    for snr in (0.5, 3.0, 20.0):
        assert metrics.pd_swerling(4, snr, pfa, 1) == pytest.approx(metrics.pd_swerling(3, snr, pfa, 1), rel=1e-12)
    # Monte Carlo: K = 4 channels, independent χ²₄/4 power per channel
    rng = np.random.default_rng(3)
    K, n, snr = 4, 200000, 4.0
    T = metrics.threshold_noncoherent(pfa, K)
    g = rng.chisquare(4, (n, K)) / 4
    x = np.sqrt(snr * g) + (rng.standard_normal((n, K)) + 1j * rng.standard_normal((n, K))) / np.sqrt(2)
    pd_mc = np.mean(np.sum(np.abs(x) ** 2, 1) > T)
    assert pd_mc == pytest.approx(float(metrics.pd_swerling(4, snr, pfa, K)), abs=0.005)
