"""3-D Boulic/Chen pedestrian (3d.md §2.8; §7 rows S2-F4, S2-F5)."""
import numpy as np
import pytest

from radarlab.geom import MountPose
from radarlab.targets import from_spec
from radarlab.targets.gait import gait_table


def _walker(V, H=1.8, heading=(0, 1, 0), p0=(0, 0, 0), seed=0, phase0=0.0):
    v = np.asarray(heading, float) * V
    return from_spec({"class": "pedestrian", "seed": seed, "trajectory": {"type": "cv", "p0": list(p0), "v0": list(v)},
                      "params": {"height": H, "phase0": phase0}})


def test_stance_no_slip():
    """World speed of the foot contact point (heel → sole → ball) in the middle 80 % of stance < 0.1·V."""
    V, H = 1.4, 1.8
    ped = _walker(V, H)
    cm = gait_table()["contactModel"]
    rv = V / (0.53 * H)
    tc = 1.346 / np.sqrt(rv)
    duty = (0.752 * tc - 0.143) / tc
    t = np.linspace(0, 2 * tc, 4001)
    heel = np.array([0.0, *cm["heelOffset"]])
    ball = np.array([0.0, *cm["ballOffset"]])
    for side, off in (("R", 0.0), ("L", 0.5)):
        ph = np.mod(ped.gait_state(t)[0] + off, 1.0)
        mid = (ph > 0.1 * duty) & (ph < 0.9 * duty)
        speeds = {}
        for name, o in (("heel", heel), ("ankle", np.zeros(3)), ("ball", ball)):
            p, v = ped.foot_point(t, side, o)
            speeds[name] = np.linalg.norm(v + np.array([0, V, 0]), axis=1)       # ground mode, no rotation
        u = ph / duty
        contact = np.where(u < cm["heelRockerEnd"], speeds["heel"],
                           np.where(u < cm["forefootStart"], speeds["ankle"], speeds["ball"]))
        assert contact[mid].max() < 0.1 * V, side
        # and the sole is on the ground during stance
        pz = ped.foot_point(t, side, heel)[0][:, 2]
        assert np.all(pz[mid & (u < cm["forefootStart"])] < 0.01)


@pytest.mark.parametrize("rv", [0.5, 1.5])
def test_cycle_time(rv):
    H = 1.8
    V = rv * 0.53 * H
    ped = _walker(V, H)
    tc = 1.346 / np.sqrt(rv)
    t = np.linspace(0, 3 * tc, 3001)
    p, v = ped.foot_point(t, "R", [0, 0.07, -0.03])
    # the foot's body-frame motion is periodic with T_c: dominant FFT line of the forward velocity
    x = v[:, 1] - v[:, 1].mean()
    X = np.abs(np.fft.rfft(x * np.hanning(x.size), 1 << 16))
    f = np.fft.rfftfreq(1 << 16, t[1] - t[0])
    assert 1 / f[np.argmax(X)] == pytest.approx(tc, rel=0.01)
    np.testing.assert_allclose(ped.foot_point(t[:500] + tc, "R", [0, 0, 0])[0], ped.foot_point(t[:500], "R", [0, 0, 0])[0],
                               atol=1e-9)


def test_foot_peak_and_scaling():
    """RV 1.5 walking straight at the radar: foot |v_r| peak ∈ [2.5, 3.2]·V; arm swing grows with RV."""
    H = 1.8
    V = 1.5 * 0.53 * H
    ped = _walker(V, H, heading=(0, -1, 0), p0=(0, 40, 0))
    m = MountPose([0, 0, 1.0])
    tc = 1.346 / np.sqrt(1.5)
    t = np.linspace(0, 2 * tc, 2001)
    s = ped.samples(t, m, 77e9)
    vr = np.sum(s.pos * s.vel, -1) / np.linalg.norm(s.pos, axis=-1)
    feet = [s.names.index("footR"), s.names.index("footL")]
    peak = np.max(-vr[feet])
    assert 2.5 * V <= peak <= 3.2 * V
    assert np.min(-vr[feet]) > -0.15 * V                 # never moves backwards noticeably
    torso = vr[s.names.index("torso")]
    assert np.mean(-torso) == pytest.approx(V, rel=0.02)

    def arm_amp(rv):
        p = _walker(rv * 0.53 * H, H)
        tt = np.linspace(0, 1.346 / np.sqrt(rv), 801)
        g = p.skeleton(tt)["R"]["upper"][0]
        return np.ptp(g)
    assert arm_amp(0.5) < arm_amp(1.5)


def test_crossing_spread_needs_height():
    """A pedestrian crossing (heading 90°) still has limb micro-Doppler (sagittal motion projects
    through the elevated LOS and the lateral offsets), unlike a planar model."""
    ped = _walker(1.4, heading=(1, 0, 0), p0=(-1, 12, 0))
    t = np.linspace(0, 1.2, 600)
    s = ped.samples(t, MountPose([0, 0, 1.5]), 77e9)
    vr = np.sum(s.pos * s.vel, -1) / np.linalg.norm(s.pos, axis=-1)
    assert np.ptp(vr[s.names.index("footR")]) > 0.3
