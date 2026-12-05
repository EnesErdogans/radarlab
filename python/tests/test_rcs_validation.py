"""Class-mean RCS validation (3d.md §2.8 validation targets; §7 rows S8-F1, S8-F10).

σ(aspect) = |Σ a_i·exp(−j2k·R_i)|² from the 3-D samples (far field, static snapshot); the mean is
the linear mean over azimuth (Ezuma et al. convention), quoted in dBsm."""
import numpy as np
import pytest

from radarlab.geom import MountPose
from radarlab.targets import from_spec

C = 299792458.0


def rcs_curve(cls, f, R=30.0, h=0.6, n=360, params=None):
    out = []
    k = 2 * np.pi * f / C
    for az in np.arange(n) * 360.0 / n:
        spec = {"class": cls, "seed": 0, "trajectory": {"type": "cv", "p0": [0, 0, 0]},
                "attitude": {"mode": "fixed", "yaw0": float(np.deg2rad(az))}}
        if params:
            spec["params"] = params
        s = from_spec(spec).samples(np.array([0.0]), MountPose([0, R, h], yaw=np.pi), f)
        out.append(abs(np.sum(s.amp[:, 0] * np.exp(-2j * k * np.linalg.norm(s.pos[:, 0], axis=-1)))) ** 2)
    return np.array(out)


def db(x):
    return 10 * np.log10(x)


def test_car_aspect_quick():
    c = rcs_curve("car", 77e9, n=72)          # 5° steps: side (90°) and quarter (45°) samples
    assert db(c[18]) - db(c[9]) >= 15


@pytest.mark.slow
def test_car_aspect():
    c = rcs_curve("car", 77e9, n=1440)
    assert db(c[360]) - db(c[180]) >= 15     # side broadside vs 45° quarter
    assert db(c.mean()) == pytest.approx(10.0, abs=3.0)


@pytest.mark.slow
def test_class_means():
    drone = rcs_curve("drone", 25e9, h=0.0, n=720)
    assert db(drone.mean()) == pytest.approx(-12.4, abs=3.0)
    ped = rcs_curve("pedestrian", 77e9, h=1.0, n=360)
    assert -10 <= db(ped.mean()) <= 0
    assert ped[np.r_[0:20, 340:360]].mean() > ped[70:110].mean()        # front > side
    bird = rcs_curve("bird", 77e9, h=0.0, n=360)
    assert -30 <= db(bird.mean()) <= -20


@pytest.mark.slow
def test_blade_material_flash_difference():
    """Carbon vs ABS blade face flash at 77 GHz: 7–10 dB (S8 R7)."""
    from radarlab.em.primitives import evaluate_primitive
    spec = {"kind": "blade", "length": 0.12, "chord": 0.015, "edgeRadius": 0.001}
    a = evaluate_primitive(dict(spec, material="cfrp"), [0, 0, 1], 77e9)
    b = evaluate_primitive(dict(spec, material="abs_2mm"), [0, 0, 1], 77e9)
    d = db(a.sigma * abs(a.m) ** 2) - db(b.sigma * abs(b.m) ** 2)
    assert 7 <= d <= 10
