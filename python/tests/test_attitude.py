"""Attitude modes (3d.md §2.3; §7 rows S1-F4, S2-F1)."""
import numpy as np
import pytest

from radarlab.geom import attitude_from_spec, rot_zxy, trajectory_from_spec


def test_multirotor_pitch_roll():
    att = attitude_from_spec({"mode": "multirotor"})
    tr = trajectory_from_spec({"type": "cv", "p0": [0, 0, 0], "v0": [0, 10, 0]})
    psi, th, ph = (x[0] for x in att.angles(tr, 0.0))
    assert np.rad2deg(th) == pytest.approx(-19.641516761155, abs=1e-12)
    assert ph == pytest.approx(0, abs=1e-15)
    np.testing.assert_allclose(rot_zxy(psi, th, ph)[:, 2], [0, 0.336134100391, 0.941814135886], atol=1e-12)
    crab = attitude_from_spec({"mode": "multirotor", "yawMode": "fixed", "yaw0": 0.0})
    tr2 = trajectory_from_spec({"type": "cv", "p0": [0, 0, 0], "v0": [10, 0, 0]})
    psi, th, ph = (x[0] for x in crab.angles(tr2, 0.0))
    assert th == pytest.approx(0, abs=1e-15)
    assert np.rad2deg(ph) == pytest.approx(19.641516761155, abs=1e-12)


@pytest.mark.parametrize("v,pitch", [(5, 10.1), (10, 19.6), (15, 28.2)])
def test_multirotor_pitch_vs_speed(v, pitch):
    att = attitude_from_spec({"mode": "multirotor"})
    tr = trajectory_from_spec({"type": "cv", "p0": [0, 0, 0], "v0": [0, v, 0]})
    assert -np.rad2deg(att.angles(tr, 0.0)[1][0]) == pytest.approx(pitch, abs=0.05)


def test_ct_heading_bank():
    tr = trajectory_from_spec({"type": "ct", "p0": [0, 0, 0], "speed": 10, "heading0": 0, "turnRate": 0.2})
    p, v, a = tr.state(3.0)
    np.testing.assert_allclose(p[0], [8.733219254516, 28.232123669752, 0], atol=1e-11)
    psi, th, ph = (x[0] for x in attitude_from_spec({"mode": "path"}).angles(tr, 3.0))
    assert np.rad2deg(psi) == pytest.approx(34.377467707849, abs=1e-9)
    assert np.rad2deg(ph) == pytest.approx(11.527008320905, abs=1e-9)


def test_ground_mode_and_vmin():
    att = attitude_from_spec({"mode": "ground", "yaw0": 0.7})
    tr = trajectory_from_spec({"type": "cv", "p0": [0, 0, 0], "v0": [0.05, 0.0, 0]})
    assert att.angles(tr, 0.0)[0][0] == pytest.approx(0.7)
    tr = trajectory_from_spec({"type": "cv", "p0": [0, 0, 0], "v0": [1.0, 1.0, 0.3]})
    psi, th, ph = (x[0] for x in att.angles(tr, 0.0))
    assert psi == pytest.approx(np.pi / 4) and th == 0 and ph == 0


def test_unknown_keys_rejected():
    with pytest.raises(ValueError):
        attitude_from_spec({"mode": "fixed", "bogus": 1})
    with pytest.raises(ValueError):
        trajectory_from_spec({"type": "cv", "p0": [0, 0, 0], "speed": 3})
