"""G1 frames (docs/design/3d.md §1, §7 rows S1-F3/S1-F4)."""
import numpy as np
import pytest

from radarlab.geom import MountPose, attitude_from_spec, omega_world, rot_zxy, trajectory_from_spec
from radarlab.golden_3d import case_frames
from radarlab.rng import mulberry32
from radarlab.targets import from_spec

from _golden3d import compare, fresh, load

d2r = np.deg2rad


def test_rotzxy_golden_and_columns():
    R = rot_zxy(d2r(30), d2r(10), d2r(-5))
    np.testing.assert_allclose(R, [[0.855162697712, 0.492403876506, -0.161972784268],
                                   [-0.511204155008, 0.852868531952, -0.106233606300],
                                   [0.085831651177, 0.173648177667, 0.981060262190]], atol=1e-12)
    np.testing.assert_allclose(R @ R.T, np.eye(3), atol=1e-15)
    # yaw positive towards +x: forward column of yaw 90° is +x
    np.testing.assert_allclose(rot_zxy(np.pi / 2, 0, 0)[:, 1], [1, 0, 0], atol=1e-15)


def test_mount_transform():
    m = MountPose([2, -1, 1.5], d2r(20), d2r(10), 0)
    o = m.observables(np.array([10, 30, 20.0]), np.array([1, -4, 0.5]))
    np.testing.assert_allclose(o["p"], [-3.085083476808, 34.594997927854, 12.685360787652], atol=1e-11)
    assert o["R"] == pytest.approx(36.976343788969, abs=1e-11)
    assert np.rad2deg(o["theta"]) == pytest.approx(-5.095994371670, abs=1e-11)
    assert np.rad2deg(o["phi"]) == pytest.approx(20.063838639740, abs=1e-11)
    assert o["vr"] == pytest.approx(-2.886980946771, abs=1e-11)


@pytest.mark.parametrize("pitch,phi", [(10.0, 3.134022306396), (-10.0, 23.134022306396)])
def test_tilted_mount_height(pitch, phi):
    m = MountPose([0, 0, 1], 0, d2r(pitch), 0)
    o = m.observables(np.array([0, 30, 8.0]), np.zeros(3))
    assert np.rad2deg(o["phi"]) == pytest.approx(phi, abs=1e-11)
    np.testing.assert_allclose(m.to_world(o["p"]), [0, 30, 8], atol=1e-12)


def test_rng_golden_and_seed7():
    assert mulberry32(0).draws(3) == [0.26642920868471265, 0.0003297457005828619, 0.2232720274478197]
    assert mulberry32(12345).next() == 0.9797282677609473


def test_omega_cross_r():
    """Car on a CT, ω = 0.2 rad/s: v_W of a body point equals the central difference of p_W."""
    car = from_spec({"class": "custom", "trajectory": {"type": "ct", "p0": [0, 0, 0], "speed": 8.0, "heading0": 0.3,
                                                       "turnRate": 0.2}, "attitude": {"mode": "ground"},
                     "primitives": [{"kind": "iso", "rcs": 1.0, "c": [0.9, 2.25, 0.5]}]})
    t = np.array([0.0, 1.3, 4.0])
    h = 1e-6
    pw = car.primitives_world(t)[0]
    d = (car.primitives_world(t + h)[0].c - car.primitives_world(t - h)[0].c) / (2 * h)
    np.testing.assert_allclose(pw.v, d, rtol=1e-6)


def test_omega_euler_rates_match_matrix_derivative():
    psi, th, ph = 0.4, -0.2, 0.3
    rates = np.array([0.7, -0.3, 1.1])
    h = 1e-6
    Rd = (rot_zxy(*(np.array([psi, th, ph]) + h * rates)) - rot_zxy(*(np.array([psi, th, ph]) - h * rates))) / (2 * h)
    W = Rd @ rot_zxy(psi, th, ph).T
    w = omega_world(psi, th, *rates)
    np.testing.assert_allclose([W[2, 1], W[0, 2], W[1, 0]], w, atol=1e-8)


def test_waypoints_velocity_consistent():
    w = trajectory_from_spec({"type": "waypoints", "points": [[0, 0, 0], [0, 20, 2], [20, 20, 2], [20, 0, 0]],
                              "speeds": [2, 3, 4]})
    t = np.linspace(0.05, 21, 900)
    t = t[np.min(np.abs(t[:, None] - w.t_st[None]), 1) > 1e-3]
    h = 1e-6
    p, v, a = w.state(t)
    np.testing.assert_allclose((w.state(t + h)[0] - w.state(t - h)[0]) / (2 * h), v, atol=1e-6)
    assert np.all(w.state(30.0)[1] == 0)


def test_golden_frames():
    compare(load("frames"), fresh(case_frames()), rel=1e-12, abs_=1e-12)
