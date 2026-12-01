"""Golden vectors of G1 (conventionVersion 3, docs/design/3d.md §6.4): frames.json (M2),
targets3d.json (M3), scene3d_cube.json and microdoppler_drone.json (M4).

Written by ``python/scripts/export_golden.py``. Every input is stored in the files.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from .geom import (MountPose, attitude_from_spec, euler_from_matrix, omega_world, rot_zxy,
                   trajectory_from_spec)
from .rng import mulberry32

CONVENTION_VERSION_3 = 3
GOLDEN_SET = 2
FRAME_TIMES = [0.0, 0.37, 1.0, 2.5, 3.0, 7.3, 12.0]


def _l(a) -> Any:
    a = np.asarray(a, float)
    return [float(x) for x in a] if a.ndim == 1 else [_l(x) for x in a] if a.ndim > 1 else float(a)


TRAJ_CASES = [
    {"type": "cv", "p0": [1.0, 2.0, 3.0], "v0": [0.5, -1.2, 0.3]},
    {"type": "ca", "p0": [0.0, 10.0, 1.0], "v0": [0.0, 2.0, 0.0], "a": [0.0, 0.5, 0.0]},
    {"type": "ca", "p0": [0.0, 10.0, 1.0], "v0": [1.0, 2.0, 0.0], "a": [0.3, -0.2, 0.1]},
    {"type": "ct", "p0": [0.0, 0.0, 0.0], "speed": 10.0, "heading0": 0.0, "turnRate": 0.2},
    {"type": "ct", "p0": [5.0, -3.0, 20.0], "speed": 7.0, "heading0": 1.2, "turnRate": -0.35, "climbRate": 1.5},
    {"type": "ct", "p0": [0.0, 0.0, 2.0], "speed": 4.0, "heading0": -0.5, "turnRate": 0.0},
    {"type": "waypoints", "points": [[0, 0, 1], [0, 20, 3], [15, 25, 3], [30, 5, 10]], "speeds": [4.0, 6.0, 3.0],
     "turnRadius": 3.0},
]

ATT_CASES = [
    ({"mode": "fixed", "yaw0": 0.3, "pitch0": -0.1, "roll0": 0.05, "yawRate": 0.2, "pitchRate": 0.01, "rollRate": -0.03}, 0),
    ({"mode": "ground"}, 3),
    ({"mode": "ground"}, 6),
    ({"mode": "path"}, 3),
    ({"mode": "path"}, 4),
    ({"mode": "path"}, 6),
    ({"mode": "multirotor"}, 0),
    ({"mode": "multirotor"}, 2),
    ({"mode": "multirotor"}, 4),
    ({"mode": "multirotor", "yawMode": "fixed", "yaw0": 0.4}, 3),
    ({"mode": "multirotor", "drag": [0.2, 0.05], "pitch0": 0.02, "roll0": -0.01}, 6),
]

MOUNT_CASES = [
    ({"position": [2.0, -1.0, 1.5], "yaw": float(np.deg2rad(20)), "pitch": float(np.deg2rad(10)), "roll": 0.0},
     [10.0, 30.0, 20.0], [1.0, -4.0, 0.5]),
    ({"position": [0.0, 0.0, 1.0], "yaw": 0.0, "pitch": float(np.deg2rad(10)), "roll": 0.0}, [0.0, 30.0, 8.0], [0.0, 0.0, 0.0]),
    ({"position": [0.0, 0.0, 1.0], "yaw": 0.0, "pitch": float(np.deg2rad(-10)), "roll": 0.0}, [0.0, 30.0, 8.0], [0.0, 0.0, 0.0]),
    ({"position": [-3.0, 4.0, 0.5], "yaw": float(np.deg2rad(-35)), "pitch": float(np.deg2rad(4)), "roll": float(np.deg2rad(7))},
     [-12.0, 25.0, 1.2], [3.0, -2.0, 0.1]),
    ({"position": [0.0, 0.0, 0.0], "yaw": 0.0, "pitch": 0.0, "roll": 0.0}, [5.0, 17.0, -1.0], [0.2, -6.0, 0.0]),
]

ROT_CASES = [(30, 10, -5), (0, 0, 0), (-120, 45, 30), (179, -80, 170), (90, 0, 90), (-10, 3, -60)]


def case_frames() -> dict[str, Any]:
    rng = {str(s): mulberry32(s).draws(5) for s in (0, 1, 12345, 7)}
    rots = []
    for y, p, r in ROT_CASES:
        R = rot_zxy(*np.deg2rad([y, p, r]))
        rots.append({"yawDeg": y, "pitchDeg": p, "rollDeg": r, "R": _l(R),
                     "euler": [float(x) for x in euler_from_matrix(R)]})
    omegas = []
    for (y, p, r), rates in zip(ROT_CASES, [(0.1, 0.2, 0.3), (1, 0, 0), (0, 1, 0), (0, 0, 1), (-0.4, 0.25, 0.9), (2, -1, 0.5)]):
        omegas.append({"yaw": float(np.deg2rad(y)), "pitch": float(np.deg2rad(p)), "rates": list(map(float, rates)),
                       "omega": _l(omega_world(np.deg2rad(y), np.deg2rad(p), *rates))})
    mounts = []
    for m, pw, vw in MOUNT_CASES:
        mp = MountPose.from_dict(m)
        o = mp.observables(np.array(pw), np.array(vw))
        s_w = -(mp.R @ o["u"])
        mounts.append({"mount": m, "pW": pw, "vW": vw, "R_WM": _l(mp.R), "p": _l(o["p"]), "v": _l(o["v"]),
                       "R": float(o["R"]), "theta": float(o["theta"]), "phi": float(o["phi"]), "vr": float(o["vr"]),
                       "u": _l(o["u"]), "sW": _l(s_w)})
    t = np.array(FRAME_TIMES)
    trajs = []
    for spec in TRAJ_CASES:
        tr = trajectory_from_spec(spec)
        p, v, a = tr.state(t)
        s = tr.distance(t)
        trajs.append({"spec": spec, "p": _l(p), "v": _l(v), "a": _l(a), "s": None if s is None else _l(s)})
    atts = []
    for aspec, ti in ATT_CASES:
        att = attitude_from_spec(aspec)
        tr = trajectory_from_spec(TRAJ_CASES[ti])
        R, w, ang = att.pose(tr, t)
        rates = att.angle_rates(tr, t)
        atts.append({"attitude": aspec, "trajectory": ti, "yaw": _l(ang[0]), "pitch": _l(ang[1]), "roll": _l(ang[2]),
                     "rates": _l(np.stack(rates, -1)), "R_WB": _l(R), "omegaW": _l(w)})
    return {"name": "frames", "goldenSet": GOLDEN_SET, "conventionVersion": CONVENTION_VERSION_3,
            "description": "G1 M2 (docs/design/3d.md §1-2.3): mulberry32 draws, rotZXY = Rz(-yaw)Rx(pitch)Ry(roll) "
                           "(+ Euler extraction), Euler-rate angular velocity, mount transforms and radar observables, "
                           "trajectories (cv/ca/ct/waypoints: p, v, a, 3-D travelled distance s or null) and attitude "
                           "modes sampled at `times`. Derived-mode Euler rates are central differences "
                           "wrap(x(t+h)-x(t-h))/(2h), h = 1e-4 s, of the angle function (path-mode roll uses the "
                           "same difference for the yaw rate).",
            "times": FRAME_TIMES, "rng": rng, "rotations": rots, "omega": omegas, "mounts": mounts,
            "trajectories": trajs, "attitudes": atts, "g": 9.80665, "hDiff": 1e-4,
            "tolerances": {"abs": 1e-12, "rel": 1e-12, "ratesAbs": 1e-7, "note": "rates and anything derived from "
                           "them (path roll, omegaW) are finite differences: compare with ratesAbs"}}


ALL_3D_CASES = {"frames": case_frames}
