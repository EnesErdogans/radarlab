r"""Attitude modes (docs/design/3d.md §2.3) and body pose R_WB(t), ω_W(t).

``{"mode": "fixed"|"ground"|"path"|"multirotor", "yaw0", "pitch0", "roll0", "yawRate", "pitchRate",
"rollRate", "vMin": 0.1, "yawMode": "velocity"|"fixed", "drag": [c1, c2]}`` (rad, rad/s; ``...Deg``
variants accepted).

* fixed: ψ = yaw0 + yawRate·t (likewise θ, φ); rates analytic.
* ground: ψ = atan2(v_x, v_y) if v_h > vMin else yaw0; θ = φ = 0.
* path: ψ as ground; θ = atan2(v_z, v_h); φ = atan(v_h·ψ̇/g), ψ̇ by the central difference.
* multirotor: f = a + (0, 0, g) + (c1 + c2·|v|)·v; n̂ = f/|f|; ψ = atan2(v_x, v_y) (yawMode velocity,
  v_h > vMin) else yaw0; n_h = Rz(ψ)·n̂; φ = asin(n_h.x), θ = atan2(−n_h.y, n_h.z); then pitch0/roll0 added.

Derived modes: every Euler rate is the central difference wrap(x(t+h) − x(t−h))/(2h), h = 1e-4 s, of
the angle function itself (in path mode φ(t±h) uses ψ̇ at t±h by the same rule).
"""
from __future__ import annotations

import numpy as np

from .frames import omega_world, rot_z, rot_zxy, wrap_angle
from .trajectory import Trajectory

G = 9.80665
H_DIFF = 1e-4
_KEYS = {"mode", "yaw0", "pitch0", "roll0", "yawRate", "pitchRate", "rollRate", "vMin", "yawMode", "drag"}


class Attitude:
    def __init__(self, mode: str = "fixed", yaw0: float = 0.0, pitch0: float = 0.0, roll0: float = 0.0,
                 yaw_rate: float = 0.0, pitch_rate: float = 0.0, roll_rate: float = 0.0, v_min: float = 0.1,
                 yaw_mode: str = "velocity", drag=(0.35, 0.0)) -> None:
        if mode not in ("fixed", "ground", "path", "multirotor"):
            raise ValueError(f"unknown attitude mode {mode!r}")
        if yaw_mode not in ("velocity", "fixed"):
            raise ValueError(f"unknown yawMode {yaw_mode!r}")
        self.mode, self.yaw0, self.pitch0, self.roll0 = mode, float(yaw0), float(pitch0), float(roll0)
        self.rates = (float(yaw_rate), float(pitch_rate), float(roll_rate))
        self.v_min, self.yaw_mode = float(v_min), yaw_mode
        self.drag = (float(drag[0]), float(drag[1]))

    # ---------------------------------------------------------------- core
    def specific_force(self, v, a) -> np.ndarray:
        """f = a + (0, 0, g) + (c1 + c2·|v|)·v (multirotor model; also sets the drone rpm)."""
        sp = np.linalg.norm(v, axis=-1, keepdims=True)
        return a + np.array([0.0, 0.0, G]) + (self.drag[0] + self.drag[1] * sp) * v

    def _yaw(self, v):
        vh = np.hypot(v[:, 0], v[:, 1])
        use = vh > self.v_min
        if self.mode == "multirotor" and self.yaw_mode == "fixed":
            use = np.zeros_like(use)
        return np.where(use, np.arctan2(v[:, 0], v[:, 1]), self.yaw0)

    def _angles_raw(self, traj: Trajectory, t: np.ndarray):
        if self.mode == "fixed":
            r = self.rates
            return self.yaw0 + r[0] * t, self.pitch0 + r[1] * t, self.roll0 + r[2] * t
        p, v, a = traj.state(t)
        psi = self._yaw(v)
        if self.mode == "ground":
            return psi, np.zeros_like(t), np.zeros_like(t)
        if self.mode == "path":
            vh = np.hypot(v[:, 0], v[:, 1])
            th = np.arctan2(v[:, 2], vh)
            psid = wrap_angle(self._yaw(traj.state(t + H_DIFF)[1]) - self._yaw(traj.state(t - H_DIFF)[1])) / (2 * H_DIFF)
            return psi, th, np.arctan(vh * psid / G)
        f = self.specific_force(v, a)
        n = f / np.linalg.norm(f, axis=-1, keepdims=True)
        nh = np.einsum("tij,tj->ti", rot_z(psi), n)
        ph = np.arcsin(np.clip(nh[:, 0], -1, 1))
        th = np.arctan2(-nh[:, 1], nh[:, 2])
        return psi, th + self.pitch0, ph + self.roll0

    def angles(self, traj: Trajectory, t) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        t = np.atleast_1d(np.asarray(t, float)).reshape(-1)
        return self._angles_raw(traj, t)

    def angle_rates(self, traj: Trajectory, t) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        t = np.atleast_1d(np.asarray(t, float)).reshape(-1)
        if self.mode == "fixed":
            return tuple(np.full_like(t, r) for r in self.rates)  # type: ignore[return-value]
        hi = self._angles_raw(traj, t + H_DIFF)
        lo = self._angles_raw(traj, t - H_DIFF)
        return tuple(wrap_angle(a - b) / (2 * H_DIFF) for a, b in zip(hi, lo))  # type: ignore[return-value]

    def pose(self, traj: Trajectory, t):
        """(R_WB (T,3,3), ω_W (T,3), (ψ, θ, φ))."""
        psi, th, ph = self.angles(traj, t)
        rp, rt, rr = self.angle_rates(traj, t)
        return rot_zxy(psi, th, ph), omega_world(psi, th, rp, rt, rr), (psi, th, ph)

    def to_dict(self) -> dict:
        return {"mode": self.mode, "yaw0": self.yaw0, "pitch0": self.pitch0, "roll0": self.roll0,
                "yawRate": self.rates[0], "pitchRate": self.rates[1], "rollRate": self.rates[2],
                "vMin": self.v_min, "yawMode": self.yaw_mode, "drag": list(self.drag)}


def attitude_from_spec(spec: dict | None) -> Attitude:
    spec = dict(spec or {})
    kw = {}
    for k in ("yaw0", "pitch0", "roll0", "yawRate", "pitchRate", "rollRate"):
        if k + "Deg" in spec:
            if k in spec:
                raise ValueError(f"attitude: give either {k} or {k}Deg")
            spec[k] = float(np.deg2rad(spec.pop(k + "Deg")))
    bad = set(spec) - _KEYS
    if bad:
        raise ValueError(f"unknown attitude keys {sorted(bad)}")
    names = {"yaw0": "yaw0", "pitch0": "pitch0", "roll0": "roll0", "yawRate": "yaw_rate", "pitchRate": "pitch_rate",
             "rollRate": "roll_rate", "vMin": "v_min", "yawMode": "yaw_mode", "drag": "drag", "mode": "mode"}
    for k, v in spec.items():
        kw[names[k]] = v
    return Attitude(**kw)
