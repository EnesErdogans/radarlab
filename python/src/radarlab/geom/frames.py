r"""Frames and rotations (docs/design/3d.md §1).

* World W = ENU (x East, y North, z Up), ground z_W = 0.
* ``rot_zxy(ψ, θ, φ) = Rz(−ψ)·Rx(θ)·Ry(φ)``: yaw ψ clockwise from +y (towards +x), pitch θ
  positive nose up, roll φ positive right side down. Columns = images of x (right), y (forward /
  boresight) and z (up).
* Radar frame M (boresight +y, x right, z up) with mount pose R_WM = rot_zxy(yaw, pitch, roll).
* Body angular velocity from Euler rates (§1.6):
  ω_W = −ψ̇·(0,0,1) + θ̇·(cψ, −sψ, 0) + φ̇·(sψ·cθ, cψ·cθ, sθ).

All functions broadcast over leading dimensions (angles of shape (...) → matrices (..., 3, 3)).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np


def rot_z(a) -> np.ndarray:
    a = np.asarray(a, float)
    c, s = np.cos(a), np.sin(a)
    o, z = np.ones_like(a), np.zeros_like(a)
    return np.stack([np.stack([c, -s, z], -1), np.stack([s, c, z], -1), np.stack([z, z, o], -1)], -2)


def rot_x(a) -> np.ndarray:
    a = np.asarray(a, float)
    c, s = np.cos(a), np.sin(a)
    o, z = np.ones_like(a), np.zeros_like(a)
    return np.stack([np.stack([o, z, z], -1), np.stack([z, c, -s], -1), np.stack([z, s, c], -1)], -2)


def rot_y(a) -> np.ndarray:
    a = np.asarray(a, float)
    c, s = np.cos(a), np.sin(a)
    o, z = np.ones_like(a), np.zeros_like(a)
    return np.stack([np.stack([c, z, s], -1), np.stack([z, o, z], -1), np.stack([-s, z, c], -1)], -2)


def rot_zxy(yaw, pitch, roll) -> np.ndarray:
    """R = Rz(−yaw)·Rx(pitch)·Ry(roll), written out literally (§1.1)."""
    yaw, pitch, roll = np.broadcast_arrays(np.asarray(yaw, float), np.asarray(pitch, float),
                                           np.asarray(roll, float))
    cps, sps = np.cos(yaw), np.sin(yaw)
    ct, st = np.cos(pitch), np.sin(pitch)
    cf, sf = np.cos(roll), np.sin(roll)
    r1 = np.stack([cps * cf + sps * st * sf, sps * ct, cps * sf - sps * st * cf], -1)
    r2 = np.stack([-sps * cf + cps * st * sf, cps * ct, -sps * sf - cps * st * cf], -1)
    r3 = np.stack([-ct * sf, st, ct * cf], -1)
    return np.stack([r1, r2, r3], -2)


def euler_from_matrix(R) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(ψ, θ, φ) with θ = asin(R32), ψ = atan2(R12, R22), φ = atan2(−R31, R33)."""
    R = np.asarray(R, float)
    return (np.arctan2(R[..., 0, 1], R[..., 1, 1]), np.arcsin(np.clip(R[..., 2, 1], -1, 1)),
            np.arctan2(-R[..., 2, 0], R[..., 2, 2]))


def wrap_angle(x):
    """Wrap to (−π, π]."""
    x = np.asarray(x, float)
    y = np.mod(x + np.pi, 2 * np.pi) - np.pi
    return np.where(y == -np.pi, np.pi, y)


def omega_world(yaw, pitch, yaw_rate, pitch_rate, roll_rate) -> np.ndarray:
    """ω_W (..., 3) from Euler angles and rates (§1.6)."""
    yaw, pitch = np.asarray(yaw, float), np.asarray(pitch, float)
    cps, sps, ct, st = np.cos(yaw), np.sin(yaw), np.cos(pitch), np.sin(pitch)
    pr, rr, yr = np.asarray(pitch_rate, float), np.asarray(roll_rate, float), np.asarray(yaw_rate, float)
    return np.stack([pr * cps + rr * sps * ct, -pr * sps + rr * cps * ct, -yr + rr * st], -1)


def rodrigues(axis, angle, v) -> np.ndarray:
    """Right-handed rotation of v about the unit ``axis`` by ``angle`` (broadcasting)."""
    k = np.asarray(axis, float)
    v = np.asarray(v, float)
    c, s = np.cos(angle), np.sin(angle)
    c = np.asarray(c)[..., None]
    s = np.asarray(s)[..., None]
    kv = np.sum(k * v, -1, keepdims=True)
    return v * c + np.cross(k, v) * s + k * kv * (1 - c)


def segment_frame(d) -> np.ndarray:
    """Frame (rows ê1, ê2, ê3) with ê3 = d̂, ê1 = normalize(x̂ − (x̂·d̂)d̂) (ŷ if d̂ ∥ x̂), ê2 = ê3 × ê1."""
    d = np.asarray(d, float)
    d = d / np.linalg.norm(d, axis=-1, keepdims=True)
    ref = np.broadcast_to(np.array([1.0, 0.0, 0.0]), d.shape).copy()
    par = np.abs(d[..., 0]) > 1 - 1e-9
    ref[par] = [0.0, 1.0, 0.0]
    e1 = ref - np.sum(ref * d, -1, keepdims=True) * d
    e1 = e1 / np.linalg.norm(e1, axis=-1, keepdims=True)
    e2 = np.cross(d, e1)
    return np.stack([e1, e2, d], -2)


def radar_observables(p_m, v_m) -> dict[str, np.ndarray]:
    """R, θ, φ, v_r, û from radar-frame position/velocity (§1.7)."""
    p = np.asarray(p_m, float)
    v = np.asarray(v_m, float)
    R = np.linalg.norm(p, axis=-1)
    th = np.arctan2(p[..., 0], p[..., 1])
    ph = np.arctan2(p[..., 2], np.hypot(p[..., 0], p[..., 1]))
    vr = np.sum(p * v, -1) / np.maximum(R, 1e-300)
    return {"R": R, "theta": th, "phi": ph, "vr": vr, "u": p / np.maximum(R, 1e-300)[..., None]}


@dataclass
class MountPose:
    """Radar mount pose (§1.3): position p_R in W, yaw/pitch/roll [rad]. Static radar only."""

    position: np.ndarray = field(default_factory=lambda: np.zeros(3))
    yaw: float = 0.0
    pitch: float = 0.0
    roll: float = 0.0

    def __post_init__(self) -> None:
        self.position = np.asarray(self.position, float).reshape(3)

    @classmethod
    def from_dict(cls, d: "dict[str, Any] | MountPose | None") -> "MountPose":
        """``{position, yaw, pitch, roll, velocity?}`` (rad), or ``yawDeg/pitchDeg/rollDeg``."""
        if d is None:
            return cls()
        if isinstance(d, MountPose):
            return d
        allowed = {"position", "yaw", "pitch", "roll", "yawDeg", "pitchDeg", "rollDeg", "velocity"}
        bad = set(d) - allowed
        if bad:
            raise ValueError(f"unknown mount keys {sorted(bad)}")
        if np.any(np.asarray(d.get("velocity", [0, 0, 0]), float) != 0):
            raise ValueError("mount.velocity is reserved: a moving radar is not supported yet")
        ang = {}
        for k in ("yaw", "pitch", "roll"):
            if k in d and k + "Deg" in d:
                raise ValueError(f"mount: give either {k} or {k}Deg")
            ang[k] = float(d[k]) if k in d else float(np.deg2rad(d.get(k + "Deg", 0.0)))
        return cls(np.asarray(d.get("position", [0, 0, 0]), float), **ang)

    def to_dict(self) -> dict[str, Any]:
        return {"position": [float(x) for x in self.position], "yaw": float(self.yaw),
                "pitch": float(self.pitch), "roll": float(self.roll)}

    @property
    def is_identity(self) -> bool:
        return not (np.any(self.position != 0) or self.yaw or self.pitch or self.roll)

    @property
    def R(self) -> np.ndarray:
        """R_WM (3, 3)."""
        return rot_zxy(self.yaw, self.pitch, self.roll)

    def to_radar(self, p_w, v_w=None):
        """p = R_WMᵀ(p_W − p_R), v = R_WMᵀ v_W (rows broadcast over leading dims)."""
        R = self.R
        p = (np.asarray(p_w, float) - self.position) @ R
        if v_w is None:
            return p
        return p, np.asarray(v_w, float) @ R

    def to_world(self, p_m) -> np.ndarray:
        return self.position + np.asarray(p_m, float) @ self.R.T

    def observables(self, p_w, v_w) -> dict[str, np.ndarray]:
        p, v = self.to_radar(p_w, v_w)
        out = radar_observables(p, v)
        out["p"], out["v"] = p, v
        return out
