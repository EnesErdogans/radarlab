r"""Closed-form trajectories (docs/design/3d.md §2.2). Each returns p, v, a (T, 3) and the
travelled distance s(t) (3-D path length; ``None`` when undefined).

* ``cv``/``ca``: p = p0 + v0·t + ½·a·t². s(t) only if a ∥ v0 or v0 = 0 (s = |v0·t + ½a t²| along
  the line, monotone only while the speed does not reverse; reversal is rejected for wheel/gait use).
* ``ct``: constant turn (V, ψ0, ω, climb w). ψ(t) = ψ0 + ω·t; |ω| < 1e-9 → straight line.
* ``waypoints``: polyline with circular fillets (3d.md §2.2). Stations s_i are horizontal arc
  lengths at the arc midpoints; z piecewise linear in s; V_i horizontal speed on [s_i, s_{i+1}];
  after the last point the state holds (v = a = 0). The travelled distance is 3-D:
  s3 = Σ √(1 + (dz/ds)²)·Δs_h.

``speed_profile()`` returns piecewise-constant horizontal speed segments [(t_start, t_end, V_h)]
used by the pedestrian gait phase integral (``None`` if the horizontal speed is not piecewise
constant, e.g. ``ca`` with a ≠ 0).
"""
from __future__ import annotations

from typing import Any

import numpy as np

_KEYS = {"cv": {"type", "p0", "v0"}, "ca": {"type", "p0", "v0", "a"},
         "ct": {"type", "p0", "speed", "heading0", "heading0Deg", "turnRate", "turnRateDeg", "climbRate"},
         "waypoints": {"type", "points", "speeds", "turnRadius"}}


def _t(t) -> np.ndarray:
    return np.atleast_1d(np.asarray(t, float)).reshape(-1)


class Trajectory:
    """Base class: ``state(t) -> (p, v, a)``, ``distance(t) -> s | None``, ``speed_profile()``."""

    kind = "base"

    def state(self, t):  # pragma: no cover - interface
        raise NotImplementedError

    def distance(self, t):
        return None

    def speed_profile(self):
        return None

    def to_dict(self) -> dict[str, Any]:  # pragma: no cover
        raise NotImplementedError


class CATrajectory(Trajectory):
    def __init__(self, p0, v0=(0, 0, 0), a=(0, 0, 0), kind: str = "ca") -> None:
        self.p0 = np.asarray(p0, float).reshape(3)
        self.v0 = np.asarray(v0, float).reshape(3)
        self.a = np.asarray(a, float).reshape(3)
        self.kind = kind

    def state(self, t):
        t = _t(t)[:, None]
        p = self.p0 + self.v0 * t + 0.5 * self.a * t * t
        v = self.v0 + self.a * t
        return p, v, np.broadcast_to(self.a, p.shape).copy()

    def _line_ok(self) -> bool:
        if not np.any(self.a) or not np.any(self.v0):
            return True
        c = np.cross(self.v0, self.a)
        return float(np.linalg.norm(c)) <= 1e-12 * float(np.linalg.norm(self.v0) * np.linalg.norm(self.a))

    def distance(self, t):
        if not self._line_ok():
            return None
        t = _t(t)
        d = self.v0 if np.any(self.v0) else self.a
        n = float(np.linalg.norm(d))
        if n == 0:
            return np.zeros_like(t)
        u = d / n
        return (self.v0 @ u) * t + 0.5 * (self.a @ u) * t * t

    def speed_profile(self):
        if np.any(self.a[:2]):
            return None
        return [(-np.inf, np.inf, float(np.hypot(self.v0[0], self.v0[1])))]

    def to_dict(self):
        d = {"type": self.kind, "p0": self.p0.tolist(), "v0": self.v0.tolist()}
        if self.kind == "ca":
            d["a"] = self.a.tolist()
        return d


class CTTrajectory(Trajectory):
    kind = "ct"

    def __init__(self, p0, speed: float, heading0: float = 0.0, turn_rate: float = 0.0, climb_rate: float = 0.0):
        self.p0 = np.asarray(p0, float).reshape(3)
        self.V, self.psi0, self.w, self.vz = float(speed), float(heading0), float(turn_rate), float(climb_rate)

    def state(self, t):
        t = _t(t)
        V, w, psi0 = self.V, self.w, self.psi0
        psi = psi0 + w * t
        if abs(w) < 1e-9:
            x = self.p0[0] + V * np.sin(psi0) * t
            y = self.p0[1] + V * np.cos(psi0) * t
            ax = ay = np.zeros_like(t)
        else:
            x = self.p0[0] + V / w * (np.cos(psi0) - np.cos(psi))
            y = self.p0[1] + V / w * (np.sin(psi) - np.sin(psi0))
            ax, ay = V * w * np.cos(psi), -V * w * np.sin(psi)
        z = self.p0[2] + self.vz * t
        p = np.stack([x, y, z], -1)
        v = np.stack([V * np.sin(psi), V * np.cos(psi), np.full_like(t, self.vz)], -1)
        a = np.stack([ax, ay, np.zeros_like(t)], -1)
        return p, v, a

    def distance(self, t):
        return np.hypot(self.V, self.vz) * _t(t)

    def speed_profile(self):
        return [(-np.inf, np.inf, abs(self.V))]

    def to_dict(self):
        return {"type": "ct", "p0": self.p0.tolist(), "speed": self.V, "heading0": self.psi0,
                "turnRate": self.w, "climbRate": self.vz}


class WaypointTrajectory(Trajectory):
    kind = "waypoints"

    def __init__(self, points, speeds, turn_radius: float = 2.0) -> None:
        P = np.asarray(points, float)
        if P.ndim != 2 or P.shape[1] != 3 or len(P) < 2:
            raise ValueError("waypoints: need ≥ 2 points [x, y, z]")
        V = np.asarray(speeds, float).reshape(-1)
        if V.size != len(P) - 1 or np.any(V <= 0):
            raise ValueError("waypoints: speeds must have n−1 positive entries")
        self.P, self.V, self.r0 = P, V, float(turn_radius)
        n = len(P)
        d, L = [], []
        for i in range(n - 1):
            dh = P[i + 1, :2] - P[i, :2]
            li = float(np.hypot(*dh))
            if li <= 0:
                raise ValueError("waypoints: legs with zero horizontal length are rejected")
            d.append(dh / li)
            L.append(li)
        self.d, self.L = d, L
        # fillets: per interior point (r, T, Δ, arc start, centre)
        self.arcs = [None] * n
        for i in range(1, n - 1):
            di, do = d[i - 1], d[i]
            delta = float(np.arctan2(di[0] * do[1] - di[1] * do[0], di @ do))
            if abs(delta) < 1e-12:
                continue
            if abs(delta) > np.pi - 1e-6:
                raise ValueError("waypoints: reversal (turn of 180°) is not supported")
            r = min(self.r0, 0.5 * min(L[i - 1], L[i]) / np.tan(abs(delta) / 2))
            T = r * np.tan(abs(delta) / 2)
            A = P[i, :2] - T * di
            sg = np.sign(delta)
            centre = A + sg * r * np.array([-di[1], di[0]])
            self.arcs[i] = dict(r=r, T=T, delta=delta, A=A, centre=centre, psi_in=float(np.arctan2(di[0], di[1])),
                                sg=sg, length=r * abs(delta))
        # horizontal path elements: list of (kind, s_start, s_len, data)
        elems, s = [], 0.0
        st = [0.0]
        for i in range(n - 1):
            T0 = self.arcs[i]["T"] if self.arcs[i] else 0.0
            T1 = self.arcs[i + 1]["T"] if self.arcs[i + 1] else 0.0
            ln = L[i] - T0 - T1
            start = P[i, :2] + T0 * d[i]
            elems.append(("line", s, ln, dict(start=start, d=d[i])))
            s += ln
            if i + 1 < n - 1:
                a = self.arcs[i + 1]
                if a:
                    elems.append(("arc", s, a["length"], a))
                    st.append(s + 0.5 * a["length"])
                    s += a["length"]
                else:
                    st.append(s)
        st.append(s)
        self.elems, self.s_end, self.stations = elems, s, np.array(st)
        ds = np.diff(self.stations)
        if np.any(ds <= 0):
            raise ValueError("waypoints: degenerate stations")
        self.dzds = np.diff(P[:, 2]) / ds
        self.t_st = np.concatenate([[0.0], np.cumsum(ds / V)])
        self.s3_st = np.concatenate([[0.0], np.cumsum(ds * np.sqrt(1 + self.dzds ** 2))])

    def _horiz(self, s):
        """Horizontal position, heading ψ and signed curvature κ (ψ̇ = κ·V) at horizontal arc length s."""
        starts = np.array([e[1] for e in self.elems])
        k = np.clip(np.searchsorted(starts, s, side="right") - 1, 0, len(self.elems) - 1)
        xy = np.zeros((s.size, 2))
        psi = np.zeros(s.size)
        kappa = np.zeros(s.size)
        for j, (kind, s0, ln, e) in enumerate(self.elems):
            m = k == j
            if not np.any(m):
                continue
            u = s[m] - s0
            if kind == "line":
                xy[m] = e["start"] + u[:, None] * e["d"]
                psi[m] = np.arctan2(e["d"][0], e["d"][1])
            else:
                ps = e["psi_in"] - e["sg"] * u / e["r"]
                xy[m] = e["centre"] - e["sg"] * e["r"] * np.stack([-np.cos(ps), np.sin(ps)], -1)
                psi[m] = ps
                kappa[m] = -e["sg"] / e["r"]
        return xy, psi, kappa

    def _seg(self, t):
        i = np.clip(np.searchsorted(self.t_st, t, side="right") - 1, 0, len(self.V) - 1)
        return i

    def state(self, t):
        t = _t(t)
        i = self._seg(t)
        tc = np.clip(t, 0.0, self.t_st[-1])
        s = self.stations[i] + self.V[i] * (tc - self.t_st[i])
        s = np.clip(s, 0.0, self.s_end)
        xy, psi, kap = self._horiz(s)
        z = self.P[i, 2] + self.dzds[i] * (s - self.stations[i])
        V = np.where((t > self.t_st[-1]) | (t < 0), 0.0, self.V[i])
        p = np.column_stack([xy, z])
        v = np.column_stack([V * np.sin(psi), V * np.cos(psi), V * self.dzds[i]])
        # ψ̇ = κ·V; a = V·ψ̇·(cos ψ, −sin ψ)
        pd = kap * V
        a = np.column_stack([V * pd * np.cos(psi), -V * pd * np.sin(psi), np.zeros_like(t)])
        return p, v, a

    def distance(self, t):
        t = _t(t)
        i = self._seg(t)
        tc = np.clip(t, 0.0, self.t_st[-1])
        return self.s3_st[i] + self.V[i] * np.sqrt(1 + self.dzds[i] ** 2) * (tc - self.t_st[i])

    def speed_profile(self):
        segs = [(-np.inf, 0.0, 0.0)]
        segs += [(float(self.t_st[i]), float(self.t_st[i + 1]), float(self.V[i])) for i in range(len(self.V))]
        segs.append((float(self.t_st[-1]), np.inf, 0.0))
        return segs

    def to_dict(self):
        return {"type": "waypoints", "points": self.P.tolist(), "speeds": self.V.tolist(), "turnRadius": self.r0}


def trajectory_from_spec(spec: dict) -> Trajectory:
    typ = spec.get("type")
    if typ not in _KEYS:
        raise ValueError(f"unknown trajectory type {typ!r}")
    bad = set(spec) - _KEYS[typ]
    if bad:
        raise ValueError(f"unknown trajectory keys {sorted(bad)}")
    if typ in ("cv", "ca"):
        return CATrajectory(spec.get("p0", [0, 0, 0]), spec.get("v0", [0, 0, 0]),
                            spec.get("a", [0, 0, 0]) if typ == "ca" else [0, 0, 0], typ)
    if typ == "ct":
        h0 = spec["heading0"] if "heading0" in spec else np.deg2rad(spec.get("heading0Deg", 0.0))
        w = spec["turnRate"] if "turnRate" in spec else np.deg2rad(spec.get("turnRateDeg", 0.0))
        return CTTrajectory(spec.get("p0", [0, 0, 0]), spec["speed"], h0, w, spec.get("climbRate", 0.0))
    return WaypointTrajectory(spec["points"], spec["speeds"], spec.get("turnRadius", 2.0))
