r"""Flapping bird (3d.md §2.8): two-segment wing per side with flap ψ1, ψ2, sweep ξ and twist ζ,
flap/glide schedule, flap frequency from mass. Flapping is about body +y (span along ±x).

Emission order: body, right upper wing, right hand wing, left upper wing, left hand wing.
Draws: u0 → τ0 = u0/f (explicit ``tau0`` overrides). With glideSeconds = 0, τ = t + τ0 exactly.
"""
from __future__ import annotations

import numpy as np

from ..geom.frames import rodrigues
from ..rng import mulberry32
from .assemble import Part, Target3D
from .simple import tube_axes


def _d(sig, psi, xi):
    cp, sp, cx, sx = np.cos(psi), np.sin(psi), np.cos(xi), np.sin(xi)
    d = np.stack([sig * cp * cx, cp * sx, sp], -1)
    dpsi = np.stack([-sig * sp * cx, -sp * sx, cp], -1)
    dxi = np.stack([-sig * cp * sx, cp * cx, np.zeros_like(cp)], -1)
    return d, dpsi, dxi


class BirdTarget3D(Target3D):
    cls = "bird"

    def setup(self):
        p = self.params
        self.f = float(p["flapFreqHz"]) if p.get("flapFreqHz") is not None else 6.0 * (float(p["mass"]) / 0.35) ** (-1 / 3)
        u0 = mulberry32(self.seed).next()
        self.tau0 = float(p["tau0"]) if p.get("tau0") is not None else u0 / self.f

    def flap_time(self, t):
        """(τ, dτ/dt)."""
        t = np.asarray(t, float)
        tg = float(self.params["glideSeconds"])
        tp = t + self.tau0
        if tg == 0:
            return tp, np.ones_like(t)
        tf = int(self.params["nFlap"]) / self.f
        P = tf + tg
        r = np.mod(tp, P)
        return np.floor(tp / P) * tf + np.minimum(r, tf), (r < tf).astype(float)

    def angles(self, t):
        """dict of (value, rate) for psi1, psi2, xi, zeta [rad, rad/s]."""
        p = self.params
        tau, dtau = self.flap_time(t)
        w = 2 * np.pi * self.f
        Ph = w * tau
        dg = np.deg2rad
        out = {}
        for name, a, ph, off in (("psi1", p["A1Deg"], 0.0, p["psi10Deg"]), ("psi2", p["A2Deg"], p["phi2Deg"], 0.0),
                                 ("xi", p["AxiDeg"], p["phixiDeg"], 0.0), ("zeta", p["AzetaDeg"], p["phizetaDeg"], 0.0)):
            A, phr = dg(float(a)), dg(float(ph))
            out[name] = (dg(float(off)) + A * np.sin(Ph + phr), A * np.cos(Ph + phr) * w * dtau)
        return out

    def parts(self, t, ctx):
        p, T = self.params, t.size
        I = np.tile(np.eye(3), (T, 1, 1))
        out = [Part({"kind": "ellipsoid", "semiAxes": p["bodySemiAxes"], "material": p["bodyMaterial"], "name": "body"},
                    np.zeros((T, 3)), I, np.zeros((T, 3)))]
        an = self.angles(t)
        (p1, p1d), (p2, p2d), (xi, xid), (ze, _) = an["psi1"], an["psi2"], an["xi"], an["zeta"]
        L1, L2 = float(p["L1"]), float(p["L2"])
        sh = np.asarray(p["shoulder"], float)
        for sig, tag in ((1.0, "R"), (-1.0, "L")):
            S = np.array([sig * sh[0], sh[1], sh[2]])
            d1, d1p, d1x = _d(sig, p1, xi)
            d2, d2p, d2x = _d(sig, p1 + p2, xi)
            d1d = d1p * p1d[:, None] + d1x * xid[:, None]
            d2d = d2p * (p1d + p2d)[:, None] + d2x * xid[:, None]
            out.append(Part({"kind": "cylinder", "radius": p["upperRadius"], "length": L1, "material": p["bodyMaterial"],
                             "name": "upper" + tag}, S + 0.5 * L1 * d1, np.swapaxes(tube_axes(d1), -1, -2), 0.5 * L1 * d1d))
            E = S + L1 * d1
            v = rodrigues(d2, ze, np.array([0.0, 1.0, 0.0]))
            e2 = v - np.sum(v * d2, -1, keepdims=True) * d2
            e2 = e2 / np.linalg.norm(e2, axis=-1, keepdims=True)
            e3 = np.cross(d2, e2)
            out.append(Part({"kind": "plate", "a": L2, "b": p["chord"], "material": p["wingMaterial"], "twoSided": True,
                             "name": "hand" + tag}, E + 0.5 * L2 * d2, np.stack([d2, e2, e3], -1), L1 * d1d + 0.5 * L2 * d2d))
        return out
