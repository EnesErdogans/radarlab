r"""Multirotor drone (3d.md §2.8): tilting rotor discs (multirotor attitude), per-rotor rpm from the
specific force and ``rpmOffsets``, per-rotor seeded phases, ``blade`` primitives with pitch ζ.

Emission order: hull, core, camera, then per rotor k: motor, arm, blades b = 0..nB−1.
Draws: psi0_k = 2π·u_k (k = 0..nR−1), always taken; an explicit ``psi0`` list overrides.
rpm_k(t) = rpmHover·√(|f(t)|/g)·(1 + rpmOffsets_k); ψ_k(t) = s_k·Ω_k(t)·t + psi0_k, s_k = (−1)^k.
"""
from __future__ import annotations

import numpy as np

from ..geom.attitude import G
from ..rng import mulberry32
from .assemble import Part, Target3D
from .simple import tube_axes


class DroneTarget3D(Target3D):
    cls = "drone"

    def setup(self):
        p = self.params
        self.nR, self.nB = int(p["nRotors"]), int(p["nBlades"])
        u = mulberry32(self.seed).draws(self.nR)
        self.psi0 = np.array(p["psi0"], float) if p.get("psi0") is not None else 2 * np.pi * np.array(u)
        off = p.get("rpmOffsets")
        self.rpm_off = np.zeros(self.nR) if off is None else np.asarray(off, float)
        if self.psi0.size != self.nR or self.rpm_off.size != self.nR:
            raise ValueError("drone: psi0/rpmOffsets need nRotors entries")
        A, zr = float(p["armLength"]), float(p["rotorZ"])
        self.alpha = np.deg2rad(45.0) + np.arange(self.nR) * 2 * np.pi / self.nR
        self.hubs = np.stack([A * np.sin(self.alpha), A * np.cos(self.alpha), np.full(self.nR, zr)], -1)
        self.spin = (-1.0) ** np.arange(self.nR)

    def rpm(self, t) -> np.ndarray:
        """(nR, T) rotor speeds [rpm]."""
        t = np.atleast_1d(np.asarray(t, float))
        _, v, a = self.traj.state(t)
        f = np.linalg.norm(self.att.specific_force(v, a), axis=-1)
        return float(self.params["rpmHover"]) * np.sqrt(f / G)[None] * (1 + self.rpm_off[:, None])

    def omega(self, t) -> np.ndarray:
        return 2 * np.pi * self.rpm(t) / 60

    def tip_speed(self, t=0.0) -> np.ndarray:
        """Ω_k·L per rotor at time t [m/s]."""
        return self.omega(t)[:, 0] * float(self.params["bladeLength"])

    def parts(self, t, ctx):
        p, T = self.params, t.size
        I = np.tile(np.eye(3), (T, 1, 1))
        z3 = np.zeros((T, 3))
        out = []

        def static(spec, c, R=None):
            out.append(Part(spec, np.tile(np.asarray(c, float), (T, 1)), I if R is None else np.tile(R, (T, 1, 1)), z3))

        static({"kind": "ellipsoid", "semiAxes": p["hullSemiAxes"], "material": p["hullMaterial"], "name": "hull"}, [0, 0, 0])
        static({"kind": "ellipsoid", "semiAxes": p["coreSemiAxes"], "material": p["coreMaterial"], "name": "core"}, [0, 0, 0])
        static({"kind": "sphere", "radius": p["cameraRadius"], "material": p["cameraMaterial"], "name": "camera"}, p["cameraPos"])
        L, L0 = float(p["bladeLength"]), float(p["bladeRoot"])
        rc = 0.5 * (L + L0)
        zeta = np.deg2rad(float(p["bladePitchDeg"]))
        Om = self.omega(t)                                          # (nR, T)
        motor_R = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]).T
        ai, A = float(p["armInner"]), float(p["armLength"])
        for k in range(self.nR):
            static({"kind": "cylinder", "radius": p["motorRadius"], "length": p["motorLength"],
                    "material": p["motorMaterial"], "name": f"motor{k}"}, self.hubs[k], motor_R)
            da = np.array([np.sin(self.alpha[k]), np.cos(self.alpha[k]), 0.0])
            static({"kind": "cylinder", "radius": p["armRadius"], "length": A - ai, "material": p["frameMaterial"],
                    "name": f"arm{k}"}, 0.5 * (ai + A) * da, tube_axes(da).T)
            psi = self.spin[k] * Om[k] * t + self.psi0[k]
            for b in range(self.nB):
                beta = psi + 2 * np.pi * b / self.nB
                cb, sb = np.cos(beta), np.sin(beta)
                u = np.stack([cb, sb, np.zeros(T)], -1)
                e3 = np.stack([sb * np.sin(zeta), -cb * np.sin(zeta), np.full(T, np.cos(zeta))], -1)
                e2 = np.cross(e3, u)
                R = np.stack([u, e2, e3], -1)                        # columns
                vb = (self.spin[k] * Om[k] * rc)[:, None] * np.stack([-sb, cb, np.zeros(T)], -1)
                out.append(Part({"kind": "blade", "length": L - L0, "chord": p["bladeChord"],
                                 "edgeRadius": p["bladeEdgeRadius"], "material": p["bladeMaterial"], "twoSided": True,
                                 "name": f"blade{k}_{b}"}, self.hubs[k] + rc * u, R, vb))
        return out
