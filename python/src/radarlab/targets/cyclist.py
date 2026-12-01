r"""Cyclist (3d.md §2.8): rolling wheels (32 spoke wires + 24 rim wire segments per wheel), crank
at the cadence V/(2π·r_w·G), pedals, two-link leg IK from the hip to each pedal, rigid rider.

Wheel angle ϑ_w = s(t)/r_w + ϑ0_w, crank χ = s(t)/(r_w·G) + χ0 (s = travelled distance; ϑ̇ = |v|/r_w).
Draws: u0 → χ0 = 2π·u0, u1 → ϑ0_front, u2 → ϑ0_rear.
Spoke j: direction (0, sin(ϑ + 2πj/nS), cos(·)), centre hub + ½(inset + r_w)·dir, length r_w − inset.
Rim segment i: α = ϑ + 2πi/nRim, centre hub + r_w·cos(π/nRim)·(0, sin α, cos α), tangent ê1 =
(0, cos α, −sin α), length 2·r_w·sin(π/nRim). Wire part axes rows [ê1, x̂, ê1 × x̂].
Pedals (right χ, x = +pedalX; left χ + π, x = −pedalX): BB + (±pedalX, l_c·sin χ±, −l_c·cos χ±).
Leg IK in the (y, z) plane of x = ±pedalX: D = |pedal − hip|; D ≥ thigh + shank → straight leg towards
the pedal; else the knee is on the +y side: thigh direction = cos α·d̂ + sin α·n̂, n̂ = (−d̂_z, d̂_y)
(in (y, z)), cos α = (thigh² + D² − shank²)/(2·thigh·D). Knee velocity from the constraints
(K − hip)·K̇ = 0, (P − K)·(Ṗ − K̇) = 0. Thigh/shank ellipsoids span hip→knee and knee→pedal with
semi-axes [r, r, thigh/2] and [r, r, shank/2], frames from :func:`segment_frame`.

Emission order: frame tubes, torso, head, arm R, arm L, front spokes, front rim, rear spokes, rear rim,
pedal R, pedal L, thigh R, shank R, thigh L, shank L.
"""
from __future__ import annotations

import numpy as np

from ..geom import rot_x
from ..geom.frames import segment_frame
from ..rng import mulberry32
from .assemble import Part, Target3D
from .simple import tube_axes


class CyclistTarget3D(Target3D):
    cls = "cyclist"

    def setup(self):
        u = mulberry32(self.seed).draws(3)
        self.chi0, self.th0 = 2 * np.pi * u[0], (2 * np.pi * u[1], 2 * np.pi * u[2])
        if self.traj.distance(np.array([0.0])) is None:
            raise ValueError("cyclist: the trajectory needs a travelled distance (see 3d.md §2.2)")

    def parts(self, t, ctx):
        p, T = self.params, t.size
        z3 = np.zeros((T, 3))
        out = []

        def static(spec, c, rows):
            out.append(Part(spec, np.tile(np.asarray(c, float), (T, 1)), np.tile(np.asarray(rows, float).T, (T, 1, 1)), z3))

        for i, (a, b) in enumerate(p["frameTubes"]):
            a, b = np.asarray(a, float), np.asarray(b, float)
            static({"kind": "cylinder", "radius": p["tubeRadius"], "length": float(np.linalg.norm(b - a)),
                    "material": p["frameMaterial"], "name": f"tube{i}"}, 0.5 * (a + b), tube_axes(b - a))
        hip0 = np.asarray(p["hip"], float)
        pt = np.deg2rad(float(p["torsoPitchDeg"]))
        ts = np.asarray(p["torsoSemiAxes"], float)
        static({"kind": "ellipsoid", "semiAxes": ts.tolist(), "material": p["riderMaterial"], "name": "torso"},
               hip0 + ts[2] * np.array([0.0, np.sin(pt), np.cos(pt)]), rot_x(-pt).T)
        static({"kind": "ellipsoid", "semiAxes": p["headSemiAxes"], "material": p["riderMaterial"], "name": "head"},
               p["headCentre"], np.eye(3))
        for k, tag in ((0, "R"), (1, "L")):
            a, b = np.asarray(p["shoulders"][k], float), np.asarray(p["hands"][k], float)
            r = float(p["armRadius"])
            static({"kind": "ellipsoid", "semiAxes": [r, r, float(np.linalg.norm(b - a)) / 2], "material": p["riderMaterial"],
                    "name": "arm" + tag}, 0.5 * (a + b), segment_frame(b - a))
        s = self.traj.distance(t)
        _, v, _ = self.traj.state(t)
        sp = np.linalg.norm(v, axis=-1)
        rw = float(p["wheelRadius"])
        wd = sp / rw
        x = np.array([1.0, 0.0, 0.0])
        for w, (tag, yh) in enumerate((("front", 0.5 * float(p["wheelbase"])), ("rear", -0.5 * float(p["wheelbase"])))):
            hub = np.array([0.0, yh, rw])
            th = s / rw + self.th0[w]
            nS, ins = int(p["nSpokes"]), float(p["spokeInset"])
            rc = 0.5 * (ins + rw)
            for j in range(nS):
                a = th + 2 * np.pi * j / nS
                d = np.stack([np.zeros(T), np.sin(a), np.cos(a)], -1)
                tg = np.stack([np.zeros(T), np.cos(a), -np.sin(a)], -1)
                R = np.stack([d, np.broadcast_to(x, d.shape), np.cross(d, x)], -1)
                out.append(Part({"kind": "wire", "length": rw - ins, "radius": p["spokeRadius"], "material": p["spokeMaterial"],
                                 "name": f"spoke_{tag}{j}"}, hub + rc * d, R, (wd * rc)[:, None] * tg))
            nR = int(p["nRim"])
            rr = rw * np.cos(np.pi / nR)
            for i in range(nR):
                a = th + 2 * np.pi * i / nR
                d = np.stack([np.zeros(T), np.sin(a), np.cos(a)], -1)
                tg = np.stack([np.zeros(T), np.cos(a), -np.sin(a)], -1)
                R = np.stack([tg, np.broadcast_to(x, d.shape), np.cross(tg, x)], -1)
                out.append(Part({"kind": "wire", "length": 2 * rw * np.sin(np.pi / nR), "radius": p["rimWireRadius"],
                                 "material": p["rimMaterial"], "name": f"rim_{tag}{i}"}, hub + rr * d, R, (wd * rr)[:, None] * tg))
        bb = np.asarray(p["bottomBracket"], float)
        lc, G, px = float(p["crankLength"]), float(p["gearRatio"]), float(p["pedalX"])
        chi = s / (rw * G) + self.chi0
        chid = sp / (rw * G)
        I = np.tile(np.eye(3), (T, 1, 1))
        ped = {}
        for tag, sx, ch in (("R", 1.0, chi), ("L", -1.0, chi + np.pi)):
            P = bb + np.stack([np.full(T, sx * px), lc * np.sin(ch), -lc * np.cos(ch)], -1)
            Pd = (chid * lc)[:, None] * np.stack([np.zeros(T), np.cos(ch), np.sin(ch)], -1)
            ped[tag] = (P, Pd)
            out.append(Part({"kind": "sphere", "radius": p["pedalRadius"], "material": p["pedalMaterial"], "name": "pedal" + tag},
                            P, I, Pd))
        L1, L2 = float(p["thigh"]), float(p["shank"])
        for tag, sx in (("R", 1.0), ("L", -1.0)):
            hip = np.array([sx * px, hip0[1], hip0[2]])
            P, Pd = ped[tag]
            d = P - hip
            D = np.linalg.norm(d, axis=-1)
            dh = d / D[:, None]
            nh = np.stack([np.zeros(T), -dh[:, 2], dh[:, 1]], -1)
            reach = D < L1 + L2
            ca = np.clip((L1 * L1 + D * D - L2 * L2) / (2 * L1 * D), -1, 1)
            sa = np.where(reach, np.sqrt(1 - ca * ca), 0.0)
            ca = np.where(reach, ca, 1.0)
            K = hip + L1 * (ca[:, None] * dh + sa[:, None] * nh)
            # knee velocity
            Kh = K - hip
            perp = np.stack([np.zeros(T), -Kh[:, 2], Kh[:, 1]], -1)
            PK = P - K
            lam = np.sum(PK * Pd, -1) / np.where(reach, np.sum(PK * perp, -1), 1.0)
            Kd_bent = lam[:, None] * perp
            Kd_str = L1 * (Pd - np.sum(Pd * dh, -1, keepdims=True) * dh) / D[:, None]
            Kd = np.where(reach[:, None], Kd_bent, Kd_str)
            for name, A, B, Ad, Bd, L, r in (("thigh" + tag, hip, K, 0.0, Kd, L1, p["thighRadius"]),
                                             ("shank" + tag, K, P, Kd, Pd, L2, p["shankRadius"])):
                seg = B - A
                out.append(Part({"kind": "ellipsoid", "semiAxes": [float(r), float(r), L / 2], "material": p["riderMaterial"],
                                 "name": name}, A + 0.5 * seg, np.swapaxes(segment_frame(seg), -1, -2),
                                0.5 * (np.asarray(Ad) + Bd) * np.ones((T, 3))))
        return out
