r"""3-D Boulic/Chen pedestrian (3d.md §2.8) driven by ``shared/gait_boulic.json`` (see
:mod:`radarlab.targets.gait` and ``scripts/fit_boulic.py``).

* RV = V_h/H_T, H_T = 0.53·H; T_c = 1.346/√RV; gait phase ϕ(t) = ϕ0 + ∫₀ᵗ dt/T_c(V_h) over the
  piecewise-constant horizontal speed segments of the trajectory (V_h < vStand: phase frozen, the
  pose is evaluated at RV = 0.5). Draw: u0 → ϕ0 (explicit ``phase0`` overrides).
* Right leg phase ϕ, left leg ϕ + 0.5; right arm uses the left-leg phase, left arm the right-leg phase;
  pelvis channels use ϕ.
* Pelvis: P_leg = (0, fwd·H_T, 0.530·H + vert·H_T); P_up = P_leg + (lat·H_T, 0, 0) (lateral sway on the
  upper body only); R_pel = rotZXY(pelvisRot, pelvisTilt, pelvisList), ω_pel from the Euler rates.
  Hip joints P_leg + R_pel·(±hipWidth·H/2, 0, 0); torso centre P_up + R_pel·(0, 0, 0.144·H); head
  P_up + R_pel·(0, 0, 0.406·H); shoulders P_up + R_pel·(±shoulderWidth·H/2, 0, 0.288·H).
* Limbs (sagittal, not rotated by the pelvis): segment angle a → direction (0, sin a, −cos a), part
  frame Rx(a) (ê3 = −direction), ellipsoid semi-axes [r, r, length/2], centre at the segment midpoint.
  thigh a = θh; shank a = θh − θk; upper arm a = θs; forearm a = θs + θe; foot frame Rx(γ),
  γ = θh − θk + θa, centre ankle + Rx(γ)·footOffset.
* All ``...SemiAxes``, radii and offsets in targets.json are for H = 1.8 m and scale with H/1.8.

Emission order: torso (host of occluder 0 = torso box), head, R upper arm, R forearm, L upper arm,
L forearm, R thigh, R shank, R foot, L thigh, L shank, L foot.
"""
from __future__ import annotations

import numpy as np

from ..geom import omega_world, rot_x, rot_zxy
from ..rng import mulberry32
from . import gait
from .assemble import Box, Part, Target3D


def _dir(a):
    return np.stack([np.zeros_like(a), np.sin(a), -np.cos(a)], -1)


def _ddir(a, ad):
    return np.stack([np.zeros_like(a), np.cos(a) * ad, np.sin(a) * ad], -1)


class PedestrianTarget3D(Target3D):
    cls = "pedestrian"

    def setup(self):
        u0 = mulberry32(self.seed).next()
        self.phase0 = float(self.params["phase0"]) if self.params.get("phase0") is not None else u0
        self.H = float(self.params["height"])
        self.HT = 0.53 * self.H
        self.seg = gait.gait_table()["segments"]
        prof = self.traj.speed_profile()
        if prof is None:
            raise ValueError("pedestrian: the trajectory needs piecewise-constant horizontal speed (cv/ct/waypoints)")
        self.profile = prof

    def gait_state(self, t):
        """(ϕ, dϕ/dt, RV used for the tables) at times t."""
        t = np.atleast_1d(np.asarray(t, float))
        vs = float(self.params["vStand"])
        ph = np.full(t.shape, self.phase0)
        rate = np.zeros(t.shape)
        rv = np.full(t.shape, 0.5)
        for t0, t1, V in self.profile:
            if V < vs:
                continue
            r = V / self.HT
            k = 1.0 / (1.346 / np.sqrt(r))
            ph += k * (np.clip(t, t0, t1) - np.clip(0.0, t0, t1))
            m = (t >= t0) & (t < t1)
            rate[m], rv[m] = k, r
        return ph, rate, rv

    def _ch(self, name, rv, ph, rate, deg=True):
        x = np.zeros(ph.shape)
        xd = np.zeros(ph.shape)
        for r in np.unique(rv):
            m = rv == r
            v, dv = gait.channel(name, float(r), ph[m])
            x[m], xd[m] = v, dv * rate[m]
        if deg:
            return np.deg2rad(x), np.deg2rad(xd)
        return x, xd

    def skeleton(self, t):
        """Body-frame joint positions/velocities and angles (dict of (T,3) arrays)."""
        t = np.atleast_1d(np.asarray(t, float))
        H, HT, sg = self.H, self.HT, self.seg
        ph, rate, rv = self.gait_state(t)
        phL = ph + 0.5
        g = {}
        fwd, fwdd = self._ch("pelvisFwd", rv, ph, rate, False)
        vert, vertd = self._ch("pelvisVert", rv, ph, rate, False)
        lat, latd = self._ch("pelvisLat", rv, ph, rate, False)
        rot, rotd = self._ch("pelvisRot", rv, ph, rate)
        tilt, tiltd = self._ch("pelvisTilt", rv, ph, rate)
        lst, lstd = self._ch("pelvisList", rv, ph, rate)
        z = np.zeros_like(t)
        Pl = np.stack([z, fwd * HT, sg["hipHeight"] * H + vert * HT], -1)
        Pld = np.stack([z, fwdd * HT, vertd * HT], -1)
        Pu, Pud = Pl + np.stack([lat * HT, z, z], -1), Pld + np.stack([latd * HT, z, z], -1)
        Rp = rot_zxy(rot, tilt, lst)
        wp = omega_world(rot, tilt, rotd, tiltd, lstd)
        g["Rpel"], g["Pu"], g["Pud"], g["wpel"] = Rp, Pu, Pud, wp

        def rigid(P, Pd, off):
            o = np.einsum("tij,j->ti", Rp, np.asarray(off, float))
            return P + o, Pd + np.cross(wp, o)

        for side, sx, phl, pha in (("R", 1.0, ph, phL), ("L", -1.0, phL, ph)):
            hip, hipd = rigid(Pl, Pld, [sx * sg["hipWidth"] * H / 2, 0, 0])
            th, thd = self._ch("hipFlex", rv, phl, rate)
            tk, tkd = self._ch("kneeFlex", rv, phl, rate)
            ta, tad = self._ch("ankleFlex", rv, phl, rate)
            lt, ls = sg["thigh"] * H, sg["shank"] * H
            knee, kneed = hip + lt * _dir(th), hipd + lt * _ddir(th, thd)
            a_s, a_sd = th - tk, thd - tkd
            ank, ankd = knee + ls * _dir(a_s), kneed + ls * _ddir(a_s, a_sd)
            gam, gamd = a_s + ta, a_sd + tad
            sh, shd = rigid(Pu, Pud, [sx * sg["shoulderWidth"] * H / 2, 0, (sg["shoulderHeight"] - sg["hipHeight"]) * H])
            ts, tsd = self._ch("shoulderFlex", rv, pha, rate)
            te, ted = self._ch("elbowFlex", rv, pha, rate)
            lu, lf = sg["upperArm"] * H, sg["forearmHand"] * H
            elb, elbd = sh + lu * _dir(ts), shd + lu * _ddir(ts, tsd)
            g[side] = dict(hip=(hip, hipd), knee=(knee, kneed), ankle=(ank, ankd), thigh=(th, thd), shankA=(a_s, a_sd),
                           foot=(gam, gamd), shoulder=(sh, shd), elbow=(elb, elbd), upper=(ts, tsd),
                           fore=(ts + te, tsd + ted), phase=phl)
        g["phase"], g["rate"], g["rv"] = ph, rate, rv
        return g

    def foot_point(self, t, side: str, offset_h18):
        """World-independent body-frame (pos, vel) of a foot-fixed point (offset for H = 1.8 m)."""
        g = self.skeleton(t)[side]
        (a, ad), (gm, gmd) = g["ankle"], g["foot"]
        o = np.asarray(offset_h18, float) * self.H / 1.8
        R = rot_x(gm)
        ro = np.einsum("tij,j->ti", R, o)
        w = np.stack([gmd, np.zeros_like(gmd), np.zeros_like(gmd)], -1)
        return a + ro, ad + np.cross(w, ro)

    def parts(self, t, ctx):
        p, H, sg = self.params, self.H, self.seg
        s = H / 1.8
        mat = p["material"]
        g = self.skeleton(t)
        Rp, Pu, Pud, wp = g["Rpel"], g["Pu"], g["Pud"], g["wpel"]
        out = []

        def ell(name, semi, c, R, v):
            out.append(Part({"kind": "ellipsoid", "semiAxes": [float(x) for x in semi], "material": mat, "name": name,
                             **({"host": 0} if name == "torso" else {})}, c, R, v))

        for name, off, semi in (("torso", 0.144, p["torsoSemiAxes"]), ("head", sg["headCentre"] - sg["hipHeight"], p["headSemiAxes"])):
            o = np.einsum("tij,j->ti", Rp, np.array([0.0, 0.0, off * H]))
            ell(name, np.asarray(semi) * s, Pu + o, Rp, Pud + np.cross(wp, o))

        def limb(name, start, ang, L, r):
            (P0, P0d), (a, ad) = start, ang
            ell(name, [r * s, r * s, L / 2], P0 + 0.5 * L * _dir(a), rot_x(a), P0d + 0.5 * L * _ddir(a, ad))

        for side in ("R", "L"):
            q = g[side]
            limb("upperArm" + side, q["shoulder"], q["upper"], sg["upperArm"] * H, p["upperArmRadius"])
            limb("forearm" + side, q["elbow"], q["fore"], sg["forearmHand"] * H, p["forearmRadius"])
        for side in ("R", "L"):
            q = g[side]
            limb("thigh" + side, q["hip"], q["thigh"], sg["thigh"] * H, p["thighRadius"])
            limb("shank" + side, q["knee"], q["shankA"], sg["shank"] * H, p["shankRadius"])
            (a, ad), (gm, gmd) = q["ankle"], q["foot"]
            R = rot_x(gm)
            ro = np.einsum("tij,j->ti", R, np.asarray(p["footOffset"], float) * s)
            w = np.stack([gmd, np.zeros_like(gmd), np.zeros_like(gmd)], -1)
            ell("foot" + side, np.asarray(p["footSemiAxes"]) * s, a + ro, R, ad + np.cross(w, ro))
        return out

    def occluders(self, t):
        g = self.skeleton(t)
        o = np.einsum("tij,j->ti", g["Rpel"], np.array([0.0, 0.0, 0.144 * self.H]))
        return [Box(g["Pu"] + o, g["Rpel"], np.asarray(self.params["torsoBoxHalf"], float) * self.H / 1.8, True, "torso")]
