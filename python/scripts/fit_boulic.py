#!/usr/bin/env python3
r"""Generate ``shared/gait_boulic.json``: 8-harmonic Fourier gait channels at RV = 0.5, 1.0, 1.5,
2.0, 2.3 (docs/design/3d.md §2.8 Pedestrian).

Provenance (honest): the original Boulic (1990) figures are not digitised here. The tables are a
*kinematic synthesis with Boulic's structure*: Boulic's cycle time T_c = 1.346/√RV, relative stride
1.346·√RV, support duration D_s = 0.752·T_c − 0.143 s, and RV-proportional pelvis amplitudes
(vertical 0.015·RV·H_T at 2× the gait frequency, lateral sway, rotation, list, tilt), combined with a
rigid-foot contact model (heel rocker on [0, 0.12·duty), foot flat on [0.12·duty, 0.65·duty),
forefoot rocker on [0.65·duty, duty)) whose contact point (heel, sole, ball) is fixed in the world. The sagittal hip and knee angles are then the exact two-link inverse kinematics of
the Winter (2009) segment lengths onto that foot path, so the stance contact point does not slip by
construction (no forward-translation correction is needed). Shoulder/elbow swing grows linearly
with RV (≈7° → 28° amplitude over RV 0.5 → 2.3, Boulic/Chen trend). The curves are then
least-squares fitted with 8 harmonics on a uniform 4096-point grid (values and phase derivatives; the
leg channels weight the stance phase 0.08–0.92·duty by STANCE_WEIGHT = 50 to keep contact slip small).

Chain conventions (3d.md §2.8; body frame x right, y forward, z up; sagittal angles positive
forward; H = body height, lengths as fractions of H):
* pelvis centre P = (lat, fwd, 0.530·H + vert) with lat/fwd/vert = channel·H_T (H_T = 0.53·H);
  R_pel = rotZXY(pelvisRot, pelvisTilt, pelvisList). Hip joints: (0, fwd, 0.530H + vert) +
  R_pel·(±0.0955·H, 0, 0) (the lateral sway moves the upper body only: torso, head, shoulders).
* thigh (0, sin θh, −cos θh)·0.245H; shank (0, sin(θh − θk), −cos(θh − θk))·0.246H; foot frame Rx(γ),
  γ = θh − θk + θa (ankleFlex θa).
Usage: python3 python/scripts/fit_boulic.py   (then python3 python/scripts/sync_shared.py)
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RV_BP = [0.5, 1.0, 1.5, 2.0, 2.3]
NH = 8
NG = 4096
# Winter fractions of H
THIGH, SHANK, ANKLE_H, HIP_H, HIP_W = 0.245, 0.246, 0.039, 0.530, 0.191
HT = 0.53
L_LEG = THIGH + SHANK
# rigid foot (fractions of H; from 1.8 m adult: heel 6 cm behind, ball 14 cm ahead of the ankle)
HEEL = np.array([-0.06, -0.0702]) / 1.8      # (y, z) relative to ankle, foot flat
BALL = np.array([0.14, -0.0702]) / 1.8
REACH = 0.995
STANCE_WEIGHT = 50.0
LEG = ("hipFlex", "kneeFlex", "ankleFlex")


def rot2(g, v):
    """Rotate sagittal (y, z) vector by foot pitch γ (Rx: +γ = toe up)."""
    c, s = np.cos(g), np.sin(g)
    return np.stack([c * v[0] - s * v[1], s * v[0] + c * v[1]], -1)


def rot_zxy(psi, th, ph):
    cps, sps, ct, st, cf, sf = np.cos(psi), np.sin(psi), np.cos(th), np.sin(th), np.cos(ph), np.sin(ph)
    return np.array([[cps * cf + sps * st * sf, sps * ct, cps * sf - sps * st * cf],
                     [-sps * cf + cps * st * sf, cps * ct, -sps * sf - cps * st * cf],
                     [-ct * sf, st, ct * cf]])


def smooth(u):
    return u * u * (3 - 2 * u)


def design(rv: float) -> dict:
    ph = np.arange(NG) / NG
    tc = 1.346 / np.sqrt(rv)
    duty = (0.752 * tc - 0.143) / tc
    stride = 1.346 * np.sqrt(rv) * HT                       # in H units
    p1, p2 = 0.12 * duty, 0.65 * duty
    pm = 0.5 * (p1 + p2)
    g_hs, g_to = np.deg2rad(15.0), -np.deg2rad(30.0 + 10.0 * rv)
    # pelvis channels (angles deg; translations H units here, stored /HT)
    a_rot, a_list, a_tilt = 3.0 * rv, 2.5 * rv, 1.0 * rv
    rot = -a_rot * np.cos(2 * np.pi * ph)
    lst = -a_list * np.cos(2 * np.pi * (ph - duty / 2))
    tilt = a_tilt * np.cos(4 * np.pi * (ph - 0.1))
    lat = 0.016 * rv * HT * np.cos(2 * np.pi * (ph - pm))
    fwd = -0.00637 * stride * np.sin(4 * np.pi * (ph - pm))
    hip_off = np.array([rot_zxy(*np.deg2rad([r, t, l])) @ np.array([HIP_W / 2, 0, 0]) for r, t, l in zip(rot, tilt, lst)])
    hip_y = fwd + hip_off[:, 1]                             # right hip, body frame
    hip_dz = hip_off[:, 2]

    def foot_world(phi, y_f):
        """Ankle (y, z) world-forward (minus nothing) and foot pitch for the right foot."""
        phi = np.mod(phi, 1.0)
        A = np.zeros((phi.size, 2))
        g = np.zeros(phi.size)
        a_flat = np.array([y_f, ANKLE_H])
        m = phi < p1
        u = phi[m] / p1
        g[m] = g_hs * (1 - u) ** 2
        heel_w = a_flat + HEEL
        A[m] = heel_w - rot2(g[m], HEEL)
        m = (phi >= p1) & (phi < p2)
        A[m] = a_flat
        m = (phi >= p2) & (phi < duty)
        u = (phi[m] - p2) / (duty - p2)
        g[m] = g_to * u * u
        ball_w = a_flat + BALL
        A[m] = ball_w - rot2(g[m], BALL)
        m = phi >= duty
        s = (phi[m] - duty) / (1 - duty)
        a_to = ball_w - rot2(np.array([g_to]), BALL)[0]
        a_hs = heel_w - rot2(np.array([g_hs]), HEEL)[0] + np.array([stride, 0.0])
        Wy = 1.125 * (s - ((2 * s - 1) ** 9 + 1) / 18)       # w = 1.125·(1 − (2s−1)^8), ∫w = 1
        A[m, 0] = a_to[0] + (a_hs[0] - a_to[0]) * Wy
        lift = (0.055 + 0.01 * rv) / 1.0
        A[m, 1] = a_to[1] + (a_hs[1] - a_to[1]) * smooth(s) + lift * np.sin(np.pi * s) ** 2
        g[m] = g_to + (g_hs - g_to) * smooth(s)
        return A, g

    cos4 = np.cos(4 * np.pi * (ph - pm))
    i_m = int(round(pm * NG)) % NG

    def solve(shift):
        """Hip vertical for the foot placed `shift` ahead of the hip at mid-flat (max mean height)."""
        y_f = stride * pm + hip_y[i_m] + shift
        A, gam = foot_world(ph, y_f)
        A_body_y = A[:, 0] - stride * ph                    # body frame (origin moves at V)
        zmax = np.full(NG, np.inf)
        for sh in (0, NG // 2):                             # right leg; left leg = same curves +0.5
            k = (np.arange(NG) + sh) % NG                   # leg phase index (left hip y = right hip y at ϕ+0.5)
            dy = A_body_y[k] - hip_y
            reach = REACH * L_LEG
            zc = np.where(np.abs(dy) < reach, A[k, 1] + np.sqrt(np.maximum(reach ** 2 - dy ** 2, 0)) - HIP_H - hip_dz,
                          -np.inf)
            zmax = np.minimum(zmax, np.where(ph[k] < duty, zc, np.inf))
        # amplitude a ≥ 0.015·RV·H_T (Boulic), c maximises the mean height (LP by scan)
        a_grid = np.linspace(0.015 * rv * HT, 0.04, 400)
        cs = np.array([np.min(zmax - a * cos4) for a in a_grid])
        j = int(np.argmax(cs))
        return float(cs[j]), float(a_grid[j]), A, gam, A_body_y

    shifts = np.linspace(-0.12, 0.12, 241)
    best = max(shifts, key=lambda d: solve(d)[0])
    c, a_v, A, gam, A_body_y = solve(best)
    vert = c + a_v * cos4
    hip_z = HIP_H + vert + hip_dz
    # IK (right leg)
    dy = A_body_y - hip_y
    dz = A[:, 1] - hip_z
    D = np.hypot(dy, dz)
    n_clamp = int(np.sum(D > REACH * L_LEG))              # swing only (contact legs are reachable by c)
    sc = np.minimum(1.0, REACH * L_LEG / D)
    dy, dz, D = dy * sc, dz * sc, D * sc
    ck = np.clip((D ** 2 - THIGH ** 2 - SHANK ** 2) / (2 * THIGH * SHANK), -1, 1)
    tk = np.arccos(ck)
    alpha = np.arctan2(dy, -dz)
    beta = np.arctan2(SHANK * np.sin(tk), THIGH + SHANK * np.cos(tk))
    th = alpha + beta
    ta = gam - (th - tk)
    # arms (evaluated at the contralateral leg phase by the model)
    a_s = 1.0 + 12.0 * rv
    sh = -3.0 + a_s * np.cos(2 * np.pi * (ph + 0.02))
    el = 12.0 + 6.0 * rv + 6.0 * rv * np.cos(2 * np.pi * (ph + 0.02))
    ch = {"hipFlex": np.rad2deg(th), "kneeFlex": np.rad2deg(tk), "ankleFlex": np.rad2deg(ta), "shoulderFlex": sh,
          "elbowFlex": el, "pelvisRot": rot, "pelvisList": lst, "pelvisTilt": tilt, "pelvisVert": vert / HT,
          "pelvisLat": lat / HT, "pelvisFwd": fwd / HT}
    weight = np.where((ph > 0.08 * duty) & (ph < 0.92 * duty), STANCE_WEIGHT, 1.0)
    return {"channels": ch, "weight": weight, "tc": tc, "duty": duty, "footFlat": [p1, p2], "stride": stride / HT,
            "hipDrop": -c / HT, "vertAmp": a_v / HT, "footShift": float(best) / HT, "minKneeStance": float(np.rad2deg(tk[(ph > p1) & (ph < p2)].min())), "swingClampedSamples": n_clamp}


def fit(x: np.ndarray, w: np.ndarray | None = None) -> dict:
    """8-harmonic least-squares fit of x and its derivative dx/dϕ, weighted by w (stance weight)."""
    ph = np.arange(NG) / NG
    n = np.arange(1, NH + 1)
    arg = 2 * np.pi * n * ph[:, None]
    B = np.hstack([np.ones((NG, 1)), np.cos(arg), np.sin(arg)])
    dB = np.hstack([np.zeros((NG, 1)), -2 * np.pi * n * np.sin(arg), 2 * np.pi * n * np.cos(arg)])
    xd = np.gradient(np.concatenate([x[-2:], x, x[:2]]), 1.0 / NG)[2:-2]
    w = np.ones(NG) if w is None else w
    sw = np.sqrt(w)[:, None]
    lam = 1.0 / (2 * np.pi * NH)                                   # derivative weight (per-unit-phase scale)
    M = np.vstack([B * sw, lam * dB * sw])
    y = np.concatenate([x * sw[:, 0], lam * xd * sw[:, 0]])
    c = np.linalg.lstsq(M, y, rcond=None)[0]
    return {"a0": float(c[0]), "a": [float(v) for v in c[1:NH + 1]], "b": [float(v) for v in c[NH + 1:]]}


def main() -> None:
    des = {rv: design(rv) for rv in RV_BP}
    names = list(des[RV_BP[0]]["channels"])
    out = {
        "schemaVersion": 1, "conventionVersion": 3,
        "description": "Pedestrian gait channels: x(phi) = a0 + sum_{n=1..8} a_n cos(2 pi n phi) + b_n sin(2 pi n phi), "
                       "phi in cycles; coefficients linear in RV between rvBreakpoints (clamped). Angles in degrees, "
                       "translations (pelvisVert/Lat/Fwd) in units of H_T = 0.53 H.",
        "provenance": {
            "script": "python/scripts/fit_boulic.py",
            "method": __doc__.strip(),
            "boulicFormulas": {"cycleTime": "T_c = 1.346 / sqrt(RV) s", "relativeStride": "1.346 * sqrt(RV) (x H_T)",
                               "supportDuration": "D_s = 0.752 T_c - 0.143 s (duty = D_s / T_c)",
                               "pelvisVert": "c(RV) + a(RV) cos(4 pi (phi - phiMidFlat)) [H_T]; a >= 0.015 RV (Boulic) and c chosen "
                                             "to maximise the mean hip height with every contact leg within 0.995 leg length",
                               "pelvisLat": "0.016 RV cos(2 pi (phi - phiMidFlat)) [H_T] (upper body only)",
                               "pelvisFwd": "-0.00637 * stride * sin(4 pi (phi - phiMidFlat)) (torso speed +-8 %)",
                               "pelvisRot": "-3 RV cos(2 pi phi) deg", "pelvisList": "-2.5 RV cos(2 pi (phi - duty/2)) deg",
                               "pelvisTilt": "RV cos(4 pi (phi - 0.1)) deg",
                               "shoulderFlex": "-3 + (1 + 12 RV) cos(2 pi (phi + 0.02)) deg (at the contralateral leg phase)",
                               "elbowFlex": "12 + 6 RV + 6 RV cos(2 pi (phi + 0.02)) deg"},
            "sources": ["R. Boulic, N. Magnenat-Thalmann, D. Thalmann, The Visual Computer 6(6), 1990",
                        "V. C. Chen, The Micro-Doppler Effect in Radar, Artech House 2011, ch. 4",
                        "D. A. Winter, Biomechanics and Motor Control of Human Movement, 4th ed., 2009 (segment lengths)"],
            "quality": "estimate (Boulic-structured synthesis, not a digitisation of the 1990 figures)",
            "forwardTranslationCorrection": "none needed (stance no-slip holds by construction)"},
        "rvBreakpoints": RV_BP, "nHarmonics": NH,
        "segments": {"unit": "fraction of H", "thigh": THIGH, "shank": SHANK, "ankleHeight": ANKLE_H, "hipHeight": HIP_H,
                     "hipWidth": HIP_W, "shoulderWidth": 0.259, "shoulderHeight": 0.818, "headCentre": 0.936,
                     "upperArm": 0.186, "forearmHand": 0.254, "HT": HT},
        "contactModel": {"unit": "fraction of duty (support fraction)", "heelRockerEnd": 0.12, "forefootStart": 0.65,
                         "heelOffset": list(HEEL * 1.8), "ballOffset": list(BALL * 1.8), "offsetsFor": "H = 1.8 m, (y, z) "
                         "relative to the ankle in the foot frame Rx(gamma)",
                         "contactPoint": "heel on [0, heelRockerEnd), ankle (foot flat) on [heelRockerEnd, forefootStart), "
                                         "ball on [forefootStart, 1) of the support phase"},
        "derived": {str(rv): {k: des[rv][k] for k in ("tc", "duty", "footFlat", "stride", "hipDrop", "vertAmp", "minKneeStance", "swingClampedSamples")}
                    for rv in RV_BP},
        "channels": {n: [fit(des[rv]["channels"][n], des[rv]["weight"] if n in LEG else None) for rv in RV_BP]
                     for n in names},
    }
    p = ROOT / "shared" / "gait_boulic.json"
    txt = json.dumps(out, indent=1)
    import re
    txt = re.sub(r"\[\s*(-?[\d.eE+-]+(?:,\s*-?[\d.eE+-]+)*)\s*\]", lambda m: "[" + ",".join(x.strip() for x in m.group(1).split(",")) + "]", txt)
    p.write_text(txt + "\n")
    for rv in RV_BP:
        d = des[rv]
        print(f"RV {rv}: Tc {d['tc']:.3f} duty {d['duty']:.3f} hipDrop {d['hipDrop']*HT*1.8*100:.1f} cm(H=1.8) "
              f"bob ±{d['vertAmp']*HT*1.8*100:.1f} cm "
              f"minKnee {d['minKneeStance']:.1f}° clamped {d['swingClampedSamples']}")
    print("wrote", p)


if __name__ == "__main__":
    main()
