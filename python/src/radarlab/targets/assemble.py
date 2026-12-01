r"""Composite-target assembly (docs/design/3d.md §1.5–1.6, §2.6–2.7).

A class emits body-frame **parts** (primitive spec + reference point c_B(t), part frame R_BP(t)
(columns ê1, ê2, ê3 in the body frame) and analytic body-frame velocity ḃ(t)). They are composed to
the world with the body pose:

    c_W = p_B + R_WB·c_B,  R_WP = R_WB·R_BP,  v_W = v_B + ω_W × (R_WB·c_B) + R_WB·ḃ.

Samples (per time): ŝ_W = (p_R − c_W)/|p_R − c_W|; local ŝ = R_WPᵀ·ŝ_W, ê_t,r = R_WPᵀ·R_WM·ê_t,r(M);
(σ, m, q, V, sign) from :func:`radarlab.em.batch.evaluate_batch`; phase centre p_W = c_W + R_WP·q;
a = sign·√(σ·10^(rcsScaleDb/10))·m·V·O (sign = sign of the sinc product in σ_PEC, the physical-optics
amplitude; see :func:`radarlab.em.primitives.po_sign`). Sample position/velocity are reported in the radar frame M.
Occlusion O is evaluated once per frame at ``t_occ`` (box occluders of the same target; scene
option: of all targets).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ..em.batch import evaluate_batch
from ..geom import MountPose
from .occlusion import segment_hits_box


@dataclass
class Part:
    spec: dict                 # kind, dims, material, twoSided, host, name, ...
    c: np.ndarray              # (T, 3) body frame
    R: np.ndarray              # (T, 3, 3) body ← part (columns = part axes in the body frame)
    v: np.ndarray              # (T, 3) body-frame velocity ḃ


@dataclass
class Box:
    c: np.ndarray              # (T, 3) body frame
    R: np.ndarray              # (T, 3, 3)
    half: np.ndarray           # (3,)
    opaque: bool = True
    name: str = ""


def const_part(spec: dict, T: int) -> Part:
    """Static part from a PrimitiveSpec with ``c`` and ``axes`` (rows) in the body frame."""
    c = np.asarray(spec.get("c", (0.0, 0.0, 0.0)), float)
    A = np.asarray(spec.get("axes", np.eye(3)), float)
    s = {k: v for k, v in spec.items() if k not in ("c", "axes")}
    return Part(s, np.tile(c, (T, 1)), np.tile(A.T, (T, 1, 1)), np.zeros((T, 3)))


def axes_rows_to_cols(rows) -> np.ndarray:
    return np.asarray(rows, float).T


@dataclass
class WorldPrim:
    spec: dict
    c: np.ndarray              # (T, 3) world
    R: np.ndarray              # (T, 3, 3) world ← part
    v: np.ndarray              # (T, 3) world velocity of the reference point


@dataclass
class TargetSamples:
    pos: np.ndarray            # (P, T, 3) phase centres in M
    vel: np.ndarray            # (P, T, 3) in M
    amp: np.ndarray            # (P, T) complex (no range law, no Swerling)
    visible: np.ndarray        # (P, T) bool self-visibility V
    occluded: np.ndarray       # (P,) bool O = 0 (per frame)
    sigma: np.ndarray          # (P, T)
    m: np.ndarray              # (P, T) complex
    pos_w: np.ndarray          # (P, T, 3) phase centres in W
    names: list = field(default_factory=list)


class Target3D:
    """Base class of every 3-D target (TargetSpec, 3d.md §2.1)."""

    cls = "custom"

    def __init__(self, spec: dict, traj, att, params: dict, seed: int = 0, rcs_scale_db: float = 0.0,
                 swerling: int = 0, tid: int = 0) -> None:
        self.spec, self.traj, self.att, self.params = spec, traj, att, params
        self.seed, self.rcs_scale_db, self.swerling, self.id = int(seed), float(rcs_scale_db), int(swerling), int(tid)
        if self.swerling not in (0, 1, 3):
            raise ValueError("swerling must be 0, 1 or 3 (SW2/SW4 removed, 3d.md §4)")
        self.setup()

    def setup(self) -> None:
        """Draws and derived constants (called once)."""

    # ---- class interface
    def parts(self, t: np.ndarray, ctx: dict) -> list[Part]:  # pragma: no cover
        raise NotImplementedError

    def occluders(self, t: np.ndarray) -> list[Box]:
        return []

    # ---- body pose
    def body_state(self, t):
        t = np.atleast_1d(np.asarray(t, float)).reshape(-1)
        p, v, a = self.traj.state(t)
        R, w, ang = self.att.pose(self.traj, t)
        return p, v, R, w

    def primitives_world(self, t, mount: MountPose | None = None) -> list[WorldPrim]:
        t = np.atleast_1d(np.asarray(t, float)).reshape(-1)
        p, v, R, w = self.body_state(t)
        ctx = {"mount": mount or MountPose(), "p": p, "R": R}
        out = []
        for part in self.parts(t, ctx):
            rc = np.einsum("tij,tj->ti", R, part.c)
            cw = p + rc
            Rw = R @ part.R
            vw = v + np.cross(w, rc) + np.einsum("tij,tj->ti", R, part.v)
            out.append(WorldPrim(part.spec, cw, Rw, vw))
        return out

    def occluders_world(self, t_occ: float) -> list[Box]:
        t = np.array([float(t_occ)])
        boxes = self.occluders(t)
        if not boxes:
            return []
        p, v, R, w = self.body_state(t)
        return [Box(p + np.einsum("tij,tj->ti", R, b.c), R @ b.R, np.asarray(b.half, float), b.opaque, b.name)
                for b in boxes]

    def samples(self, t, mount: MountPose | None, f_hz: float, e_tx=(1.0, 0.0, 0.0), e_rx=(1.0, 0.0, 0.0),
                t_occ: float | None = None, extra_occluders: list[Box] | None = None) -> TargetSamples:
        """Primitive samples at times ``t`` (3d.md §2.6). ``t_occ``: frame time for the box test
        (default: the middle of ``t``)."""
        mount = mount or MountPose()
        t = np.atleast_1d(np.asarray(t, float)).reshape(-1)
        T = t.size
        prims = self.primitives_world(t, mount)
        Rm = mount.R
        et_w, er_w = Rm @ np.asarray(e_tx, float), Rm @ np.asarray(e_rx, float)
        scale = np.sqrt(10 ** (self.rcs_scale_db / 10))
        P = len(prims)
        pos_w = np.zeros((P, T, 3))
        vel_w = np.zeros((P, T, 3))
        amp = np.zeros((P, T), complex)
        vis = np.zeros((P, T), bool)
        sig = np.zeros((P, T))
        mm = np.zeros((P, T), complex)
        for i, pr in enumerate(prims):
            d = mount.position - pr.c
            s_w = d / np.linalg.norm(d, axis=-1, keepdims=True)
            Rt = np.swapaxes(pr.R, -1, -2)
            s_l = np.einsum("tij,tj->ti", Rt, s_w)
            e_t = np.einsum("tij,j->ti", Rt, et_w)
            e_r = np.einsum("tij,j->ti", Rt, er_w)
            sg, m, q, V, sgn = evaluate_batch(pr.spec, s_l, f_hz, e_t, e_r, with_sign=True)
            pos_w[i] = pr.c + np.einsum("tij,tj->ti", pr.R, q)
            vel_w[i] = pr.v
            amp[i] = scale * sgn * np.sqrt(sg) * m
            vis[i], sig[i], mm[i] = V, sg, m
        occ = self.occlusion(t, mount, f_hz, e_tx, e_rx, t_occ, extra_occluders)
        amp[occ] = 0
        pos_m = (pos_w - mount.position) @ Rm
        vel_m = vel_w @ Rm
        return TargetSamples(pos_m, vel_m, amp, vis, occ, sig, mm, pos_w,
                             [pr.spec.get("name", pr.spec["kind"]) for pr in prims])

    def occlusion(self, t, mount: MountPose, f_hz: float, e_tx, e_rx, t_occ: float | None = None,
                  extra_occluders: list[Box] | None = None) -> np.ndarray:
        """O = 0 flags (P,) at t_occ (phase centres evaluated at t_occ)."""
        t = np.atleast_1d(np.asarray(t, float)).reshape(-1)
        if t_occ is None:
            t_occ = float(0.5 * (t.min() + t.max()))
        own = [b for b in self.occluders_world(t_occ)]
        others = list(extra_occluders or [])
        if not any(b.opaque for b in own + others):
            prims = self.primitives_world(np.array([t_occ]), mount)
            return np.zeros(len(prims), bool)
        prims = self.primitives_world(np.array([t_occ]), mount)
        Rm = mount.R
        et_w, er_w = Rm @ np.asarray(e_tx, float), Rm @ np.asarray(e_rx, float)
        out = np.zeros(len(prims), bool)
        for i, pr in enumerate(prims):
            d = mount.position - pr.c[0]
            s_w = d / np.linalg.norm(d)
            Rt = pr.R[0].T
            _, _, q, _ = evaluate_batch(pr.spec, (Rt @ s_w)[None], f_hz, (Rt @ et_w)[None], (Rt @ er_w)[None])
            Q = pr.c[0] + pr.R[0] @ q[0]
            host = pr.spec.get("host")
            for j, b in enumerate(own):
                if not b.opaque or (host is not None and j == host):
                    continue
                if segment_hits_box(Q, mount.position, b.c[0], b.R[0], b.half):
                    out[i] = True
                    break
            if not out[i]:
                for b in others:
                    if b.opaque and segment_hits_box(Q, mount.position, b.c[0], b.R[0], b.half):
                        out[i] = True
                        break
        return out

    def to_spec(self) -> dict:
        return self.spec
