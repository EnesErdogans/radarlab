r"""3-D scene with a mounted radar (docs/design/3d.md §2.6, §6.2): targets (TargetSpec dicts,
:class:`radarlab.targets.Target3D` or legacy :class:`radarlab.scene.Target`) → per-(TX, chirp)
:class:`ScatterSamples` in the radar frame M for :func:`radarlab.signal.synthesize_cube`.

* Mount: ``Scene3D(mount=...)`` or, if omitted, ``cfg.mount`` (identity when absent, D9).
* Legacy targets are interpreted in the world frame: their scatterers are moved through the mount;
  ``iso`` amplitude √rcs·e^{jφ0}; ``line`` √rcs·sinc(k·seg·û)·e^{jφ0} (seg rotated into M).
* Sample order = target order, then emission order within the target (3d.md §1.10). Labels =
  target index in the scene (Swerling gains are drawn per label).
* Occlusion: per frame at t_mid = t_frame + M·Te/2; ``scene_occlusion=True`` also tests the other
  targets' occluder boxes.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable

import numpy as np

from .config import C0, RadarConfig
from .geom import MountPose
from .scene import Target
from .targets import Target3D, from_spec


@dataclass
class ScatterSamples:
    """pos (S,T,3) and vel (S,T,3) in M; complex amplitude amp (S,T) (before the range law and
    Swerling); label (S,) target index; names (S,)."""

    pos: np.ndarray
    vel: np.ndarray
    amp: np.ndarray
    label: np.ndarray
    names: list = field(default_factory=list)

    @property
    def n(self) -> int:
        return int(self.pos.shape[0])


def pattern_gain(cfg: RadarConfig, u_out: np.ndarray, u_in: np.ndarray) -> np.ndarray:
    """Antenna pattern factor √(G_t(û_out)·G_r(û_in)) (3d.md §5.1). G1: isotropic → 1."""
    return np.ones(np.shape(u_out)[:-1])


class Scene3D:
    def __init__(self, targets: Iterable = (), mount: "MountPose | dict | None" = None,
                 scene_occlusion: bool = False) -> None:
        self.targets: list = []
        for i, tg in enumerate(targets):
            self.add(tg)
        self.mount = None if mount is None else MountPose.from_dict(mount)
        self.scene_occlusion = bool(scene_occlusion)

    def add(self, tg) -> "Scene3D":
        if isinstance(tg, dict):
            tg = from_spec(tg)
        if not isinstance(tg, (Target3D, Target)):
            raise TypeError(f"unsupported target {type(tg)}")
        self.targets.append(tg)
        return self

    def mount_for(self, cfg: RadarConfig) -> MountPose:
        return self.mount if self.mount is not None else cfg.mount_pose

    def samples(self, cfg: RadarConfig, t, t_occ: float | None = None) -> ScatterSamples:
        t = np.atleast_1d(np.asarray(t, float)).reshape(-1)
        mount = self.mount_for(cfg)
        Rm = mount.R
        pos, vel, amp, lab, names = [], [], [], [], []
        boxes = []
        if self.scene_occlusion:
            t0 = float(0.5 * (t.min() + t.max())) if t_occ is None else t_occ
            boxes = [[b for b in tg.occluders_world(t0)] if isinstance(tg, Target3D) else [] for tg in self.targets]
        for i, tg in enumerate(self.targets):
            if isinstance(tg, Target3D):
                extra = [b for j, bl in enumerate(boxes) if j != i for b in bl] if self.scene_occlusion else None
                s = tg.samples(t, mount, cfg.fc, cfg.pol_tx, cfg.pol_rx, t_occ, extra)
                pos.append(s.pos), vel.append(s.vel), amp.append(s.amp)
                names += [f"{i}:{n}" for n in s.names]
                lab.append(np.full(s.pos.shape[0], i))
            else:
                sc = tg.scatterers(t)
                p = (sc.pos - mount.position) @ Rm
                v = sc.vel @ Rm
                a = np.sqrt(sc.rcs).astype(complex) * np.exp(1j * sc.phase0)[:, None]
                if sc.seg is not None and np.any(sc.seg):
                    seg = sc.seg @ Rm
                    R = np.maximum(np.linalg.norm(p, axis=-1), 1e-12)
                    Phi = 2 * np.pi / cfg.wavelength * np.einsum("stj,stj->st", seg, p) / R
                    a = a * np.sinc(Phi / np.pi)
                pos.append(p), vel.append(v), amp.append(a)
                names += [f"{i}:legacy{j}" for j in range(sc.n)]
                lab.append(np.full(sc.n, i))
        if not pos:
            z = np.zeros((0, t.size, 3))
            return ScatterSamples(z, z.copy(), np.zeros((0, t.size), complex), np.zeros(0, int))
        return ScatterSamples(np.concatenate(pos), np.concatenate(vel), np.concatenate(amp),
                              np.concatenate(lab).astype(int), names)

    def truth(self, cfg: RadarConfig, t: float) -> list[dict]:
        """Per target: body position in W and radar-frame observables of the body origin (§5.5 truthM)."""
        mount = self.mount_for(cfg)
        out = []
        for tg in self.targets:
            if isinstance(tg, Target3D):
                p, v, _, _ = tg.body_state(np.array([t]))
                pw, vw = p[0], v[0]
            else:
                pw = tg.center(np.array([t]))[0]
                vw = np.zeros(3)
            o = mount.observables(pw, vw)
            out.append({"pW": pw, "R": float(o["R"]), "theta": float(o["theta"]), "phi": float(o["phi"]),
                        "vr": float(o["vr"]), "uX": float(o["u"][0]), "uZ": float(o["u"][2]),
                        "groundRange": float(np.hypot(pw[0] - mount.position[0], pw[1] - mount.position[1])),
                        "heightW": float(pw[2])})
        return out
