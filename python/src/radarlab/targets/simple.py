"""Simple classes (3d.md §2.8): point (iso), sphere, corner (trihedral aimed at the radar at t = 0),
custom (static primitive list + occluder boxes in the body frame)."""
from __future__ import annotations

import numpy as np

from ..geom.frames import segment_frame
from .assemble import Box, Part, Target3D, const_part


class PointTarget3D(Target3D):
    cls = "point"

    def parts(self, t, ctx):
        return [const_part({"kind": "iso", "rcs": float(self.params["rcs"]), "name": "point"}, t.size)]


class SphereTarget3D(Target3D):
    cls = "sphere"

    def parts(self, t, ctx):
        return [const_part({"kind": "sphere", "radius": float(self.params["radius"]),
                            "material": self.params["material"], "name": "sphere"}, t.size)]


class CornerTarget3D(Target3D):
    """Trihedral; with ``aimAtRadar`` its symmetry axis ê3 = ŝ_W at t = 0 (fixed in the body frame).
    Axes: ê1 = normalize(ẑ × ê3) (x̂ if ê3 ∥ ẑ), ê2 = ê3 × ê1."""

    cls = "corner"

    def parts(self, t, ctx):
        spec = {"kind": "trihedral", "a": float(self.params["a"]), "material": self.params["material"], "name": "corner"}
        A = np.eye(3)
        if self.params.get("aimAtRadar", True):
            p0, _, R0, _ = self.body_state(np.array([0.0]))
            d = ctx["mount"].position - p0[0]
            e3w = d / np.linalg.norm(d)
            e3 = R0[0].T @ e3w
            e1 = np.cross([0.0, 0.0, 1.0], e3)
            n = np.linalg.norm(e1)
            e1 = np.array([1.0, 0.0, 0.0]) if n < 1e-12 else e1 / n
            A = np.array([e1, np.cross(e3, e1), e3])
        return [const_part(dict(spec, axes=A.tolist()), t.size)]


class CustomTarget3D(Target3D):
    cls = "custom"

    def parts(self, t, ctx):
        return [const_part(p, t.size) for p in self.spec.get("primitives", [])]

    def occluders(self, t):
        out = []
        for o in self.spec.get("occluders", []):
            A = np.asarray(o.get("axes", np.eye(3)), float).T
            out.append(Box(np.tile(np.asarray(o["c"], float), (t.size, 1)), np.tile(A, (t.size, 1, 1)),
                           np.asarray(o["half"], float), bool(o.get("opaque", True)), o.get("name", "")))
        return out


class CarTarget3D(CustomTarget3D):
    """Car (3d.md §2.8): static curved panels, plates, retroreflectors and wheels from
    ``shared/targets.json`` (params.primitives / params.occluders)."""

    cls = "car"

    def setup(self):
        self.spec = dict(self.spec, primitives=self.params["primitives"], occluders=self.params["occluders"])


def tube_axes(d) -> np.ndarray:
    """Rows (ê1 = d̂, ê2, ê3) for a cylinder/wire along d (right-handed)."""
    F = segment_frame(d)
    return np.stack([F[..., 2, :], F[..., 0, :], F[..., 1, :]], -2)
