r"""Material library (docs/design/3d.md §3), loaded from ``shared/materials.json``.

Models: pec, constant, conductor (optional σ⊥ → anisotropic), debye, itu (ITU-R P.2040-3),
table (linear in f, clamped), layered (§3.3 recursion), alias.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import numpy as np

from ..shared import load_materials
from .fresnel import layered_gamma, normalize_gamma

EPS0 = 8.8541878128e-12


class MaterialWarning(UserWarning):
    """Material evaluated outside its documented validity range."""


@dataclass(frozen=True)
class Material:
    id: str
    name: str
    model: dict
    source: str
    quality: str

    # -------------------------------------------------------------- queries
    @property
    def kind(self) -> str:
        return self.model["type"]

    def resolved(self) -> "Material":
        """Follow ``alias`` chains."""
        m = self
        while m.kind == "alias":
            m = get_material(m.model["base"])
        return m

    @property
    def is_pec(self) -> bool:
        return self.resolved().kind == "pec"

    @property
    def anisotropic(self) -> bool:
        r = self.resolved()
        return r.kind == "conductor" and "sigmaPerp" in r.model

    def eps(self, f_hz: float, perp: bool = False) -> complex:
        """Bulk relative permittivity at f (``perp`` selects σ⊥ of an anisotropic conductor)."""
        r = self.resolved()
        m, k = r.model, r.kind
        f = float(f_hz)
        if k == "constant":
            return complex(m["eps"][0], m["eps"][1])
        if k == "conductor":
            sig = m["sigmaPerp"] if (perp and "sigmaPerp" in m) else m["sigma"]
            return complex(m.get("epsInf", 1.0), -sig / (2 * np.pi * f * EPS0))
        if k == "debye":
            return complex(m["epsInf"] + (m["epsS"] - m["epsInf"]) / (1 + 1j * (f / 1e9) / m["fRelaxGHz"])
                           - 1j * m["sigma"] / (2 * np.pi * f * EPS0))
        if k == "itu":
            fg = f / 1e9
            lo, hi = m["validGHz"]
            if not lo <= fg <= hi:
                warnings.warn(f"material {self.id}: {fg} GHz outside ITU validity {lo}-{hi} GHz",
                              MaterialWarning, stacklevel=2)
            return complex(m["a"] * fg ** m["b"], -17.98 * m["c"] * fg ** m["d"] / fg)
        if k == "table":
            fg = f / 1e9
            fx = np.asarray(m["fGHz"], float)
            e = np.asarray(m["eps"], float)
            return complex(float(np.interp(fg, fx, e[:, 0])), float(np.interp(fg, fx, e[:, 1])))
        raise ValueError(f"material {self.id} ({k}) has no bulk permittivity")

    def gamma(self, f_hz: float, theta0, perp: bool = False):
        """Raw (Γ_TE, Γ_TM) seen from air at incidence angle θ0 [rad] (arrays broadcast)."""
        r = self.resolved()
        k = r.kind
        th = np.asarray(theta0, float)
        if k == "pec":
            one = np.ones(th.shape, np.complex128)
            return (-one)[()], one[()]
        if k == "layered":
            eps_l, d_l = [], []
            for lay in r.model["layers"]:
                eps_l.append(complex(*lay["eps"]) if "eps" in lay else get_material(lay["material"]).eps(f_hz, perp))
                d_l.append(float(lay["thickness"]))
            b = r.model["backing"]
            back = "pec" if b == "pec" else (1.0 + 0j if b == "air" else _backing_eps(b, f_hz, perp))
            return layered_gamma(eps_l, d_l, back, f_hz, th)
        return layered_gamma([], [], r.eps(f_hz, perp), f_hz, th)

    def gamma_tilde(self, f_hz: float, theta0, perp: bool = False):
        """Normalised (Γ̃_TE, Γ̃_TM) = (−Γ_TE, Γ_TM); PEC → (1, 1)."""
        return normalize_gamma(*self.gamma(f_hz, theta0, perp))


def _backing_eps(mid: str, f_hz: float, perp: bool):
    m = get_material(mid)
    return "pec" if m.is_pec else m.eps(f_hz, perp)


@lru_cache(maxsize=None)
def _library() -> dict[str, Material]:
    d: dict[str, Any] = load_materials()
    return {e["id"]: Material(e["id"], e["name"], e["model"], e["source"], e["quality"]) for e in d["materials"]}


def get_material(mid: "str | Material") -> Material:
    if isinstance(mid, Material):
        return mid
    try:
        return _library()[mid]
    except KeyError:
        raise KeyError(f"unknown material {mid!r}") from None


def material_ids() -> list[str]:
    return list(_library())
