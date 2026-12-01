r"""Scattering primitives (docs/design/3d.md §2.4): σ_PEC(ŝ, λ), visibility V, phase centre q
and material factor m, evaluated in the primitive's local frame.

PrimitiveSpec common fields: ``kind``, ``c`` [3] (parent frame), ``axes`` [[ê1],[ê2],[ê3]]
(rows, parent frame), ``material`` (id; ignored by ``iso``/``line``), ``twoSided`` (plate),
``host`` (occluder index | None), ``fibreAxis`` (local, default ê1). Dimension fields per kind:

==============  ==================================================
iso             rcs
line            rcs, seg [3] (local vector, full length)
sphere          radius                     (= ellipsoid with equal semi-axes)
ellipsoid       semiAxes [a1, a2, a3]
plate           a (along ê1), b (along ê2)
curvedPanel     a, b, rho1, rho2
cylinder        radius, length (axis ê1)
wire            length, radius (axis ê1)
blade           length (ê1), chord (ê2), edgeRadius
dihedral        a (fold, ê1), b (face width); bisector ê3
trihedral       a (edge); symmetry axis ê3
==============  ==================================================

Conventions fixed here (TS must match):
* If V = 0 the result is σ = 0, m = 0, q = 0.
* θ_loc: plate acos(|s3|); cylinder asin(|s1|); curvedPanel atan2(|ŝ × n̂_s|, ŝ·n̂_s).
* trihedral: χ = acos(s3), visible iff χ < 54.7356° (deg → rad by π/180), σ uses cos(χ)^q.
* blade: the plate term (two-sided) wins ties; the wire term is chosen only if
  |√σ_w·m_w| > |√σ_p·m_p|. ``term`` reports the choice.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .polarization import (material_factor_dihedral, material_factor_single, material_factor_trihedral,
                           material_factor_wire)

C0 = 299792458.0
TRIHEDRAL_Q = 11.1434
TRIHEDRAL_MAX = np.deg2rad(54.7356)
PRIMITIVE_KINDS = ("iso", "line", "sphere", "ellipsoid", "plate", "curvedPanel", "cylinder", "wire",
                   "blade", "dihedral", "trihedral")
_E1 = np.array([1.0, 0.0, 0.0])
_E3 = np.array([0.0, 0.0, 1.0])


@dataclass
class PrimitiveResult:
    sigma: float                      # σ_PEC [m²]
    m: complex                        # material/polarization factor
    q: np.ndarray = field(default_factory=lambda: np.zeros(3))   # phase centre, local frame
    visible: bool = True
    term: str | None = None           # blade only: "plate" | "wire"

    @property
    def amplitude(self) -> complex:
        """√σ·m·V (before rcsScaleDb, occlusion and Swerling)."""
        return complex(np.sqrt(self.sigma) * self.m) if self.visible else 0j


def sinc(x: float) -> float:
    return 1.0 if abs(x) < 1e-12 else float(np.sin(x) / x)


def _hidden() -> PrimitiveResult:
    return PrimitiveResult(0.0, 0j, np.zeros(3), False)


def _plate(a, b, s, k, lam, two_sided, mat, f, et, er, fib):
    s1, s2, s3 = s
    vis = s3 != 0 if two_sided else s3 > 0
    if not vis:
        return _hidden()
    sig = 4 * np.pi * (a * b / lam) ** 2 * s3 * s3 * sinc(k * a * s1) ** 2 * sinc(k * b * s2) ** 2
    n = np.array([0.0, 0.0, 1.0 if s3 > 0 else -1.0])
    th = float(np.arccos(min(1.0, abs(s3))))
    return PrimitiveResult(float(sig), material_factor_single(mat, f, s, n, th, et, er, fib))


def _wire(L, rw, s, k, lam, mat, f, et, er):
    sig = np.pi * L * L / ((np.pi / 2) ** 2 + np.log(lam / (1.78 * np.pi * rw)) ** 2) * sinc(k * L * s[0]) ** 2
    return PrimitiveResult(float(sig), material_factor_wire(mat, f, s, _E1, et, er))


def evaluate_local(spec: dict, s, f_hz: float, e_tx, e_rx) -> PrimitiveResult:
    """Evaluate a primitive for LOS ŝ and polarization vectors given in its **local** frame."""
    s = np.asarray(s, float)
    s1, s2, s3 = (float(x) for x in s)
    lam = C0 / f_hz
    k = 2 * np.pi / lam
    kind = spec["kind"]
    mat = spec.get("material", "pec")
    fib = spec.get("fibreAxis", _E1)
    if kind == "iso":
        return PrimitiveResult(float(spec["rcs"]), 1 + 0j)
    if kind == "line":
        seg = np.asarray(spec["seg"], float)
        return PrimitiveResult(float(spec["rcs"]) * sinc(k * float(seg @ s)) ** 2, 1 + 0j)
    if kind in ("sphere", "ellipsoid"):
        a = np.full(3, float(spec["radius"])) if kind == "sphere" else np.asarray(spec["semiAxes"], float)
        a2 = a * a
        den = float(a2 @ (s * s))
        sig = np.pi * a2[0] * a2[1] * a2[2] / den ** 2
        q = a2 * s / np.sqrt(den)
        return PrimitiveResult(float(sig), material_factor_single(mat, f_hz, s, s, 0.0, e_tx, e_rx, fib), q)
    if kind == "plate":
        return _plate(spec["a"], spec["b"], s, k, lam, bool(spec.get("twoSided", False)), mat, f_hz, e_tx, e_rx, fib)
    if kind == "curvedPanel":
        if not s3 > 0:
            return _hidden()
        a, b, r1, r2 = (float(spec[x]) for x in ("a", "b", "rho1", "rho2"))
        g1, g2 = np.arctan2(s1, s3), np.arctan2(s2, s3)
        T, gb = [], []
        for g, d, r in ((g1, a, r1), (g2, b, r2)):
            al = np.arcsin(min(1.0, d / (2 * r)))
            de = np.sqrt(lam / r)
            T.append(1.0 if abs(g) <= al else 1.0 / (1.0 + ((abs(g) - al) / de) ** 2) ** 2)
            gb.append(float(np.clip(g, -al, al)))
        sig = np.pi * r1 * r2 * T[0] * T[1]
        q = np.array([r1 * np.sin(gb[0]), r2 * np.sin(gb[1]),
                      -r1 * (1 - np.cos(gb[0])) - r2 * (1 - np.cos(gb[1]))])
        ns = np.array([np.sin(gb[0]), np.sin(gb[1]), np.cos(gb[0]) * np.cos(gb[1])])
        ns = ns / np.sqrt(ns @ ns)
        c = np.cross(s, ns)
        th = float(np.arctan2(np.sqrt(c @ c), float(s @ ns)))
        return PrimitiveResult(float(sig), material_factor_single(mat, f_hz, s, ns, th, e_tx, e_rx, fib), q)
    if kind == "cylinder":
        if not abs(s1) < 1:
            return _hidden()
        ra, L = float(spec["radius"]), float(spec["length"])
        sig = k * ra * L * L * np.sqrt(1 - s1 * s1) * sinc(k * L * s1) ** 2
        nc = s - s1 * _E1
        nc = nc / np.sqrt(nc @ nc)
        th = float(np.arcsin(abs(s1)))
        return PrimitiveResult(float(sig), material_factor_single(mat, f_hz, s, nc, th, e_tx, e_rx, fib), ra * nc)
    if kind == "wire":
        return _wire(float(spec["length"]), float(spec["radius"]), s, k, lam, mat, f_hz, e_tx, e_rx)
    if kind == "blade":
        L, w, re = float(spec["length"]), float(spec["chord"]), float(spec["edgeRadius"])
        p = _plate(L, w, s, k, lam, True, mat, f_hz, e_tx, e_rx, fib)
        wr = _wire(L, re, s, k, lam, mat, f_hz, e_tx, e_rx)
        ap = abs(np.sqrt(p.sigma) * p.m) if p.visible else 0.0
        aw = abs(np.sqrt(wr.sigma) * wr.m)
        out = wr if aw > ap else p
        out = PrimitiveResult(out.sigma, out.m, np.zeros(3), True, "wire" if aw > ap else "plate")
        return out
    if kind == "dihedral":
        g = float(np.arctan2(s2, s3))
        if not (s3 > 0 and abs(g) < np.pi / 4):
            return _hidden()
        a, b = float(spec["a"]), float(spec["b"])
        sig = (4 * np.pi / lam ** 2) * (2 * a * b * np.cos(np.pi / 4 + abs(g)) * np.sqrt(1 - s1 * s1)) ** 2 \
            * sinc(k * a * s1) ** 2
        return PrimitiveResult(float(sig), material_factor_dihedral(mat, f_hz, s, _E1, g, e_tx, e_rx, fib))
    if kind == "trihedral":
        chi = float(np.arccos(np.clip(s3, -1.0, 1.0)))
        if not chi < TRIHEDRAL_MAX:
            return _hidden()
        a = float(spec["a"])
        sig = 4 * np.pi * a ** 4 / (3 * lam ** 2) * np.cos(chi) ** TRIHEDRAL_Q
        return PrimitiveResult(float(sig), material_factor_trihedral(mat, f_hz, s, e_tx, e_rx))
    raise ValueError(f"unknown primitive kind {kind!r}")


def evaluate_primitive(spec: dict, s_parent, f_hz: float, e_tx=(1.0, 0.0, 0.0),
                       e_rx=(1.0, 0.0, 0.0)) -> PrimitiveResult:
    """Evaluate with ŝ and ê_t, ê_r given in the **parent** frame (rotated by ``spec['axes']``,
    rows = ê1, ê2, ê3 in the parent frame; default identity)."""
    A = np.asarray(spec.get("axes", np.eye(3)), float)
    return evaluate_local(spec, A @ np.asarray(s_parent, float), f_hz, A @ np.asarray(e_tx, float),
                          A @ np.asarray(e_rx, float))


def po_sign(spec: dict, s_local, f_hz: float) -> float:
    """Sign of the sinc product inside σ_PEC (physical-optics amplitude = sign·√σ; G1 convention,
    docs/design/3d.md §2.6 as resolved in G1): plate sinc(k·a·s1)·sinc(k·b·s2); line sinc(k·seg·ŝ);
    cylinder and wire sinc(k·L·s1); dihedral sinc(k·a·s1); blade: the sign of the chosen term;
    every other kind +1. The coherent sum of a blade then equals the Martin & Mulgrew line integral
    (signed sinc), and the flash spectrum ends at the tip velocity."""
    from .batch import evaluate_batch
    s = np.asarray(s_local, float)[None]
    e = np.array([[1.0, 0.0, 0.0]])
    return float(evaluate_batch(spec, s, f_hz, e, e, with_sign=True)[4][0])


def coherent_rcs(prims: list[dict], s_parent, f_hz: float, e_tx=(1.0, 0.0, 0.0), e_rx=(1.0, 0.0, 0.0)) -> float:
    """Far-field monostatic RCS of primitives in one (parent) frame:
    σ = |Σ √σ_i·m_i·V_i·exp(j·2k·ŝ·(c_i + R_i q_i))|² (no occlusion, φ0 = 0); a static check helper."""
    s = np.asarray(s_parent, float)
    k = 2 * np.pi * f_hz / C0
    tot = 0j
    for p in prims:
        r = evaluate_primitive(p, s, f_hz, e_tx, e_rx)
        A = np.asarray(p.get("axes", np.eye(3)), float)
        pos = np.asarray(p.get("c", (0.0, 0.0, 0.0)), float) + A.T @ r.q
        tot += r.amplitude * np.exp(2j * k * float(s @ pos))
    return float(abs(tot) ** 2)
