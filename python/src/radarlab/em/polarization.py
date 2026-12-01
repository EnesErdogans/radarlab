r"""Polarization and material factor m (docs/design/3d.md §2.5).

All vectors are in one frame (the primitive's local frame P). ŝ is the unit vector from the
scatterer to the radar. ê' = normalize(ê − (ê·ŝ)ŝ) (zero vector if ê ∥ ŝ). PEC co-pol → m = 1.

Anisotropic conductors (σ⊥ given, CFRP): for each polarization vector ê_P,
Γ̃_P = |ê_P·f̂|²·Γ̃_P(σ∥) + (1 − |ê_P·f̂|²)·Γ̃_P(σ⊥). Single bounce uses ê_P ∈ {ê_TE, ê_TM};
the dihedral uses ê_TE := f̂ (fold direction), ê_TM := ĝ; wire and trihedral use σ∥ only.
"""
from __future__ import annotations

import numpy as np

from .materials import Material, get_material

THETA_TRIHEDRAL = np.deg2rad(54.7356)


def _norm(v):
    v = np.asarray(v, float)
    n = np.sqrt(v @ v)
    return v / n if n > 0 else np.zeros(3)


def project(e, s):
    """ê' = normalize(ê − (ê·ŝ)ŝ); zero if ê ∥ ŝ (|·| < 1e-12)."""
    e = np.asarray(e, float)
    s = np.asarray(s, float)
    p = e - (e @ s) * s
    n = np.sqrt(p @ p)
    return p / n if n > 1e-12 else np.zeros(3)


def _gt(mat: Material, f_hz: float, theta: float):
    te, tm = mat.gamma_tilde(f_hz, theta)
    return complex(te), complex(tm)


def _gt_aniso(mat: Material, f_hz: float, theta: float, e_te, e_tm, fibre):
    """(Γ̃_TE, Γ̃_TM) with the anisotropic mixing for the given polarization vectors."""
    te, tm = _gt(mat, f_hz, theta)
    if not mat.anisotropic:
        return te, tm
    te_p, tm_p = (complex(x) for x in mat.gamma_tilde(f_hz, theta, perp=True))
    fh = _norm(fibre)
    w_te = float(np.asarray(e_te) @ fh) ** 2
    w_tm = float(np.asarray(e_tm) @ fh) ** 2
    return w_te * te + (1 - w_te) * te_p, w_tm * tm + (1 - w_tm) * tm_p


def material_factor_single(material, f_hz: float, s, n, theta_loc: float, e_tx, e_rx,
                           fibre=(1.0, 0.0, 0.0)) -> complex:
    """Single bounce: ê_TE = normalize(ŝ × n̂) if |ŝ × n̂| > 1e-9 else ê'_t; ê_TM = ê_TE × ŝ."""
    mat = get_material(material)
    s = np.asarray(s, float)
    et, er = project(e_tx, s), project(e_rx, s)
    c = np.cross(s, np.asarray(n, float))
    cn = np.sqrt(c @ c)
    e_te = c / cn if cn > 1e-9 else et
    e_tm = np.cross(e_te, s)
    g_te, g_tm = _gt_aniso(mat, f_hz, theta_loc, e_te, e_tm, fibre)
    return complex(g_te * (er @ e_te) * (et @ e_te) + g_tm * (er @ e_tm) * (et @ e_tm))


def material_factor_wire(material, f_hz: float, s, axis, e_tx, e_rx) -> complex:
    """m = Γ̃_TE(0)·(ê'_r·ê1)(ê'_t·ê1) (σ∥ for anisotropic materials)."""
    mat = get_material(material)
    s = np.asarray(s, float)
    et, er = project(e_tx, s), project(e_rx, s)
    a = np.asarray(axis, float)
    g_te, _ = _gt(mat, f_hz, 0.0)
    return complex(g_te * (er @ a) * (et @ a))


def material_factor_dihedral(material, f_hz: float, s, fold, gamma: float, e_tx, e_rx,
                             fibre=(1.0, 0.0, 0.0)) -> complex:
    """m = −Γ̃_TE(θa)Γ̃_TE(θb)(ê'_r·f̂)(ê'_t·f̂) + Γ̃_TM(θa)Γ̃_TM(θb)(ê'_r·ĝ)(ê'_t·ĝ),
    f̂ = normalize(ê1 − (ê1·ŝ)ŝ), ĝ = ŝ × f̂, θa = π/4 − |γ|, θb = π/4 + |γ|."""
    mat = get_material(material)
    s = np.asarray(s, float)
    et, er = project(e_tx, s), project(e_rx, s)
    fh = project(fold, s)
    gh = np.cross(s, fh)
    ta, tb = np.pi / 4 - abs(gamma), np.pi / 4 + abs(gamma)
    a_te, a_tm = _gt_aniso(mat, f_hz, ta, fh, gh, fibre)
    b_te, b_tm = _gt_aniso(mat, f_hz, tb, fh, gh, fibre)
    return complex(-a_te * b_te * (er @ fh) * (et @ fh) + a_tm * b_tm * (er @ gh) * (et @ gh))


def material_factor_trihedral(material, f_hz: float, s, e_tx, e_rx) -> complex:
    """m = ½(Γ̃_TE(θt)³ + Γ̃_TM(θt)³)(ê'_r·ê'_t), θt = 54.7356° (σ∥ for anisotropic)."""
    mat = get_material(material)
    s = np.asarray(s, float)
    et, er = project(e_tx, s), project(e_rx, s)
    g_te, g_tm = _gt(mat, f_hz, THETA_TRIHEDRAL)
    return complex(0.5 * (g_te ** 3 + g_tm ** 3) * (er @ et))
