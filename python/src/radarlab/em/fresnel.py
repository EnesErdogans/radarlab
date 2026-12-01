r"""Fresnel and layered reflection (docs/design/3d.md §3.3), e^{+jωt}, ε = ε' − jε''.

θ0 is the incidence angle in air from the normal; kz_i = √(ε_i − sin²θ0) (principal branch).
Interface i→j: r_TE = (kz_i − kz_j)/(kz_i + kz_j); r_TM = (ε_j kz_i − ε_i kz_j)/(ε_j kz_i + ε_i kz_j).
Layers over a backing: Γ_N = r_{N,B}; Γ_{i−1} = (r_{i−1,i} + Γ_i P_i)/(1 + r_{i−1,i} Γ_i P_i),
P_i = exp(−2j k0 d_i kz_i). PEC backing: r_TE = −1, r_TM = +1.
Normalised coefficients (PEC → +1): Γ̃_TE = −Γ_TE, Γ̃_TM = +Γ_TM.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np

PEC = "pec"


def csqrt(z):
    """Principal complex square root with sgn(Im z = ±0) = +1 (3d.md §1.10).

    Cancellation-free form (identical in value to the §1.10 formula):
    t = √((|z| + |x|)/2); x ≥ 0 → (t, y/(2t)); x < 0 → (|y|/(2t), sgn(y)·t); z = 0 → 0.
    """
    z = np.asarray(z, dtype=np.complex128)
    x, y = z.real, z.imag
    t = np.sqrt((np.hypot(x, y) + np.abs(x)) / 2)
    sg = np.where(y < 0, -1.0, 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        re = np.where(x >= 0, t, np.abs(y) / (2 * t))
        im = np.where(x >= 0, y / (2 * t), sg * t)
    out = np.where(t == 0, 0.0, re + 1j * im)
    return out[()] if out.ndim == 0 else out


def kz(eps, theta0):
    """Normalised normal wavenumber √(ε − sin²θ0)."""
    s = np.sin(np.asarray(theta0, float))
    return csqrt(np.asarray(eps, np.complex128) - s * s)


def interface(eps_i, eps_j, theta0):
    """(r_TE, r_TM) of the interface from medium i to medium j (eps_j may be ``"pec"``)."""
    ki = kz(eps_i, theta0)
    if isinstance(eps_j, str):
        if eps_j != PEC:
            raise ValueError(eps_j)
        one = np.ones_like(ki)
        return -one, one
    kj = kz(eps_j, theta0)
    ei, ej = np.complex128(eps_i), np.complex128(eps_j)
    return (ki - kj) / (ki + kj), (ej * ki - ei * kj) / (ej * ki + ei * kj)


def layered_gamma(eps_layers: Sequence[complex], thickness: Sequence[float], backing, f_hz: float, theta0):
    """(Γ_TE, Γ_TM) seen from air for layers 1..N (ε_i, d_i) over ``backing`` (ε or ``"pec"``).

    With no layers this is the half-space Γ = r_{0,B}.
    """
    eps = [1.0 + 0j] + [complex(e) for e in eps_layers]
    n = len(eps) - 1
    if n == 0:
        return interface(eps[0], backing, theta0)
    k0 = 2 * np.pi * f_hz / 299792458.0
    g_te, g_tm = interface(eps[n], backing, theta0)
    for i in range(n, 0, -1):
        P = np.exp(-2j * k0 * thickness[i - 1] * kz(eps[i], theta0))
        r_te, r_tm = interface(eps[i - 1], eps[i], theta0)
        g_te = (r_te + g_te * P) / (1 + r_te * g_te * P)
        g_tm = (r_tm + g_tm * P) / (1 + r_tm * g_tm * P)
    return g_te, g_tm


def normalize_gamma(g_te, g_tm):
    """(Γ̃_TE, Γ̃_TM) = (−Γ_TE, Γ_TM): PEC → (1, 1)."""
    return -np.asarray(g_te), np.asarray(g_tm)
