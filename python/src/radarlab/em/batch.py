r"""Vectorised primitive evaluation over T aspect samples: identical formulas (and branch rules) to
:func:`radarlab.em.primitives.evaluate_local` and :mod:`radarlab.em.polarization` (checked by
``tests/test_targets3d.py::test_batch_equals_scalar``). Inputs are in the primitive's local frame.
"""
from __future__ import annotations

import numpy as np

from .materials import get_material
from .polarization import THETA_TRIHEDRAL
from .primitives import C0, TRIHEDRAL_MAX, TRIHEDRAL_Q


def _dot(a, b):
    return np.sum(a * b, -1)


def _sinc(x):
    x = np.asarray(x, float)
    out = np.ones_like(x)
    m = np.abs(x) >= 1e-12
    out[m] = np.sin(x[m]) / x[m]
    return out


def _project(e, s):
    p = e - _dot(e, s)[..., None] * s
    n = np.sqrt(_dot(p, p))
    ok = n > 1e-12
    out = np.zeros_like(p)
    out[ok] = p[ok] / n[ok, None]
    return out


def _gt(mat, f, theta, e_te=None, e_tm=None, fibre=None):
    te, tm = (np.broadcast_to(np.asarray(x, np.complex128), np.shape(theta)) for x in mat.gamma_tilde(f, theta))
    if not mat.anisotropic or e_te is None:
        return te, tm
    tp, mp = (np.broadcast_to(np.asarray(x, np.complex128), np.shape(theta)) for x in mat.gamma_tilde(f, theta, perp=True))
    fh = np.asarray(fibre, float)
    fh = fh / np.sqrt(fh @ fh)
    w_te = _dot(e_te, fh) ** 2
    w_tm = _dot(e_tm, fh) ** 2
    return w_te * te + (1 - w_te) * tp, w_tm * tm + (1 - w_tm) * mp


def _single(mat, f, s, n, theta, et, er, fibre):
    c = np.cross(s, n)
    cn = np.sqrt(_dot(c, c))
    big = cn > 1e-9
    e_te = np.where(big[..., None], c / np.where(big, cn, 1.0)[..., None], et)
    e_tm = np.cross(e_te, s)
    g_te, g_tm = _gt(mat, f, theta, e_te, e_tm, fibre)
    return g_te * _dot(er, e_te) * _dot(et, e_te) + g_tm * _dot(er, e_tm) * _dot(et, e_tm)


def _plate(a, b, s, k, two, mat, f, et, er, fib):
    s1, s2, s3 = s[:, 0], s[:, 1], s[:, 2]
    vis = (s3 != 0) if two else (s3 > 0)
    sn = _sinc(k * a * s1) * _sinc(k * b * s2)
    sig = 4 * np.pi * (a * b * k / (2 * np.pi)) ** 2 * s3 * s3 * sn ** 2
    n = np.zeros_like(s)
    n[:, 2] = np.where(s3 > 0, 1.0, -1.0)
    th = np.arccos(np.minimum(1.0, np.abs(s3)))
    m = _single(mat, f, s, n, th, et, er, fib)
    return sig, m, vis, np.where(sn < 0, -1.0, 1.0)


def _wire(L, rw, s, k, lam, mat, f, et, er):
    sn = _sinc(k * L * s[:, 0])
    sig = np.pi * L * L / ((np.pi / 2) ** 2 + np.log(lam / (1.78 * np.pi * rw)) ** 2) * sn ** 2
    g_te, _ = _gt(mat, f, np.zeros(len(s)))
    return sig, g_te * er[:, 0] * et[:, 0], np.where(sn < 0, -1.0, 1.0)


def evaluate_batch(spec: dict, s, f_hz: float, e_tx, e_rx, with_sign: bool = False):
    """(σ (T,), m (T,) complex, q (T,3), V (T,) bool[, sign (T,)]) for local LOS ŝ (T,3) and local
    ê_t, ê_r (T,3). ``sign`` is the sign of the sinc product in σ_PEC (the physical-optics amplitude
    is sign·√σ; see :func:`radarlab.em.primitives.po_sign`)."""
    s = np.asarray(s, float)
    T = len(s)
    lam = C0 / f_hz
    k = 2 * np.pi / lam
    kind = spec["kind"]
    mat = get_material(spec.get("material", "pec"))
    fib = spec.get("fibreAxis", (1.0, 0.0, 0.0))
    s1, s2, s3 = s[:, 0], s[:, 1], s[:, 2]
    q = np.zeros((T, 3))
    vis = np.ones(T, bool)
    sgn = np.ones(T)
    if kind in ("iso", "line"):
        if kind == "iso":
            sig = np.full(T, float(spec["rcs"]))
        else:
            sn = _sinc(k * (s @ np.asarray(spec["seg"], float)))
            sig = float(spec["rcs"]) * sn ** 2
            sgn = np.where(sn < 0, -1.0, 1.0)
        out = (sig, np.ones(T, complex), q, vis)
        return out + (sgn,) if with_sign else out
    et = _project(np.asarray(e_tx, float), s)
    er = _project(np.asarray(e_rx, float), s)
    if kind in ("sphere", "ellipsoid"):
        a = np.full(3, float(spec["radius"])) if kind == "sphere" else np.asarray(spec["semiAxes"], float)
        a2 = a * a
        den = (s * s) @ a2
        sig = np.pi * a2[0] * a2[1] * a2[2] / den ** 2
        q = a2 * s / np.sqrt(den)[:, None]
        m = _single(mat, f_hz, s, s, np.zeros(T), et, er, fib)
    elif kind == "plate":
        sig, m, vis, sgn = _plate(float(spec["a"]), float(spec["b"]), s, k, bool(spec.get("twoSided", False)), mat,
                                  f_hz, et, er, fib)
    elif kind == "curvedPanel":
        vis = s3 > 0
        a, b, r1, r2 = (float(spec[x]) for x in ("a", "b", "rho1", "rho2"))
        g1, g2 = np.arctan2(s1, s3), np.arctan2(s2, s3)
        T_, gb = [], []
        for g, d, r in ((g1, a, r1), (g2, b, r2)):
            al = np.arcsin(min(1.0, d / (2 * r)))
            de = np.sqrt(lam / r)
            T_.append(np.where(np.abs(g) <= al, 1.0, 1.0 / (1.0 + ((np.abs(g) - al) / de) ** 2) ** 2))
            gb.append(np.clip(g, -al, al))
        sig = np.pi * r1 * r2 * T_[0] * T_[1]
        q = np.stack([r1 * np.sin(gb[0]), r2 * np.sin(gb[1]),
                      -r1 * (1 - np.cos(gb[0])) - r2 * (1 - np.cos(gb[1]))], -1)
        ns = np.stack([np.sin(gb[0]), np.sin(gb[1]), np.cos(gb[0]) * np.cos(gb[1])], -1)
        ns = ns / np.sqrt(_dot(ns, ns))[:, None]
        c = np.cross(s, ns)
        th = np.arctan2(np.sqrt(_dot(c, c)), _dot(s, ns))
        m = _single(mat, f_hz, s, ns, th, et, er, fib)
    elif kind == "cylinder":
        vis = np.abs(s1) < 1
        ra, L = float(spec["radius"]), float(spec["length"])
        sv = np.where(vis, s1, 0.0)
        sn = _sinc(k * L * sv)
        sgn = np.where(sn < 0, -1.0, 1.0)
        sig = k * ra * L * L * np.sqrt(1 - sv * sv) * sn ** 2
        nc = s - sv[:, None] * np.array([1.0, 0.0, 0.0])
        nn = np.sqrt(_dot(nc, nc))
        nc = nc / np.where(nn > 0, nn, 1.0)[:, None]
        th = np.arcsin(np.minimum(1.0, np.abs(sv)))
        m = _single(mat, f_hz, s, nc, th, et, er, fib)
        q = ra * nc
    elif kind == "wire":
        sig, m, sgn = _wire(float(spec["length"]), float(spec["radius"]), s, k, lam, mat, f_hz, et, er)
    elif kind == "blade":
        L, w, re = float(spec["length"]), float(spec["chord"]), float(spec["edgeRadius"])
        sp, mp, vp, gp = _plate(L, w, s, k, True, mat, f_hz, et, er, fib)
        sw, mw, gw = _wire(L, re, s, k, lam, mat, f_hz, et, er)
        ap = np.where(vp, np.abs(np.sqrt(sp) * mp), 0.0)
        aw = np.abs(np.sqrt(sw) * mw)
        use_w = aw > ap
        sig = np.where(use_w, sw, sp)
        m = np.where(use_w, mw, mp)
        sgn = np.where(use_w, gw, gp)
    elif kind == "dihedral":
        g = np.arctan2(s2, s3)
        vis = (s3 > 0) & (np.abs(g) < np.pi / 4)
        a, b = float(spec["a"]), float(spec["b"])
        sn = _sinc(k * a * s1)
        sgn = np.where(sn < 0, -1.0, 1.0)
        sig = (4 * np.pi / lam ** 2) * (2 * a * b * np.cos(np.pi / 4 + np.abs(g)) * np.sqrt(np.maximum(0, 1 - s1 * s1))) ** 2 \
            * sn ** 2
        fh = _project(np.broadcast_to(np.array([1.0, 0.0, 0.0]), s.shape), s)
        gh = np.cross(s, fh)
        ta, tb = np.pi / 4 - np.abs(g), np.pi / 4 + np.abs(g)
        a_te, a_tm = _gt(mat, f_hz, ta, fh, gh, fib)
        b_te, b_tm = _gt(mat, f_hz, tb, fh, gh, fib)
        m = -a_te * b_te * _dot(er, fh) * _dot(et, fh) + a_tm * b_tm * _dot(er, gh) * _dot(et, gh)
    elif kind == "trihedral":
        chi = np.arccos(np.clip(s3, -1.0, 1.0))
        vis = chi < TRIHEDRAL_MAX
        a = float(spec["a"])
        sig = 4 * np.pi * a ** 4 / (3 * lam ** 2) * np.cos(np.where(vis, chi, 0.0)) ** TRIHEDRAL_Q
        g_te, g_tm = _gt(mat, f_hz, np.full(T, THETA_TRIHEDRAL))
        m = 0.5 * (g_te ** 3 + g_tm ** 3) * _dot(er, et)
    else:
        raise ValueError(f"unknown primitive kind {kind!r}")
    sig = np.where(vis, sig, 0.0)
    m = np.where(vis, m, 0j)
    q = np.where(vis[:, None], q, 0.0)
    out = (np.asarray(sig, float), np.asarray(m, complex), q, vis)
    return out + (np.where(vis, sgn, 1.0),) if with_sign else out
