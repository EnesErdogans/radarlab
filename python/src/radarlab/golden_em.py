"""Golden vectors for G1b (docs/design/3d.md §6.4, milestone M1): ``materials.json`` and
``primitives.json``. Every input is stored in the file; tolerances §6.5 (rel 1e-12, abs 1e-15).

Conventions (TS must match):
* angles in the files are degrees; convert with ``deg·π/180``;
* complex numbers are stored as ``[re, im]``;
* primitive cases give ŝ and the polarization vectors in the **parent** frame; the local
  values are ``axes @ v`` (rows of ``axes`` = ê1, ê2, ê3 in the parent frame);
* pol "H" = normalize(x̂ − (x̂·ŝ)ŝ), "V" = ŝ × H (stored explicitly as ``eTx``/``eRx``).
"""
from __future__ import annotations

from typing import Any

import numpy as np

from .em.fresnel import csqrt, layered_gamma
from .em.materials import Material, get_material, material_ids
from .em.primitives import evaluate_primitive
from .shared import load_materials

CONVENTION_VERSION = 3
FREQS_GHZ = (24.0, 60.0, 77.0)
THETAS_DEG = (0.0, 45.0, 80.0)
TOL = {"rel": 1e-12, "abs": 1e-15}


def _c(z) -> list[float]:
    z = complex(z)
    return [z.real, z.imag]


def _bulk(m: Material) -> bool:
    return m.resolved().kind not in ("pec", "layered")


def _mat_entry(m: Material) -> dict[str, Any]:
    rows = []
    for fg in FREQS_GHZ:
        f = fg * 1e9
        row: dict[str, Any] = {"fGHz": fg, "eps": _c(m.eps(f)) if _bulk(m) else None}
        if m.anisotropic:
            row["epsPerp"] = _c(m.eps(f, perp=True))
        row["angles"] = []
        for th in THETAS_DEG:
            t = np.deg2rad(th)
            te, tm = m.gamma(f, t)
            a = {"thetaDeg": th, "gammaTE": _c(te), "gammaTM": _c(tm),
                 "gammaTildeTE": _c(-complex(te)), "gammaTildeTM": _c(tm)}
            if m.anisotropic:
                tp, mp = m.gamma(f, t, perp=True)
                a.update(gammaPerpTE=_c(tp), gammaPerpTM=_c(mp))
            row["angles"].append(a)
        rows.append(row)
    return {"id": m.id, "rows": rows}


def case_materials() -> dict[str, Any]:
    """Material library evaluated at 24/60/77 GHz, θ0 = 0/45/80°, TE/TM (raw Γ and Γ̃)."""
    lib = load_materials()
    mats = [_mat_entry(get_material(i)) for i in material_ids()]
    debye = Material("debye_test", "Debye test material", {"type": "debye", "epsInf": 4.9, "epsS": 78.4,
                                                          "fRelaxGHz": 18.0, "sigma": 0.5}, "test", "estimate")
    extra = [_mat_entry(debye)]
    abs_eps = get_material("abs").eps(60e9)
    slab = layered_gamma([abs_eps], [1.5e-3], 1 + 0j, 60e9, 0.0)
    sq_in = [[-1.0, -0.0], [-1.0, 0.0], [-4.0, 1e-30], [2.6, -0.0156], [0.0, 0.0], [3.0, 4.0], [-3.0, -4.0],
             [1e-20, -1.0], [-0.25, -1e-12]]
    sq = [{"z": z, "sqrt": _c(csqrt(complex(z[0], z[1])))} for z in sq_in]
    db = lambda g: float(10 * np.log10(abs(complex(g)) ** 2))  # noqa: E731
    th = np.deg2rad(np.arange(6000, 8501) / 100)
    tm = np.abs(get_material("skin").gamma(77e9, th)[1])
    k = int(np.argmin(tm))
    asp = get_material("asphalt").gamma(77e9, np.deg2rad(80.0))
    return {
        "name": "materials", "kind": "materials", "conventionVersion": CONVENTION_VERSION, "schemaVersion": 1,
        "description": case_materials.__doc__,
        "source": "shared/materials.json (embedded below as 'library')",
        "library": lib,
        "freqsGHz": list(FREQS_GHZ), "thetasDeg": list(THETAS_DEG),
        "materials": mats,
        "extraModels": [{"material": {"id": debye.id, "name": debye.name, "model": debye.model,
                                      "source": debye.source, "quality": debye.quality}, **extra[0]}],
        "csqrt": sq,
        "slab": {"eps": _c(abs_eps), "thickness": 1.5e-3, "backing": "air", "fGHz": 60.0, "thetaDeg": 0.0,
                 "gammaTE": _c(slab[0]), "gammaTM": _c(slab[1])},
        "references": {
            "absHalfSpace77NormalDb": db(get_material("abs").gamma(77e9, 0.0)[0]),
            "skin60NormalPower": abs(complex(get_material("skin").gamma(60e9, 0.0)[0])) ** 2,
            "skin77TmMinimum": {"gridDeg": [60.0, 85.0, 0.01], "thetaDeg": float(np.rad2deg(th[k])),
                                "absGammaTM": float(tm[k])},
            "asphalt77At80Deg": {"absGammaTE": abs(complex(asp[0])), "absGammaTM": abs(complex(asp[1]))},
            "abs1p5mm60Db": db(slab[0]),
            "abs2mm77Db": db(get_material("abs_2mm").gamma(77e9, 0.0)[0]),
            "cfrpParallelDb": [db(get_material("cfrp").gamma(f * 1e9, 0.0)[0]) for f in FREQS_GHZ],
            "cfrpPerpDb": [db(get_material("cfrp").gamma(f * 1e9, 0.0, perp=True)[0]) for f in FREQS_GHZ],
        },
        "tolerances": dict(TOL, referenceDb=1e-3),
    }


# ----------------------------------------------------------------- primitives
def _dir(tilt_deg: float, azim_deg: float) -> np.ndarray:
    t, p = np.deg2rad(tilt_deg), np.deg2rad(azim_deg)
    return np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])


def _rot_z(deg: float) -> list[list[float]]:
    c, s = np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))
    return [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]


def _hv(s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x = np.array([1.0, 0.0, 0.0])
    h = x - (x @ s) * s
    h = h / np.linalg.norm(h)
    return h, np.cross(s, h)


# (label, spec, aspects as (tiltDeg from ê3 / parent z, azimuthDeg))
_ASP3 = [(0.0, 0.0), (5.0, 0.0), (30.0, 60.0)]
PRIMITIVE_CASES: list[tuple[str, dict[str, Any], list[tuple[float, float]]]] = [
    ("iso", {"kind": "iso", "rcs": 0.7}, _ASP3),
    ("line", {"kind": "line", "rcs": 0.005, "seg": [0.1, 0.02, 0.0]}, [(90.0, 0.0), (89.0, 0.0), (60.0, 30.0)]),
    ("sphere_pec", {"kind": "sphere", "radius": 0.1, "material": "pec"}, _ASP3),
    ("sphere_skin", {"kind": "sphere", "radius": 0.1, "material": "skin"}, _ASP3),
    ("ellipsoid_bird", {"kind": "ellipsoid", "semiAxes": [0.045, 0.14, 0.05], "material": "bird_body"},
     [(0.0, 0.0), (60.0, 90.0), (80.0, 20.0)]),
    ("plate_pec", {"kind": "plate", "a": 0.1, "b": 0.1, "material": "pec"}, _ASP3),
    ("plate_glass", {"kind": "plate", "a": 0.3, "b": 0.2, "material": "glass"}, [(0.0, 0.0), (0.5, 30.0), (100.0, 0.0)]),
    ("plate_twosided_paint", {"kind": "plate", "a": 0.2, "b": 0.1, "material": "paint_steel", "twoSided": True},
     [(170.0, 0.0), (2.0, 90.0), (60.0, 45.0)]),
    ("curvedPanel_paint", {"kind": "curvedPanel", "a": 4.3, "b": 0.6, "rho1": 20.0, "rho2": 2.0,
                           "material": "paint_steel"}, [(0.0, 0.0), (10.0, 0.0), (40.0, 70.0)]),
    ("curvedPanel_glass", {"kind": "curvedPanel", "a": 1.4, "b": 0.8, "rho1": 4.0, "rho2": 4.0,
                           "material": "glass"}, [(3.0, 30.0), (25.0, 90.0), (120.0, 0.0)]),
    ("cylinder_pec", {"kind": "cylinder", "radius": 0.05, "length": 0.5, "material": "pec",
                      "axes": [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]]},
     [(0.0, 0.0), (0.0, 0.0 + 1e-9), (40.0, 30.0)]),
    ("cylinder_skin", {"kind": "cylinder", "radius": 0.035, "length": 0.45, "material": "skin"},
     [(0.0, 0.0), (20.0, 0.0), (60.0, 45.0)]),
    ("wire_steel", {"kind": "wire", "length": 0.3, "radius": 0.001, "material": "steel",
                    "axes": [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]}, _ASP3),
    ("wire_cfrp", {"kind": "wire", "length": 0.12, "radius": 0.001, "material": "cfrp"},
     [(90.0, 90.0), (45.0, 90.0), (30.0, 60.0)]),
    ("blade_pec", {"kind": "blade", "length": 0.12, "chord": 0.015, "edgeRadius": 0.001, "material": "pec"},
     [(0.0, 0.0), (90.0, 90.0), (60.0, 30.0)]),
    ("blade_cfrp", {"kind": "blade", "length": 0.12, "chord": 0.02, "edgeRadius": 0.001, "material": "cfrp",
                    "axes": [[1.0, 0.0, 0.0], [0.0, 0.9781476007338057, 0.20791169081775934],
                             [0.0, -0.20791169081775934, 0.9781476007338057]]}, _ASP3),
    ("blade_abs2mm", {"kind": "blade", "length": 0.1, "chord": 0.02, "edgeRadius": 0.001, "material": "abs_2mm"},
     [(0.0, 0.0), (12.0, 90.0), (85.0, 80.0)]),
    ("dihedral_pec", {"kind": "dihedral", "a": 0.1, "b": 0.1, "material": "pec"},
     [(0.0, 0.0), (20.0, 90.0), (10.0, 0.0)]),
    ("dihedral_roll30_alu", {"kind": "dihedral", "a": 0.1, "b": 0.1, "material": "aluminium", "axes": _rot_z(30.0)},
     [(0.0, 0.0), (30.0, 120.0), (60.0, 90.0)]),
    ("dihedral_cfrp", {"kind": "dihedral", "a": 0.2, "b": 0.1, "material": "cfrp", "fibreAxis": [0.0, 1.0, 0.0]},
     [(0.0, 0.0), (15.0, 90.0), (2.0, 0.0)]),
    ("trihedral_pec", {"kind": "trihedral", "a": 0.0435, "material": "pec"}, [(0.0, 0.0), (20.0, 0.0), (60.0, 0.0)]),
    ("trihedral_roll_steel", {"kind": "trihedral", "a": 0.1, "material": "steel", "axes": _rot_z(37.0)},
     [(0.0, 0.0), (10.0, 45.0), (50.0, 200.0)]),
]


def _prim_result(spec, s, f, et, er) -> dict[str, Any]:
    r = evaluate_primitive(spec, s, f, et, er)
    out = {"sigma": r.sigma, "m": _c(r.m), "q": [float(v) for v in r.q], "visible": bool(r.visible)}
    if r.term is not None:
        out["term"] = r.term
    return out


def case_primitives() -> dict[str, Any]:
    """Every primitive kind × 3 aspects × 3 frequencies × pol HH/VV/HV: σ_PEC, m, q (local), V."""
    cases = []
    for label, spec, asp in PRIMITIVE_CASES:
        for tilt, az in asp:
            s = _dir(tilt, az)
            h, v = _hv(s)
            for fg in FREQS_GHZ:
                for pol, et, er in (("HH", h, h), ("VV", v, v), ("HV", h, v)):
                    cases.append({"label": label, "fGHz": fg, "pol": pol, "s": s.tolist(),
                                  "eTx": et.tolist(), "eRx": er.tolist(),
                                  **_prim_result(spec, s, fg * 1e9, et, er)})
    db = lambda r: float(10 * np.log10(r.sigma * abs(r.m) ** 2))  # noqa: E731
    ex = np.array([1.0, 0.0, 0.0])
    z = np.array([0.0, 0.0, 1.0])
    plate = {"kind": "plate", "a": 0.1, "b": 0.1, "material": "pec"}
    blade = {"kind": "blade", "length": 0.12, "chord": 0.015, "edgeRadius": 0.001, "material": "pec"}
    ev = evaluate_primitive
    refs = {
        "plate77Db": [db(ev(plate, z, 77e9)), db(ev(plate, _dir(5.0, 0.0), 77e9))],
        "plateFirstNullDeg": float(np.rad2deg(np.arcsin(299792458.0 / 77e9 / 0.2))),
        "trihedral4p35cmDb": [db(ev({"kind": "trihedral", "a": 0.0435}, z, f)) for f in (24e9, 77e9)],
        "sphere0p1Db": [db(ev({"kind": "sphere", "radius": 0.1}, z, f)) for f in (24e9, 77e9)],
        "bladeFaceOnDb": [db(ev(blade, z, 77e9)), db(ev(blade, z, 24e9))],
        "bladeEdgeOn77Db": db(ev(blade, [0.0, 1.0, 0.0], 77e9, ex, ex)),
        "bladeCfrpMinusAbs2mm77Db": db(ev(dict(blade, material="cfrp"), z, 77e9))
        - db(ev(dict(blade, material="abs_2mm"), z, 77e9)),
        "dihedralRollDb": [db(ev({"kind": "dihedral", "a": 0.1, "b": 0.1, "axes": _rot_z(r)}, z, 77e9))
                           for r in (0.0, 22.5)],
    }
    return {
        "name": "primitives", "kind": "primitives", "conventionVersion": CONVENTION_VERSION,
        "description": case_primitives.__doc__ + "\n" + __doc__,
        "freqsGHz": list(FREQS_GHZ),
        "specs": {label: spec for label, spec, _ in PRIMITIVE_CASES},
        "cases": cases, "references": refs,
        "rules": {"hidden": "visible=false -> sigma=0, m=0, q=0",
                  "trihedral": "chi=acos(s3), visible iff chi < 54.7356*pi/180, sigma uses cos(chi)^11.1434",
                  "thetaLoc": "plate acos(|s3|); cylinder asin(|s1|); curvedPanel atan2(|s x n_s|, s.n_s)",
                  "blade": "plate term (twoSided) unless |sqrt(sigma_w) m_w| > |sqrt(sigma_p) m_p| (strict)",
                  "anisotropic": "single bounce mixes over e_TE/e_TM with fibreAxis (local, default e1); "
                                 "dihedral mixes with e_TE := f_hat, e_TM := g_hat; wire/trihedral use sigma_par"},
        "tolerances": dict(TOL, referenceDb=0.01),
    }


ALL_EM_CASES = {"materials": case_materials, "primitives": case_primitives}
