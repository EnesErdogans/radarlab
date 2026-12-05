"""Golden vectors of G1 (conventionVersion 3, docs/design/3d.md §6.4): frames.json (M2),
targets3d.json (M3), scene3d_cube.json and microdoppler_drone.json (M4).

Written by ``python/scripts/export_golden.py``. Every input is stored in the files.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from .geom import (MountPose, attitude_from_spec, euler_from_matrix, omega_world, rot_zxy,
                   trajectory_from_spec)
from .rng import mulberry32

CONVENTION_VERSION_3 = 3
GOLDEN_SET = 2
FRAME_TIMES = [0.0, 0.37, 1.0, 2.5, 3.0, 7.3, 12.0]


def _l(a) -> Any:
    a = np.asarray(a, float)
    return [float(x) for x in a] if a.ndim == 1 else [_l(x) for x in a] if a.ndim > 1 else float(a)


TRAJ_CASES = [
    {"type": "cv", "p0": [1.0, 2.0, 3.0], "v0": [0.5, -1.2, 0.3]},
    {"type": "ca", "p0": [0.0, 10.0, 1.0], "v0": [0.0, 2.0, 0.0], "a": [0.0, 0.5, 0.0]},
    {"type": "ca", "p0": [0.0, 10.0, 1.0], "v0": [1.0, 2.0, 0.0], "a": [0.3, -0.2, 0.1]},
    {"type": "ct", "p0": [0.0, 0.0, 0.0], "speed": 10.0, "heading0": 0.0, "turnRate": 0.2},
    {"type": "ct", "p0": [5.0, -3.0, 20.0], "speed": 7.0, "heading0": 1.2, "turnRate": -0.35, "climbRate": 1.5},
    {"type": "ct", "p0": [0.0, 0.0, 2.0], "speed": 4.0, "heading0": -0.5, "turnRate": 0.0},
    {"type": "waypoints", "points": [[0, 0, 1], [0, 20, 3], [15, 25, 3], [30, 5, 10]], "speeds": [4.0, 6.0, 3.0],
     "turnRadius": 3.0},
]

ATT_CASES = [
    ({"mode": "fixed", "yaw0": 0.3, "pitch0": -0.1, "roll0": 0.05, "yawRate": 0.2, "pitchRate": 0.01, "rollRate": -0.03}, 0),
    ({"mode": "ground"}, 3),
    ({"mode": "ground"}, 6),
    ({"mode": "path"}, 3),
    ({"mode": "path"}, 4),
    ({"mode": "path"}, 6),
    ({"mode": "multirotor"}, 0),
    ({"mode": "multirotor"}, 2),
    ({"mode": "multirotor"}, 4),
    ({"mode": "multirotor", "yawMode": "fixed", "yaw0": 0.4}, 3),
    ({"mode": "multirotor", "drag": [0.2, 0.05], "pitch0": 0.02, "roll0": -0.01}, 6),
]

MOUNT_CASES = [
    ({"position": [2.0, -1.0, 1.5], "yaw": float(np.deg2rad(20)), "pitch": float(np.deg2rad(10)), "roll": 0.0},
     [10.0, 30.0, 20.0], [1.0, -4.0, 0.5]),
    ({"position": [0.0, 0.0, 1.0], "yaw": 0.0, "pitch": float(np.deg2rad(10)), "roll": 0.0}, [0.0, 30.0, 8.0], [0.0, 0.0, 0.0]),
    ({"position": [0.0, 0.0, 1.0], "yaw": 0.0, "pitch": float(np.deg2rad(-10)), "roll": 0.0}, [0.0, 30.0, 8.0], [0.0, 0.0, 0.0]),
    ({"position": [-3.0, 4.0, 0.5], "yaw": float(np.deg2rad(-35)), "pitch": float(np.deg2rad(4)), "roll": float(np.deg2rad(7))},
     [-12.0, 25.0, 1.2], [3.0, -2.0, 0.1]),
    ({"position": [0.0, 0.0, 0.0], "yaw": 0.0, "pitch": 0.0, "roll": 0.0}, [5.0, 17.0, -1.0], [0.2, -6.0, 0.0]),
]

ROT_CASES = [(30, 10, -5), (0, 0, 0), (-120, 45, 30), (179, -80, 170), (90, 0, 90), (-10, 3, -60)]


def case_frames() -> dict[str, Any]:
    rng = {str(s): mulberry32(s).draws(5) for s in (0, 1, 12345, 7)}
    rots = []
    for y, p, r in ROT_CASES:
        R = rot_zxy(*np.deg2rad([y, p, r]))
        rots.append({"yawDeg": y, "pitchDeg": p, "rollDeg": r, "R": _l(R),
                     "euler": [float(x) for x in euler_from_matrix(R)]})
    omegas = []
    for (y, p, r), rates in zip(ROT_CASES, [(0.1, 0.2, 0.3), (1, 0, 0), (0, 1, 0), (0, 0, 1), (-0.4, 0.25, 0.9), (2, -1, 0.5)]):
        omegas.append({"yaw": float(np.deg2rad(y)), "pitch": float(np.deg2rad(p)), "rates": list(map(float, rates)),
                       "omega": _l(omega_world(np.deg2rad(y), np.deg2rad(p), *rates))})
    mounts = []
    for m, pw, vw in MOUNT_CASES:
        mp = MountPose.from_dict(m)
        o = mp.observables(np.array(pw), np.array(vw))
        s_w = -(mp.R @ o["u"])
        mounts.append({"mount": m, "pW": pw, "vW": vw, "R_WM": _l(mp.R), "p": _l(o["p"]), "v": _l(o["v"]),
                       "R": float(o["R"]), "theta": float(o["theta"]), "phi": float(o["phi"]), "vr": float(o["vr"]),
                       "u": _l(o["u"]), "sW": _l(s_w)})
    t = np.array(FRAME_TIMES)
    trajs = []
    for spec in TRAJ_CASES:
        tr = trajectory_from_spec(spec)
        p, v, a = tr.state(t)
        s = tr.distance(t)
        trajs.append({"spec": spec, "p": _l(p), "v": _l(v), "a": _l(a), "s": None if s is None else _l(s)})
    atts = []
    for aspec, ti in ATT_CASES:
        att = attitude_from_spec(aspec)
        tr = trajectory_from_spec(TRAJ_CASES[ti])
        R, w, ang = att.pose(tr, t)
        rates = att.angle_rates(tr, t)
        atts.append({"attitude": aspec, "trajectory": ti, "yaw": _l(ang[0]), "pitch": _l(ang[1]), "roll": _l(ang[2]),
                     "rates": _l(np.stack(rates, -1)), "R_WB": _l(R), "omegaW": _l(w)})
    return {"name": "frames", "goldenSet": GOLDEN_SET, "conventionVersion": CONVENTION_VERSION_3,
            "description": "G1 M2 (docs/design/3d.md §1-2.3): mulberry32 draws, rotZXY = Rz(-yaw)Rx(pitch)Ry(roll) "
                           "(+ Euler extraction), Euler-rate angular velocity, mount transforms and radar observables, "
                           "trajectories (cv/ca/ct/waypoints: p, v, a, 3-D travelled distance s or null) and attitude "
                           "modes sampled at `times`. Derived-mode Euler rates are central differences "
                           "wrap(x(t+h)-x(t-h))/(2h), h = 1e-4 s, of the angle function (path-mode roll uses the "
                           "same difference for the yaw rate).",
            "times": FRAME_TIMES, "rng": rng, "rotations": rots, "omega": omegas, "mounts": mounts,
            "trajectories": trajs, "attitudes": atts, "g": 9.80665, "hDiff": 1e-4,
            "tolerances": {"abs": 1e-12, "rel": 1e-12, "ratesAbs": 1e-7, "note": "rates and anything derived from "
                           "them (path roll, omegaW) are finite differences: compare with ratesAbs"}}




# ------------------------------------------------------------------ M3: targets3d.json
TIMES_3D = [0.0, 0.0123, 0.731]
MOUNTS_3D = [
    {"mount": {"position": [0.0, 0.0, 0.0], "yaw": 0.0, "pitch": 0.0, "roll": 0.0}, "polarization": None},
    {"mount": {"position": [1.0, -2.0, 1.2], "yaw": float(np.deg2rad(10.0)), "pitch": float(np.deg2rad(5.0)),
               "roll": float(np.deg2rad(2.0))}, "polarization": {"tx": [0.0, 0.0, 1.0], "rx": [0.0, 0.0, 1.0]}},
]
TARGET_CASES = [
    ({"id": 1, "class": "point", "seed": 0, "trajectory": {"type": "cv", "p0": [2.0, 15.0, 1.0], "v0": [0.3, -2.0, 0.1]},
      "params": {"rcs": 0.5}}, 24e9),
    ({"id": 2, "class": "sphere", "seed": 0, "trajectory": {"type": "ca", "p0": [-1.0, 12.0, 1.5], "v0": [0.0, 1.0, 0.0],
                                                             "a": [0.0, 0.4, 0.0]}, "params": {"radius": 0.15, "material": "skin"}}, 77e9),
    ({"id": 3, "class": "corner", "seed": 0, "trajectory": {"type": "cv", "p0": [3.0, 20.0, 0.5], "v0": [0.0, -1.0, 0.0]},
      "params": {"a": 0.08}}, 77e9),
    ({"id": 4, "class": "custom", "seed": 0, "trajectory": {"type": "cv", "p0": [0.0, 10.0, 1.0], "v0": [0.0, 0.0, 0.0]},
      "attitude": {"mode": "fixed", "yaw0": 0.2, "yawRate": 0.5, "pitchRate": 0.05},
      "primitives": [
          {"kind": "plate", "c": [0.0, 0.3, 0.0], "axes": [[1, 0, 0], [0, 0, 1], [0, -1, 0]], "a": 0.2, "b": 0.1,
           "material": "aluminium", "name": "plate"},
          {"kind": "dihedral", "c": [0.2, 0.0, 0.0], "axes": [[0, 0, 1], [1, 0, 0], [0, 1, 0]], "a": 0.1, "b": 0.1,
           "material": "pec", "name": "dihedral"},
          {"kind": "cylinder", "c": [0.0, 0.0, 0.3], "axes": [[0, 0, 1], [1, 0, 0], [0, 1, 0]], "radius": 0.05, "length": 0.4,
           "material": "steel", "name": "pole"},
          {"kind": "wire", "c": [-0.3, 0.0, 0.0], "axes": [[0.6, 0.8, 0.0], [-0.8, 0.6, 0.0], [0, 0, 1]], "length": 0.3,
           "radius": 0.002, "material": "cfrp", "name": "wire"},
          {"kind": "sphere", "c": [0.0, 0.6, 0.0], "radius": 0.05, "material": "glass", "name": "behind", "host": None}],
      "occluders": [{"c": [0.0, 0.45, 0.0], "half": [0.1, 0.05, 0.1], "axes": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                     "opaque": True, "name": "block"}]}, 77e9),
    ({"id": 5, "class": "drone", "seed": 7, "trajectory": {"type": "ct", "p0": [3.0, 25.0, 12.0], "speed": 8.0,
                                                            "heading0": 3.0, "turnRate": 0.3, "climbRate": 0.5},
      "params": {"rpmOffsets": [0.02, -0.01, 0.03, 0.0], "bladeMaterial": "cfrp"}}, 24e9),
    ({"id": 6, "class": "bird", "seed": 11, "trajectory": {"type": "ct", "p0": [-4.0, 30.0, 8.0], "speed": 9.0,
                                                            "heading0": 2.8, "turnRate": -0.25, "climbRate": 0.8},
      "params": {"glideSeconds": 0.3, "nFlap": 3}}, 24e9),
    ({"id": 7, "class": "pedestrian", "seed": 5, "trajectory": {"type": "waypoints",
      "points": [[1.0, 12.0, 0.0], [1.0, 12.5, 0.0], [3.0, 14.0, 0.0]], "speeds": [1.1, 1.6], "turnRadius": 1.0},
      "params": {"height": 1.75}}, 77e9),
    ({"id": 8, "class": "cyclist", "seed": 9, "trajectory": {"type": "cv", "p0": [-2.0, 18.0, 0.0], "v0": [1.0, -4.5, 0.0]}}, 77e9),
    ({"id": 9, "class": "car", "seed": 0, "trajectory": {"type": "ct", "p0": [4.0, 25.0, 0.0], "speed": 6.0, "heading0": -1.9,
                                                          "turnRate": 0.1}}, 77e9),
]


def _cplx(a):
    a = np.asarray(a, complex)
    return {"re": _l(a.real), "im": _l(a.imag)}


def _margins(tg, t, mount, f, et, er) -> float:
    """Smallest distance of any binary decision (visibility, blade term, box test) from its threshold."""
    from .em.batch import evaluate_batch  # noqa: F401
    m = np.inf
    Rm = mount.R
    for pr in tg.primitives_world(t, mount):
        d = mount.position - pr.c
        s = np.einsum("tji,tj->ti", pr.R, d / np.linalg.norm(d, axis=-1, keepdims=True))
        k, sp = pr.spec["kind"], pr.spec
        if k in ("plate",) and not sp.get("twoSided"):
            m = min(m, np.min(np.abs(s[:, 2])))
        elif k == "curvedPanel":
            m = min(m, np.min(np.abs(s[:, 2])))
        elif k == "cylinder":
            m = min(m, np.min(1 - np.abs(s[:, 0])))
        elif k == "dihedral":
            g = np.arctan2(s[:, 1], s[:, 2])
            m = min(m, np.min(np.abs(s[:, 2])), np.min(np.abs(np.pi / 4 - np.abs(g))))
        elif k == "trihedral":
            from .em.primitives import TRIHEDRAL_MAX
            m = min(m, np.min(np.abs(np.arccos(np.clip(s[:, 2], -1, 1)) - TRIHEDRAL_MAX)))
        elif k == "blade":
            from .em.batch import _plate, _wire, _project
            lam = 299792458.0 / f
            kk = 2 * np.pi / lam
            from .em.materials import get_material
            mat = get_material(sp["material"])
            e_t = _project(np.einsum("tji,j->ti", pr.R, Rm @ et), s)
            e_r = _project(np.einsum("tji,j->ti", pr.R, Rm @ er), s)
            sp_, mp, vp, _ = _plate(sp["length"], sp["chord"], s, kk, True, mat, f, e_t, e_r, (1.0, 0.0, 0.0))
            sw, mw, _ = _wire(sp["length"], sp["edgeRadius"], s, kk, lam, mat, f, e_t, e_r)
            ap, aw = np.abs(np.sqrt(sp_) * mp), np.abs(np.sqrt(sw) * mw)
            m = min(m, np.min(np.abs(ap - aw) / np.maximum(np.maximum(ap, aw), 1e-300)))
    return float(m)


def _target_case(spec, f, mnt) -> dict[str, Any]:
    from .targets import from_spec
    tg = from_spec(spec)
    mount = MountPose.from_dict(mnt["mount"])
    pol = mnt["polarization"] or {"tx": [1.0, 0.0, 0.0], "rx": [1.0, 0.0, 0.0]}
    t = np.array(TIMES_3D)
    t_occ = float(np.mean(TIMES_3D))
    s = tg.samples(t, mount, f, pol["tx"], pol["rx"], t_occ)
    prims = tg.primitives_world(t, mount)
    margin = _margins(tg, t, mount, f, np.array(pol["tx"], float), np.array(pol["rx"], float))
    assert margin > 1e-6, f"golden case {spec['class']} too close to a visibility threshold ({margin})"
    for ax in range(3):                                         # occlusion robust to a 1e-5 m radar shift
        for sgn in (-1, 1):
            mp = MountPose(mount.position + sgn * 1e-5 * np.eye(3)[ax], mount.yaw, mount.pitch, mount.roll)
            assert np.array_equal(tg.occlusion(t, mp, f, pol["tx"], pol["rx"], t_occ), s.occluded), \
                f"golden case {spec['class']}: occlusion too close to a box edge"
    p, v, R, w = tg.body_state(t)
    return {"spec": spec, "fc": f, "mount": mnt["mount"], "polarization": mnt["polarization"], "times": TIMES_3D,
            "tOcc": t_occ, "visibilityMargin": margin if np.isfinite(margin) else None,
            "body": {"p": _l(p), "v": _l(v), "R_WB": _l(R), "omegaW": _l(w)},
            "primitives": [{"name": pr.spec.get("name", pr.spec["kind"]), "kind": pr.spec["kind"],
                            "dims": {k: v for k, v in pr.spec.items() if k not in ("name", "kind")},
                            "cW": _l(pr.c), "R_WP": _l(pr.R), "vW": _l(pr.v)} for pr in prims],
            "samples": {"pos": _l(s.pos), "vel": _l(s.vel), "amp": _cplx(s.amp), "visible": s.visible.tolist(),
                        "occluded": s.occluded.tolist(), "sigma": _l(s.sigma)}}


def case_targets3d() -> dict[str, Any]:
    cases = [_target_case(spec, f, mnt) for spec, f in TARGET_CASES for mnt in MOUNTS_3D]
    return {"name": "targets3d", "goldenSet": GOLDEN_SET, "conventionVersion": CONVENTION_VERSION_3,
            "description": "G1 M3 (docs/design/3d.md §2): every target class at 3 times and 2 mounts (identity, and a "
                           "yawed/pitched/rolled mount with vertical polarization). Per case: the merged-default spec input, "
                           "body pose, emitted world primitives (reference point cW, frame R_WP with columns = local axes, "
                           "reference-point velocity vW) and the samples in the radar frame M: phase-centre pos, vel, complex "
                           "amplitude a = sign*sqrt(sigma*10^(rcsScaleDb/10))*m*V*O (sign = sign of the sinc product in sigma_PEC), "
                           "self-visibility V per time and box occlusion O (true = occluded) evaluated once at tOcc. Inputs "
                           "come from shared/targets.json and shared/gait_boulic.json.",
            "cases": cases, "notes": {"visibilityMargin": "smallest distance of any binary decision from its threshold; null = the case has no binary decision (iso/sphere/ellipsoid only)"}, "tolerances": {"rel": 1e-10, "abs": 1e-12, "binary": "exact"}}


# ------------------------------------------------------------------ M4: scene3d_cube.json, microdoppler_drone.json
def scene3d_config():
    from .config import RadarConfig
    return RadarConfig(fc=77e9, slope=30e12, fs=5e6, n_samples=32, chirp_period=10e-6, n_chirps=16,
                       tx_pos=[0.0, 1.0], rx_pos=[0.0, 0.5], tx_pos_z=[0.0, 0.5], adc_start_time=1e-6, idle_time=2e-6,
                       frame_period=1e-3, name="tiny3d",
                       mount={"position": [0.5, -1.0, 1.0], "yaw": float(np.deg2rad(5.0)), "pitch": float(np.deg2rad(4.0)),
                              "roll": 0.0})


SCENE3D_TARGETS = [
    {"id": 1, "class": "custom", "seed": 0, "trajectory": {"type": "cv", "p0": [3.0, 12.0, 1.2], "v0": [0.0, -3.0, 0.0]},
     "primitives": [{"kind": "plate", "c": [0, 0, 0], "axes": [[1, 0, 0], [0, 0, 1], [0, -1, 0]], "a": 0.2, "b": 0.2,
                     "material": "aluminium", "name": "plate"}]},
    {"id": 2, "class": "drone", "seed": 7, "trajectory": {"type": "cv", "p0": [-2.0, 15.0, 6.0], "v0": [0.0, -4.0, 0.0]},
     "params": {"bladeMaterial": "cfrp"}},
    {"id": 3, "class": "pedestrian", "seed": 5, "trajectory": {"type": "cv", "p0": [1.0, 8.0, 0.0], "v0": [0.4, -1.3, 0.0]}},
]


def case_scene3d_cube() -> dict[str, Any]:
    from .scene3d import Scene3D
    from .signal import synthesize_cube
    from .golden import REF_RANGE, SNR_REF_DB, _rounded
    cfg = scene3d_config()
    sc = Scene3D(SCENE3D_TARGETS)
    t_frame = 0.25
    cube = synthesize_cube(cfg, sc, t_frame, "snr", SNR_REF_DB, REF_RANGE, noise=False)
    tm = cfg.chirp_start_times(t_frame).reshape(-1)
    s = sc.samples(cfg, tm, t_occ=t_frame + cfg.n_chirps * cfg.te / 2)
    return {"name": "scene3d_cube", "goldenSet": GOLDEN_SET, "conventionVersion": CONVENTION_VERSION_3,
            "description": "G1 M4: noiseless beat cube of a mounted radar (cfg.mount) with a plate, a drone and a pedestrian "
                           "(3-D targets, materials, default H polarization). Samples are evaluated per (TX, chirp) at "
                           "t_{m,t} = tFrame + m*Te + t*Tc; occlusion once at tFrame + M*Te/2; amplitude 'snr' mode "
                           "A = a*(refRange/R)^2*10^(snrRefDb/20). `samples` (S x nTx*M, time index t*M + m) are stored "
                           "for debugging.",
            "config": cfg.to_dict(), "derived": cfg.derived(), "mount": cfg.mount, "polarization": None,
            "amplitudeMode": "snr", "snrRefDb": SNR_REF_DB, "refRange": REF_RANGE, "noise": False, "tFrame": t_frame,
            "targets": SCENE3D_TARGETS,
            "samples": {"label": s.label.tolist(), "names": s.names, "pos": _l(s.pos), "vel": _l(s.vel), "amp": _cplx(s.amp)},
            "cube": {"shape": list(cube.shape), "re": _rounded(cube.real), "im": _rounded(cube.imag)},
            "tolerances": {"cubeRelMax": 1e-9, "samplesRel": 1e-10}}


MD3_DRONE = {"id": 1, "class": "drone", "seed": 7,
             "trajectory": {"type": "cv", "p0": [0.5, 8.0, 2.5], "v0": [0.0, -3.0, 0.0]},
             "params": {"rpmOffsets": [0.0, 0.03, -0.02, 0.01], "bladeMaterial": "cfrp"}}


def case_microdoppler_drone() -> dict[str, Any]:
    from .dsp.fft import range_fft
    from .golden import REF_RANGE, SNR_REF_DB, _rounded, md_drone_config
    from .scene3d import Scene3D
    from .signal import synthesize_cube
    from .targets import from_spec
    cfg = md_drone_config().replace(mount={"position": [0.0, 0.0, 1.0], "yaw": 0.0, "pitch": float(np.deg2rad(5.0)),
                                          "roll": 0.0})
    sc = Scene3D([MD3_DRONE])
    cube = synthesize_cube(cfg, sc, 0.0, "snr", SNR_REF_DB, REF_RANGE, noise=False)
    rf = range_fft(cube, "hann")
    r0 = int(np.argmax((np.abs(rf) ** 2).sum(axis=(0, 1))))
    y = rf[0, :, r0]
    dr = from_spec(MD3_DRONE)
    mount = cfg.mount_pose
    p, v, R, w = dr.body_state(np.array([0.0]))
    n = R[0][:, 2]
    beta = []
    for k in range(dr.nR):
        hub = p[0] + R[0] @ dr.hubs[k]
        sv = (mount.position - hub) / np.linalg.norm(mount.position - hub)
        beta.append(float(np.arcsin(abs(sv @ n))))
    om = dr.omega(np.array([0.0]))[:, 0]
    L = float(dr.params["bladeLength"])
    return {
        "name": "microdoppler_drone", "goldenSet": GOLDEN_SET, "conventionVersion": CONVENTION_VERSION_3,
        "description": "G1 M4 (replaces the v2 line-blade file, frozen as legacy/microdoppler_drone_v2.json): 3-D quadrotor "
                       "in forward flight (multirotor attitude: the rotor discs tilt), per-rotor rpm (rpmOffsets) and "
                       "seeded rotor phases psi0_k = 2 pi mulberry32(seed)_k, CFRP `blade` primitives with 12 deg pitch, "
                       "static hull/core/camera/motors/arms, mounted radar (height 1 m, 5 deg up-tilt). Stored: noiseless "
                       "cube and the range-FFT slow time y[m] (Hann, Sigma(w)-normalised) at the strongest range bin.",
        "config": cfg.to_dict(), "derived": cfg.derived(), "mount": cfg.mount, "polarization": None,
        "amplitudeMode": "snr", "snrRefDb": SNR_REF_DB, "refRange": REF_RANGE, "noise": False, "tFrame": 0.0,
        "target": MD3_DRONE,
        "microDoppler": {"psi0": _l(dr.psi0), "rpm": _l(dr.rpm(np.array([0.0]))[:, 0]), "omegaRadPerS": _l(om),
                         "tipSpeed": _l(om * L), "betaDeg": [float(np.rad2deg(b)) for b in beta],
                         "tipSpeedCosBeta": [float(o * L * np.cos(b)) for o, b in zip(om, beta)],
                         "flashRateHz": _l(om / (2 * np.pi) * dr.nB),
                         "pitchDeg": float(np.rad2deg(np.arcsin(R[0][2, 1]))),
                         "maxMicroDopplerHz": float(2 * np.max(om) * L / cfg.wavelength),
                         "vmax": cfg.max_velocity,
                         "note": "beta = asin(|s.n|) per rotor hub at t = 0 (s: hub -> radar, n: body z); tip extent "
                                 "Omega_k*L*cos(beta_k); flash rate N_b*f_rot (even N_b). |v_tip| > vmax here, so the "
                                 "blade band aliases (as for real counter-UAS geometries)."},
        "cube": {"shape": list(cube.shape), "re": _rounded(cube.real), "im": _rounded(np.imag(cube))},
        "slowTime": {"rangeBin": r0, "channel": 0, "re": _rounded(y.real), "im": _rounded(y.imag)},
        "tolerances": {"cubeRelMax": 1e-9, "slowTimeRelMax": 1e-9},
    }


ALL_3D_CASES = {"frames": case_frames, "targets3d": case_targets3d, "scene3d_cube": case_scene3d_cube,
                "microdoppler_drone": case_microdoppler_drone}
