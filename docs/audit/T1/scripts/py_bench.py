"""T1 benchmark suite — Python engine (radarlab reference).

Run from anywhere:  python -I docs/audit/T1/scripts/py_bench.py <repo_root>
Writes docs/audit/T1/out/py_results.json and docs/audit/T1/img/py_*.png.

Ground-truth convention: radarlab has no radar-height / mounting-pose
parameter, so "radar at 1 m height" is modelled by shifting every target by
z -= 1 m (scene coordinates are radar-relative).
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
sys.path.insert(0, str(ROOT / "python" / "src"))
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import radarlab as rl  # noqa: E402
from radarlab import dsp  # noqa: E402
from radarlab.config import automotive_77ghz, awr1843_like, drone_24ghz, micro_doppler_24ghz  # noqa: E402
from radarlab.pipeline import ProcessingParams, SimParams, process_frame, simulate_frame  # noqa: E402
from radarlab.scene import Bird, Drone, Pedestrian, PointTarget, Scene, static_clutter  # noqa: E402

warnings.simplefilter("ignore")
OUT = ROOT / "docs/audit/T1/out"
IMG = ROOT / "docs/audit/T1/img"
OUT.mkdir(parents=True, exist_ok=True)
IMG.mkdir(parents=True, exist_ok=True)
H_RADAR = 1.0
RES: dict = {}
C0 = 299792458.0


def truth_of(p, v):
    p, v = np.asarray(p, float), np.asarray(v, float)
    R = np.linalg.norm(p)
    return dict(x=p[0], y=p[1], z=p[2], R=R, az=np.degrees(np.arctan2(p[0], p[1])),
                el=np.degrees(np.arctan2(p[2], np.hypot(p[0], p[1]))), vr=float(p @ v / R))


def nearest(points, tr):
    if len(points) == 0:
        return None
    d = np.abs(points["range"] - tr["R"]) + 0.2 * np.abs(points["velocity"] - tr["vr"])
    return points[int(np.argmin(d))]


def fig_frame(name, cfg, res, truths, title):
    """RD map, range-angle map, bird's-eye x-y, side view ground-distance vs z."""
    fig, ax = plt.subplots(1, 4, figsize=(17, 4))
    P = res.power_db
    Nr, Md = P.shape
    rmax = cfg.range_resolution * Nr
    vmax = cfg.velocity_resolution * Md / 2
    ax[0].imshow(P, aspect="auto", origin="lower", extent=[-vmax, vmax, 0, rmax], cmap="viridis",
                 vmin=np.percentile(P, 50), vmax=P.max())
    for tr in truths:
        ax[0].plot(tr["vr"], tr["R"], "w+", ms=12, mew=2)
    for p in res.points:
        ax[0].plot(p["velocity"], p["range"], "ro", mfc="none", ms=8)
    ax[0].set(xlabel="v_r [m/s]", ylabel="R [m]", title="RD map (+ truth, o det)")
    rmax_plot = max(tr["R"] for tr in truths) * 1.4 + 2
    ax[0].set_ylim(0, min(rmax, rmax_plot))
    ra = dsp.range_angle_map(res.rd, cfg, 64, "hann")
    ula = dsp.doa.azimuth_ula(cfg)
    s = dsp.doa.angle_bin_to_sin(np.arange(64), 64, ula.d)
    ok = np.abs(s) <= 1
    ax[1].pcolormesh(np.degrees(np.arcsin(s[ok])), np.arange(Nr) * cfg.range_resolution,
                     10 * np.log10(ra[:, ok] + 1e-12), shading="auto", cmap="viridis")
    for tr in truths:
        ax[1].plot(tr["az"], tr["R"], "w+", ms=12, mew=2)
    ax[1].set_ylim(0, min(rmax, rmax_plot))
    ax[1].set(xlabel="azimuth [deg]", ylabel="R [m]", title="range-angle (+ truth)")
    for tr in truths:
        ax[2].plot(tr["x"], tr["y"], "k+", ms=14, mew=2)
        ax[3].plot(np.hypot(tr["x"], tr["y"]), tr["z"] + H_RADAR, "k+", ms=14, mew=2)
    pts = res.points
    ax[2].scatter(pts["x"], pts["y"], c="r", s=12)
    ax[3].scatter(np.hypot(pts["x"], pts["y"]), pts["z"] + H_RADAR, c="r", s=12)
    ax[2].set(xlabel="x [m]", ylabel="y [m]", title="bird's-eye: truth + / det o")
    ax[3].set(xlabel="ground distance [m]", ylabel="height above ground [m]", title="side view (radar at 1 m)")
    ax[3].plot(0, H_RADAR, "bs")
    for a in ax[2:]:
        a.grid(alpha=.3)
    fig.suptitle(f"{name}: {title}  [{cfg.name}]")
    fig.tight_layout()
    fig.savefig(IMG / f"py_{name}.png", dpi=72)
    plt.close(fig)


def run_point(name, cfg, targets, truths, title, proc=None, sim=None, seed=1):
    cube = simulate_frame(cfg, Scene(targets), 0.0, sim or SimParams(snr_ref_db=25), seed)
    res = process_frame(cube, cfg, proc or ProcessingParams())
    fig_frame(name, cfg, res, truths, title)
    rows = []
    for tr in truths:
        p = nearest(res.points, tr)
        if p is None:
            rows.append(dict(truth=tr, det=None))
            continue
        rows.append(dict(truth=tr, det=dict(R=float(p["range"]), vr=float(p["velocity"]), az=float(np.degrees(p["azimuth"])),
                                            el=float(np.degrees(p["elevation"])), x=float(p["x"]), y=float(p["y"]),
                                            z=float(p["z"]), snr=float(p["snr_db"])),
                         err=dict(R=float(p["range"] - tr["R"]), vr=float(p["velocity"] - tr["vr"]),
                                  az=float(np.degrees(p["azimuth"]) - tr["az"]),
                                  el=float(np.degrees(p["elevation"]) - tr["el"]),
                                  xyz=float(np.linalg.norm([p["x"] - tr["x"], p["y"] - tr["y"], p["z"] - tr["z"]])),
                                  ground=float(np.hypot(p["x"], p["y"]) - np.hypot(tr["x"], tr["y"])),
                                  z=float(p["z"] - tr["z"]))))
    RES[name] = dict(cfg=cfg.name, n_det=int(len(res.points)), rows=rows)
    return res


# ---------------------------------------------------------------- frame scenarios
def frame_scenarios():
    # S1 corner reflector at R=25 m, θ=20°, φ=10° (radar-relative)
    R, th, ph = 25.0, np.radians(20), np.radians(10)
    p = R * np.array([np.sin(th) * np.cos(ph), np.cos(th) * np.cos(ph), np.sin(ph)])
    for cfg, tag in ((awr1843_like(), "awr1843"), (automotive_77ghz(), "auto77")):
        run_point(f"S1_corner_{tag}", cfg, [PointTarget(p, rcs=10.0)], [truth_of(p, (0, 0, 0))],
                  "corner reflector R=25 m, θ=20°, φ=10°")
    # S2 elevated off-boresight: θ=35°, φ=25°, moving radially −3 m/s
    R, th, ph = 30.0, np.radians(35), np.radians(25)
    u = np.array([np.sin(th) * np.cos(ph), np.cos(th) * np.cos(ph), np.sin(ph)])
    for cfg, tag in ((awr1843_like(), "awr1843"), (automotive_77ghz(), "auto77")):
        run_point(f"S2_elev_offbore_{tag}", cfg, [PointTarget(R * u, -3 * u, rcs=5.0)],
                  [truth_of(R * u, -3 * u)], "point at R=30 m, θ=35°, φ=25°, v_r=−3")
    # S3 drone hovering at 30 m altitude, ground distance 40 m (boresight) and 30° off-boresight
    for az, tag in ((0, "bore"), (30, "off30")):
        g = 40.0
        p = np.array([g * np.sin(np.radians(az)), g * np.cos(np.radians(az)), 30.0 - H_RADAR])
        for cfg, ctag in ((drone_24ghz(), "drone24"), (awr1843_like(), "awr1843")):
            run_point(f"S3_drone_hover30m_{tag}_{ctag}", cfg, [Drone(p, (0, 0, 0), seed=3)], [truth_of(p, (0, 0, 0))],
                      f"drone hovering at 30 m altitude, ground 40 m, az {az}°", sim=SimParams(snr_ref_db=45))
    # S4 drone climbing 3 m/s at ground 20 m, 10 m altitude
    p, v = np.array([0, 20.0, 10 - H_RADAR]), np.array([0, 0, 3.0])
    run_point("S4_drone_climb_awr1843", awr1843_like(), [Drone(p, v, seed=4)], [truth_of(p, v)],
              "drone climbing 3 m/s", sim=SimParams(snr_ref_db=45))
    # S5 drone forward flight towards the radar 10 m/s at 5 m altitude
    p, v = np.array([3.0, 40.0, 5 - H_RADAR]), np.array([0, -10.0, 0])
    run_point("S5_drone_forward_auto77", automotive_77ghz(), [Drone(p, v, seed=5)], [truth_of(p, v)],
              "drone forward flight −10 m/s", sim=SimParams(snr_ref_db=45))
    # S6 two close targets: 1 ΔR, 2 ΔR, 1 Δv, 2 Δv, 1 Δθ, 2 Δθ (automotive_77ghz)
    cfg = automotive_77ghz()
    dR, dv = cfg.range_resolution, cfg.velocity_resolution
    dth = np.degrees(2 / 8)  # Rayleigh 2/N rad for an 8-element λ/2 ULA (≈14.3°)
    sep = {}
    for k in (1, 2):
        for kind in ("R", "v", "th"):
            a = PointTarget.from_polar(20.0, 0.0, -2.0, rcs=3)
            if kind == "R":
                b = PointTarget.from_polar(20.0 + k * dR, 0.0, -2.0, rcs=3)
            elif kind == "v":
                b = PointTarget.from_polar(20.0, 0.0, -2.0 + k * dv, rcs=3)
            else:
                b = PointTarget.from_polar(20.0, k * dth, -2.0, rcs=3)
            tA = truth_of(a.p0, a.v0)
            tB = truth_of(b.p0, b.v0)
            cube = simulate_frame(cfg, Scene([a, b]), 0, SimParams(snr_ref_db=30), 7)
            out = {}
            for win in ("hann", None):
                res = process_frame(cube, cfg, ProcessingParams(range_window=win, doppler_window=win))
                P = res.power
                r0 = int(round(20.0 / dR)); d0 = P.shape[1] // 2 + int(round(-2.0 / dv))
                r0 = r0 - 2 + int(np.argmax(P[r0 - 2:r0 + 3, d0]))
                if kind == "R":
                    cut = P[r0 - 4:r0 + 4 + 2 * k, d0]
                elif kind == "v":
                    cut = P[r0, d0 - 4:d0 + 4 + 2 * k]
                else:   # angle spectrum at the target cell
                    from radarlab.dsp.doa import angle_fft, azimuth_ula, tdm_compensate
                    x = tdm_compensate(res.rd[:, r0, d0], cfg, -2.0)
                    cut = np.abs(angle_fft(x[:, None], azimuth_ula(cfg), 64, None if win is None else "hann")[:, 0]) ** 2
                    cut = cut[32 - 6:32 + 6 + 8 * k]
                pk = [i for i in range(1, len(cut) - 1) if cut[i] > cut[i - 1] and cut[i] >= cut[i + 1] and cut[i] > 0.1 * cut.max()]
                # resolved = two peaks with a dip of at least 3 dB between them
                okk = len(pk) >= 2 and min(cut[pk[0]:pk[-1] + 1]) < 0.5 * min(cut[pk[0]], cut[pk[-1]])
                out["hann" if win else "rect"] = dict(peaks=len(pk), resolved=bool(okk))
            sep[f"{k}d{kind}"] = out
            if k == 1 and kind == "R":
                fig_frame("S6_two_targets_1dR", cfg, process_frame(cube, cfg, ProcessingParams(clustering="peaks")),
                          [tA, tB], "two targets 1 ΔR apart (Hann)")
    RES["S6_resolution"] = dict(cfg=cfg.name, dR=dR, dv=dv, dth_deg=dth, resolved=sep)
    # S7 static clutter + MTI on/off, with a static corner reflector and a slow walker
    cl = static_clutter(60, 5, 60, rcs_mean=2.0, rng=3)
    ref = PointTarget.from_polar(30, -10, 0.0, rcs=10)
    mov = PointTarget.from_polar(22, 15, -1.0, rcs=1)
    hov = Drone(np.array([0, 35.0, 4.0]), (0, 0, 0), seed=8)
    cfg = automotive_77ghz()
    cube = simulate_frame(cfg, Scene([cl, ref, mov, hov]), 0, SimParams(snr_ref_db=30), 9)
    out = {}
    for m in (None, "mean"):
        res = process_frame(cube, cfg, ProcessingParams(mti=m))
        zero = int(np.sum(np.abs(res.points["velocity"]) < cfg.velocity_resolution))
        found = lambda tr: bool(len(res.points) and np.min(np.abs(res.points["range"] - tr["R"]) + np.abs(res.points["velocity"] - tr["vr"])) < 1.0)
        out["mti_" + (m or "off")] = dict(n_det=int(len(res.points)), zero_doppler=zero,
                                           static_reflector=found(truth_of(ref.p0, ref.v0)),
                                           mover=found(truth_of(mov.p0, mov.v0)),
                                           hover_drone_body=found(truth_of(hov.p0, hov.v0)),
                                           ranges=[round(float(a), 2) for a in res.points['range']],
                                           vels=[round(float(a), 2) for a in res.points['velocity']])
        fig_frame(f"S7_clutter_mti_{m or 'off'}", cfg, res,
                  [truth_of(ref.p0, ref.v0), truth_of(mov.p0, mov.v0), truth_of(hov.p0, hov.v0)],
                  f"60 static clutter + reflector + mover + hovering drone, MTI {m or 'off'}")
    RES["S7_clutter_mti"] = out


# ---------------------------------------------------------------- micro-Doppler
def slow_time(cfg, scene, n_frames, tr, seed=0, snr=30):
    """Concatenate gap-free frames (micro preset: framePeriod = M·Te), take the
    target range bin (strongest of ±1) and beamform toward the true direction."""
    rng = np.random.default_rng(seed)
    ys = []
    rbin = None
    vpx, vpz = cfg.virtual_pos, cfg.virtual_pos_z
    ux = np.sin(np.radians(tr["az"])) * np.cos(np.radians(tr["el"]))
    uz = np.sin(np.radians(tr["el"]))
    steer = np.exp(-2j * np.pi * (vpx * ux + vpz * uz))
    for k in range(n_frames):
        cube = simulate_frame(cfg, scene, k * cfg.frame_period, SimParams(snr_ref_db=snr), rng)
        rf = dsp.range_fft(cube, "hann")                       # (K, M, Nr)
        # follow the body range bin frame by frame (bulk-motion range migration)
        c = scene.targets[0].center(np.array([k * cfg.frame_period]))[0]
        r0 = int(round(np.linalg.norm(c) / cfg.range_resolution))
        pw = (np.abs(rf) ** 2).sum((0, 1))
        rbin = r0 - 1 + int(np.argmax(pw[r0 - 1:r0 + 2]))
        ys.append((np.conj(steer)[:, None] * rf[:, :, rbin]).sum(0))
    return np.concatenate(ys)


def vr_of_scatterers(scene, t):
    s = scene.scatterers(t)
    p, v = s.pos, s.vel
    R = np.linalg.norm(p, axis=-1)
    return (p * v).sum(-1) / R, s


def spec_fig(name, spec, overlays, title, ylim):
    fig, ax = plt.subplots(figsize=(9, 3.6))
    pdb = spec.power_db
    ax.pcolormesh(spec.times, spec.velocity, pdb, shading="auto", cmap="inferno", vmin=pdb.max() - 45, vmax=pdb.max())
    for lab, (tt, vv, st) in overlays.items():
        ax.plot(tt, vv, st, lw=1, label=lab)
    ax.set(xlabel="t [s]", ylabel="v_r [m/s]", title=title, ylim=ylim)
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(IMG / f"py_{name}.png", dpi=72)
    plt.close(fig)


def micro_scenarios():
    cfg = micro_doppler_24ghz()
    lam = cfg.wavelength
    prf = 1 / (cfg.chirp_period * cfg.n_tx)
    nfr = 40  # 40 × 5.12 ms = 0.205 s
    # M1 drone hover, three elevation angles (rotor disc horizontal): expect ΩL·cosβ
    for g, h, tag in ((20.0, 0.0, "level"), (15.0, 15.0, "el45"), (8.0, 29.0 - H_RADAR, "alt30m")):
        p = np.array([0.0, g, h])
        d = Drone(p, (0, 0, 0), rpm=5400, blade_length=0.12, seed=11, body_rcs=0.05, blade_rcs=0.01)
        tr = truth_of(p, (0, 0, 0))
        y = slow_time(cfg, Scene([d]), nfr, tr, snr=45)
        sp = dsp.microdoppler.spectrogram(y, prf, lam, nperseg=128)
        vlo, vhi = dsp.microdoppler.doppler_extent(sp, -30)
        cb = np.cos(np.radians(tr["el"]))
        vt = float(d.tip_speed[0])
        exp = vt * cb
        spec_fig(f"M1_drone_hover_{tag}", sp,
                 {f"±ΩL·cosβ = ±{exp:.1f}": (sp.times[[0, -1]], [exp, exp], "c--"),
                  "": (sp.times[[0, -1]], [-exp, -exp], "c--")},
                 f"drone hover, β={tr['el']:.1f}°, R={tr['R']:.1f} m (tip {vt:.1f} m/s)", (-80, 80))
        RES[f"M1_drone_hover_{tag}"] = dict(beta=tr["el"], R=tr["R"], tip=vt, expected_max=exp,
                                            measured=[vlo, vhi], err_rel=(max(abs(vlo), vhi) - exp) / exp,
                                            flash_rate_hz=float(d.flash_rate()[0]))
    # M2 drone climbing at 3 m/s and forward flight 8 m/s (no rotor tilt in the model)
    for v, tag in (((0, 0, 3.0), "climb"), ((0, -8.0, 0), "forward")):
        p = np.array([0.0, 20.0, 5.0])
        d = Drone(p, v, seed=12, body_rcs=0.05, blade_rcs=0.01)
        tr = truth_of(p, v)
        # forward flight: keep the window short so the body stays in one range bin (8 m/s·51 ms = 0.4 m < ΔR)
        y = slow_time(cfg, Scene([d]), nfr if tag == "climb" else 10, tr, snr=45)
        sp = dsp.microdoppler.spectrogram(y, prf, lam, nperseg=1024, noverlap=1024 - 128)
        k = np.argmax(sp.power[:, :], axis=0)
        body_v = float(np.median(sp.velocity[k]))
        vlo, vhi = dsp.microdoppler.doppler_extent(sp, -30)
        exp = float(d.tip_speed[0]) * np.cos(np.radians(tr["el"]))
        spec_fig(f"M2_drone_{tag}", sp, {f"body v_r={tr['vr']:.2f}": (sp.times[[0, -1]], [tr["vr"]] * 2, "w--")},
                 f"drone {tag}, v={v}", (-80, 80))
        # rotor tilt check: does the model tilt the rotor disc in forward flight? (scatterer z spread)
        s = d.scatterers(np.array([0.0]))
        RES[f"M2_drone_{tag}"] = dict(truth_vr=tr["vr"], body_peak_vr=body_v, extent=[vlo, vhi],
                                      expected_sym_extent=[tr["vr"] - exp, tr["vr"] + exp],
                                      blade_z_spread_m=float(np.ptp(s.pos[1:, 0, 2])))
    # M3 pedestrian towards, away, across (heading 90°), v = 1.4 m/s, radar at 1 m height
    for v, tag in (((0, -1.4, 0), "towards"), ((0, 1.4, 0), "away"), ((1.4, 0, 0), "across90")):
        p = np.array([0.0 if tag != "across90" else -0.5, 12.0, -H_RADAR])
        ped = Pedestrian(p, v, seed=13)
        tr = truth_of(p + np.array([0, 0, 1.0]), v)
        y = slow_time(cfg, Scene([ped]), 300, tr, snr=40)     # 1.54 s
        sp = dsp.microdoppler.spectrogram(y, prf, lam, nperseg=2048, noverlap=2048 - 256)
        vlo, vhi = dsp.microdoppler.doppler_extent(sp, -30)
        tt = np.linspace(0, 300 * cfg.frame_period, 400)
        vr, s = vr_of_scatterers(Scene([ped]), tt)
        ov = {"truth scatterers (feet)": (tt, vr[-2], "c-"), " ": (tt, vr[-1], "c-"),
              "torso": (tt, vr[0], "w--")}
        spec_fig(f"M3_ped_{tag}", sp, ov, f"pedestrian {tag} 1.4 m/s (gait {ped.f_gait:.2f} Hz)", (-6, 6))
        # ground-frame foot velocity along heading: stance phase should reach 0 (no backward sliding)
        vf = s.vel[-2:, :, :2] @ (np.asarray(v[:2]) / 1.4)
        RES[f"M3_ped_{tag}"] = dict(truth_vr=tr["vr"], extent=[vlo, vhi], model_vr_min=float(vr.min()),
                                    model_vr_max=float(vr.max()), f_gait=ped.f_gait,
                                    foot_ground_speed_min=float(vf.min()), foot_ground_speed_max=float(vf.max()),
                                    ratio_max_to_body=float(np.max(np.abs(vr)) / 1.4))
    # M4 pedestrian speed dependence: swing amplitude should grow with speed (Boulic)
    sw = {}
    for spd in (0.5, 1.0, 1.4, 2.0):
        ped = Pedestrian((0, 10, 0), (0, -spd, 0), seed=1)
        tt = np.linspace(0, 3, 600)
        vr, s = vr_of_scatterers(Scene([ped]), tt)
        sw[spd] = dict(f_gait=ped.f_gait, foot_vr_span=float(np.ptp(vr[-2])), arm_swing_rad=ped.arm_swing)
    RES["M4_ped_speed"] = sw
    # M5 bird: continuous flapping head-on at radar height, from below (el 30°), flap/glide
    for kw, p, tag in ((dict(), (0, 15.0, 0.0), "flap_level_headon"), (dict(), (0, 13.0, 7.5), "flap_el30"),
                       (dict(), (0, 15.0, 0.0), "flap_level_side"),
                       (dict(t_flap=0.3, t_glide=0.3), (0, 13.0, 7.5), "flapglide_el30")):
        v = (0, -6.0, 0) if tag != "flap_level_side" else (6.0, 0, 0)
        b = Bird(p, v, flap_freq=6, seed=14, **kw)
        tr = truth_of(p, v)
        y = slow_time(cfg, Scene([b]), 160, tr, snr=45)
        sp = dsp.microdoppler.spectrogram(y, prf, lam, nperseg=1024, noverlap=1024 - 128)
        tt = np.linspace(0, 160 * cfg.frame_period, 400)
        vr, s = vr_of_scatterers(Scene([b]), tt)
        vlo, vhi = dsp.microdoppler.doppler_extent(sp, -30)
        spec_fig(f"M5_bird_{tag}", sp, {"wingtip truth": (tt, vr[3], "c-"), "  ": (tt, vr[6], "c-")},
                 f"bird {tag}, 6 Hz flap", (-15, 15))
        RES[f"M5_bird_{tag}"] = dict(truth_vr=tr["vr"], extent=[vlo, vhi],
                                     micro_span_model=float(np.ptp(vr[1:] - vr[0])))
    # M6 cyclist: no model available
    RES["M6_cyclist"] = dict(available=hasattr(rl, "Cyclist") or hasattr(rl.scene, "Cyclist"))


def main():
    frame_scenarios()
    micro_scenarios()
    (OUT / "py_results.json").write_text(json.dumps(RES, indent=1, default=float))
    print(json.dumps(RES, indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))[:20000])


if __name__ == "__main__":
    main()
