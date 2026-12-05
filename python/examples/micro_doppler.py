"""Micro-Doppler spectrograms of the 3-D targets (G1, docs/design/3d.md §2.8): quadrotor (tilting
discs, per-rotor rpm, CFRP blades), flapping bird, Boulic pedestrian and cyclist, 24 GHz fast-chirp
radar mounted 1 m above the ground (gap-free slow time, true time axis)."""
import numpy as np

from _style import OUT, SEQ, plt
import radarlab as rl
from radarlab import dsp
from radarlab.scene3d import Scene3D
from radarlab.targets import from_spec

cfg = rl.RadarConfig.from_preset("micro_doppler_24ghz")       # mount h = 1 m


def spec_of(target: dict, duration: float, nperseg: int, seed: int = 0):
    rng = np.random.default_rng(seed)
    sc = Scene3D([target])
    n_fr = int(np.ceil(duration / cfg.frame_period))
    ys, ts = [], []
    for i in range(n_fr):                                      # range gate ±1 bin, tracking the target
        tf = i * cfg.frame_period
        X = dsp.range_fft(rl.synthesize_cube(cfg, sc, tf, snr_ref_db=45, rng=rng))
        rb = int(round(sc.truth(cfg, tf)[0]["R"] / cfg.range_resolution))
        y, t = dsp.slow_time(X, slice(rb - 1, rb + 2), 0, cfg, return_times=True, frame_times=[tf])
        ys.append(y)
        ts.append(t)
    y, t = np.concatenate(ys), np.concatenate(ts)
    return dsp.spectrogram(y, 1 / cfg.te, cfg.wavelength, nperseg=nperseg, noverlap=nperseg * 7 // 8, times=t)


cases = [
    ("Quadrotor, 5 m/s, CFRP blades", {"class": "drone", "seed": 1, "trajectory": {"type": "cv", "p0": [0, 20, 6],
     "v0": [0, -5, 0]}, "params": {"bladeMaterial": "cfrp", "rpmOffsets": [0.0, 0.04, -0.03, 0.02]}}, 0.06, 64),
    ("Bird (0.35 kg, 6 Hz flap)", {"class": "bird", "seed": 2, "trajectory": {"type": "cv", "p0": [3, 20, 6],
     "v0": [-2, -6, 0]}}, 1.0, 1024),
    ("Pedestrian, 1.4 m/s (Boulic)", {"class": "pedestrian", "seed": 3, "trajectory": {"type": "cv", "p0": [0, 20, 0],
     "v0": [0, -1.4, 0]}}, 2.2, 2048),
    ("Cyclist, 5 m/s", {"class": "cyclist", "seed": 4, "trajectory": {"type": "cv", "p0": [0.5, 20, 0],
     "v0": [0, -5, 0]}}, 0.8, 1024),
]
fig, axes = plt.subplots(1, 4, figsize=(16, 4.2), layout="constrained")
for ax, (title, tg, dur, nps) in zip(axes, cases):
    s = spec_of(tg, dur, nps)
    db = s.power_db - s.power_db.max()
    im = ax.pcolormesh(s.times * 1e3, s.velocity, db, cmap=SEQ, vmin=-50, vmax=0, shading="auto")
    ax.grid(False)
    ax.set(xlabel="time [ms]", title=title)
    if tg["class"] == "drone":
        d = from_spec(tg)
        vt = d.tip_speed(0.0).max()
        for v in (vt, -vt):
            ax.axhline(v, color="#5f5e58", lw=0.8, ls="--")
        ax.text(0.02, 0.97, "±Ω·L (max rotor)", transform=ax.transAxes, va="top", fontsize=8, color="#5f5e58")
    else:
        ax.set_ylim(-15 if tg["class"] != "bird" else -12, 5)
axes[0].set_ylabel("radial velocity [m/s] (+ = receding)")
fig.colorbar(im, ax=axes, label="relative power [dB]")
fig.savefig(OUT / "micro_doppler_drone_vs_bird.png")
print("wrote", OUT / "micro_doppler_drone_vs_bird.png")
