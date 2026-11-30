"""T1: UW AWR1843 captures (Gao et al., Asilomar 2019) through the Python chain.
python -I real_uw.py <repo_root> <data_dir>   (files are untrusted: loadmat with variable_names only)
Writes out/real_uw.json and img/real_*.png."""
import json, sys
from pathlib import Path
import numpy as np
ROOT, DATA = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
sys.path.insert(0, str(ROOT / "python/src"))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from radarlab import dsp
from radarlab.io.uw_mat import load_uw_mat
from radarlab.pipeline import ProcessingParams, SimParams, process_frame, simulate_frame
from radarlab.scene import Pedestrian, Scene
IMG, OUT = ROOT / "docs/audit/T1/img", ROOT / "docs/audit/T1/out"
REF = {"pms": (6.95, -0.38, -1.9), "bms": (10.43, -0.52, -7.5), "cms": (10.71, 0.0, -25.2)}  # docs/real_data/report.md §5 (real)
res = {}

def chain(cubes, cfg, moving):
    pp = ProcessingParams(cfar_kind="os", cfar_pfa=1e-4, mti="mean" if moving else None)
    dets, ys = [], []
    for f in range(cubes.shape[0]):
        r = process_frame(cubes[f], cfg, pp)
        pts = r.points[np.abs(r.points["velocity"]) > 0.15] if moving else r.points
        pts = pts[(pts["range"] > 1.0) & (pts["range"] < 14.3)]   # usable range (report §3)
        if len(pts):
            p = pts[np.argmax(pts["snr_db"])]
            dets.append([p["range"], p["velocity"], np.degrees(p["azimuth"]), p["snr_db"]])
        if f == 0:
            r0 = r
    return np.array(dets), r0

def slow(cubes, cfg, R):
    rb = int(round(R / cfg.range_resolution))
    y = []
    for f in range(cubes.shape[0]):
        rf = dsp.range_fft(cubes[f][:4], "hann")      # TX0 channels (K=4), (4, M, N)
        rf = rf - rf.mean(axis=1, keepdims=True)       # MTI (static removal)
        y.append(rf[:, :, rb].sum(0))
    return np.concatenate(y)

for tag in ("pms", "bms", "cms"):
    cubes, cfg = load_uw_mat(DATA / f"{tag}1000_30fs.mat")
    cubes = cubes.astype(np.complex128)
    moving = tag != "cms"
    d, r0 = chain(cubes, cfg, moving)
    med = np.median(d, axis=0)
    out = dict(n_frames_with_det=int(len(d)), median_R=med[0], median_v=med[1], median_az=med[2], median_snr=med[3],
               ref_R=REF[tag][0], ref_v=REF[tag][1], ref_az=REF[tag][2])
    fig, ax = plt.subplots(1, 3 if moving else 2, figsize=(15 if moving else 10, 3.6))
    P = r0.power_db
    ax[0].imshow(P, aspect="auto", origin="lower", cmap="viridis", vmin=np.percentile(P, 50), vmax=P.max(),
                 extent=[-cfg.max_velocity, cfg.max_velocity, 0, cfg.range_resolution * P.shape[0]])
    ax[0].set(xlabel="v [m/s]", ylabel="R [m]", title=f"{tag}: RD map frame 0", ylim=(0, 15))
    ax[1].scatter(d[:, 2], d[:, 0], c=np.arange(len(d)), s=10)
    ax[1].set(xlabel="azimuth [deg]", ylabel="R [m]", title="strongest detection per frame (colour = frame)")
    if moving:
        y = slow(cubes, cfg, med[0])
        prf = 1 / (cfg.chirp_period * cfg.n_tx)
        sp = dsp.microdoppler.spectrogram(y, prf, cfg.wavelength, nperseg=128, noverlap=112)
        pdb = sp.power_db
        ax[2].pcolormesh(sp.times, sp.velocity, pdb, shading="auto", cmap="inferno", vmin=pdb.max() - 35, vmax=pdb.max())
        ax[2].set(ylim=(-4, 4), xlabel="t [s] (frames concatenated)", ylabel="v [m/s]", title="micro-Doppler (MTI, 1 range bin)")
        # extent per column: span of bins within 20 dB of the column max
        ext = []
        for c in range(pdb.shape[1]):
            idx = np.where(pdb[:, c] > pdb[:, c].max() - 20)[0]
            ext.append(sp.velocity[idx.max()] - sp.velocity[idx.min()])
        out["md_extent_median"] = float(np.median(ext))
        out["md_extent_p95"] = float(np.percentile(ext, 95))
        out["md_torso_v"] = float(np.median(sp.velocity[np.argmax(pdb, 0)]))
        if tag == "pms":   # same chain on a simulated slow walker (Boulic model) at the measured R/v
            ped = Pedestrian((0.0, med[0], -1.0), (0, med[1], 0), height=1.75, seed=2)
            sim = np.stack([simulate_frame(cfg, Scene([ped]), f * cfg.frame_period, SimParams(snr_ref_db=25, ref_range=7), f)
                            for f in range(cubes.shape[0])])
            ys = slow(sim, cfg, med[0])
            sps = dsp.microdoppler.spectrogram(ys, prf, cfg.wavelength, nperseg=128, noverlap=112)
            e2 = []
            for c in range(sps.power.shape[1]):
                pc = sps.power_db[:, c]
                idx = np.where(pc > pc.max() - 20)[0]
                e2.append(sps.velocity[idx.max()] - sps.velocity[idx.min()])
            out["sim_md_extent_median"] = float(np.median(e2))
            out["sim_md_extent_p95"] = float(np.percentile(e2, 95))
    fig.tight_layout(); fig.savefig(IMG / f"real_{tag}.png", dpi=72); plt.close(fig)
    res[tag] = {k: float(v) for k, v in out.items()}
    print(tag, res[tag])
(OUT / "real_uw.json").write_text(json.dumps(res, indent=1))
