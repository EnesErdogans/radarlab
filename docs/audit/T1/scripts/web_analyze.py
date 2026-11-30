"""Analyse docs/audit/T1/out/web_results.json (written by harness/web_harness.audit.ts).
python -I web_analyze.py <repo_root>  → out/web_summary.json, img/web_M*.png.
Raw slow-time arrays are dropped from the summary (re-run the harness to regenerate)."""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(ROOT / "python/src"))
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from radarlab.dsp import microdoppler as md
r = json.loads((ROOT / "docs/audit/T1/out/web_results.json").read_text())
IMG = ROOT / "docs/audit/T1/img"
summ = {}
for k, v in r.items():
    if "re" not in v:
        summ[k] = v
        continue
    y = np.asarray(v["re"]) + 1j * np.asarray(v["im"])
    tr = v["truth"]
    nps = 2048 if "ped" in k else 1024
    sp = md.spectrogram(y, v["prf"], v["lambda"], nperseg=nps, noverlap=nps - 128)
    lo, hi = md.doppler_extent(sp, -30)
    # the UI's own spectrogram (ring buffer, 64-chirp Hann window, 128-pt FFT)
    nf, cols = v["specNfft"], v["specCols"]
    S = np.asarray(v["spec"]).reshape(cols, nf)
    S = np.roll(S, -v["specHead"], axis=0)[-min(v["specFilled"], cols):]
    vel_ui = (np.arange(nf) - nf / 2) * v["prf"] / nf * v["lambda"] / 2
    pmax = 10 * np.log10(S.max(0) + 1e-30)
    idx = np.where(pmax >= pmax.max() - 30)[0]
    ui_ext = [float(vel_ui[idx.min()]), float(vel_ui[idx.max()])]
    fig, ax = plt.subplots(1, 2, figsize=(13, 3.4), gridspec_kw=dict(width_ratios=[2, 1]))
    pdb = sp.power_db
    ax[0].pcolormesh(sp.times, sp.velocity, pdb, shading="auto", cmap="inferno", vmin=pdb.max() - 45, vmax=pdb.max())
    lim = 80 if "drone" in k else (15 if "bird" in k else 6)
    ax[0].set(ylim=(-lim, lim), xlabel="t [s]", ylabel="v_r [m/s]", title=f"web engine slow time, offline STFT ({nps})")
    if "drone" in k:
        e = 0.12 * 2 * np.pi * 5400 / 60 * np.cos(np.radians(tr["el"]))
        for s_ in (1, -1):
            ax[0].axhline(tr["vr"] + s_ * e, color="c", ls="--", lw=1)
    ax[0].axhline(tr["vr"], color="w", ls=":", lw=1)
    Sd = 10 * np.log10(S.T + 1e-30)
    ax[1].imshow(Sd, aspect="auto", origin="lower", cmap="inferno", vmin=Sd.max() - 45, vmax=Sd.max(),
                 extent=[0, Sd.shape[1], vel_ui[0], vel_ui[-1]])
    ax[1].set(ylim=(-lim, lim), xlabel="column", title="UI spectrogram buffer (64-chirp window)")
    fig.suptitle(f"web {k}: truth R={tr['R']:.1f} m, el={tr['el']:.1f}°, v_r={tr['vr']:.2f}")
    fig.tight_layout(); fig.savefig(IMG / f"web_{k}.png", dpi=72); plt.close(fig)
    summ[k] = dict(truth=tr, extent=[lo, hi], ui_extent=ui_ext, ui_dv=float(vel_ui[1] - vel_ui[0]))
(ROOT / "docs/audit/T1/out/web_summary.json").write_text(json.dumps(summ, indent=1))
for k, v in summ.items():
    if "rows" in v:
        for row in v["rows"]:
            e = row.get("err")
            print(k, v["nDet"], {a: round(b, 2) for a, b in e.items()} if e else "MISS", "tracks", [{a: round(b, 1) for a, b in t.items()} for t in v["tracks"]][:3], v["truthNow"][:1] if k.startswith("S4") else "")
    else:
        print(k, v["truth"]["el"], v["extent"], v["ui_extent"])
