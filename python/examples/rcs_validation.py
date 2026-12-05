"""RCS vs aspect of the 3-D composite targets and the class means (S8 R7, docs/design/3d.md §2.8).
Writes out/rcs_validation.png and out/rcs_validation.md."""
import numpy as np

from _style import OUT, plt
from radarlab.geom import MountPose
from radarlab.targets import from_spec

C = 299792458.0


def rcs_curve(cls, f, R=30.0, h=0.6, n=360):
    k = 2 * np.pi * f / C
    out = []
    for az in np.arange(n) * 360.0 / n:
        s = from_spec({"class": cls, "trajectory": {"type": "cv", "p0": [0, 0, 0]},
                       "attitude": {"mode": "fixed", "yaw0": float(np.deg2rad(az))}}).samples(
            np.array([0.0]), MountPose([0, R, h], yaw=np.pi), f)
        out.append(abs(np.sum(s.amp[:, 0] * np.exp(-2j * k * np.linalg.norm(s.pos[:, 0], axis=-1)))) ** 2)
    return np.arange(n) * 360.0 / n, np.array(out)


rows = [("drone", 25e9, 0.0, 720, "-12.4 ± 3 (Ezuma P4 Pro)"), ("pedestrian", 77e9, 1.0, 360, "[-10, 0]"),
        ("car", 77e9, 0.6, 1440, "10 ± 3"), ("bird", 77e9, 0.0, 360, "[-30, -20]")]
fig, axes = plt.subplots(1, 4, figsize=(16, 3.8), layout="constrained")
lines = ["| class | f [GHz] | radar h [m] | mean σ (linear, over azimuth) [dBsm] | target (S8 R7) |", "|---|---|---|---|---|"]
for ax, (cls, f, h, n, ref) in zip(axes, rows):
    az, c = rcs_curve(cls, f, h=h, n=n)
    db = 10 * np.log10(np.maximum(c, 1e-12))
    ax.plot(az, db, lw=0.7)
    m = 10 * np.log10(c.mean())
    ax.axhline(m, ls="--", lw=0.8, color="#5f5e58")
    ax.set(title=f"{cls}, {f / 1e9:.0f} GHz (mean {m:.1f} dBsm)", xlabel="aspect (yaw) [deg]", ylim=(max(db.min(), m - 45), db.max() + 3))
    lines.append(f"| {cls} | {f / 1e9:.0f} | {h} | {m:.1f} | {ref} |")
axes[0].set_ylabel("RCS [dBsm]")
fig.savefig(OUT / "rcs_validation.png")
(OUT / "rcs_validation.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
