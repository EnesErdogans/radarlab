r"""Box occlusion (docs/design/3d.md §2.7): oriented boxes, slab test on the segment Q' → p_R with
Q' = Q + 1e-3·(p_R − Q)/|p_R − Q|. Occluded iff t_enter < t_exit, t_exit > 0 and t_enter < 1
(strict). A slab with |d_i| < 1e-300 (segment parallel to it) misses when |o_i| ≥ h_i.
"""
from __future__ import annotations

import numpy as np


def segment_hits_box(q, p_r, centre, axes_cols, half) -> bool:
    """Does the segment from phase centre ``q`` (offset 1e-3 m towards the radar) to ``p_r`` cross the box?"""
    q = np.asarray(q, float)
    p_r = np.asarray(p_r, float)
    d = p_r - q
    q1 = q + 1e-3 * d / np.sqrt(d @ d)
    A = np.asarray(axes_cols, float)
    o = A.T @ (q1 - np.asarray(centre, float))
    dd = A.T @ (p_r - q1)
    t_in, t_out = -np.inf, np.inf
    for i in range(3):
        h = float(half[i])
        if abs(dd[i]) < 1e-300:
            if abs(o[i]) >= h:
                return False
            continue
        t1, t2 = (-h - o[i]) / dd[i], (h - o[i]) / dd[i]
        t_in, t_out = max(t_in, min(t1, t2)), min(t_out, max(t1, t2))
    return bool(t_in < t_out and t_out > 0 and t_in < 1)
