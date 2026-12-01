// Box occluders (docs/design/3d.md §2.7): slab test of the segment Q' → p_R in each occluder's frame.
import type { Axes, Vec3 } from '../../em/vec';
import type { Mat3 } from '../../geom/frames';
import { matVec } from '../../geom/frames';

export interface OccluderSpec {
  c: Vec3; // body frame
  half: Vec3;
  axes?: Axes; // rows, body frame
  opaque?: boolean;
}

/** World-frame box: centre and axes rows (unit). */
export interface WorldBox {
  c: Vec3;
  ax: Axes;
  half: Vec3;
  opaque: boolean;
}

export function boxToWorld(o: OccluderSpec, p: Vec3, R: Mat3): WorldBox {
  const ax = o.axes ?? [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
  ];
  const c = matVec(R, o.c);
  return { c: [p[0] + c[0], p[1] + c[1], p[2] + c[2]], ax: [matVec(R, ax[0]), matVec(R, ax[1]), matVec(R, ax[2])], half: o.half, opaque: o.opaque ?? true };
}

/** True if the segment a → b (t ∈ [0, 1]) intersects the box: t_enter < t_exit, t_exit > 0, t_enter < 1. */
export function segmentHitsBox(a: Vec3, b: Vec3, box: WorldBox): boolean {
  const da: Vec3 = [a[0] - box.c[0], a[1] - box.c[1], a[2] - box.c[2]];
  const db: Vec3 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
  let tEnter = -Infinity,
    tExit = Infinity;
  for (let i = 0; i < 3; i++) {
    const e = box.ax[i];
    const o = e[0] * da[0] + e[1] * da[1] + e[2] * da[2];
    const d = e[0] * db[0] + e[1] * db[1] + e[2] * db[2];
    const h = box.half[i];
    if (d === 0) {
      if (o <= -h || o >= h) return false;
      continue;
    }
    let t1 = (-h - o) / d,
      t2 = (h - o) / d;
    if (t1 > t2) [t1, t2] = [t2, t1];
    if (t1 > tEnter) tEnter = t1;
    if (t2 < tExit) tExit = t2;
  }
  return tEnter < tExit && tExit > 0 && tEnter < 1;
}

/** O ∈ {0, 1} for a phase centre Q (W) and radar p_R; skips the host box. */
export function occluded(Q: Vec3, pR: Vec3, boxes: WorldBox[], host: number | null | undefined, hostOffset = 0): boolean {
  const dx = pR[0] - Q[0],
    dy = pR[1] - Q[1],
    dz = pR[2] - Q[2];
  const n = Math.hypot(dx, dy, dz);
  const a: Vec3 = [Q[0] + (1e-3 * dx) / n, Q[1] + (1e-3 * dy) / n, Q[2] + (1e-3 * dz) / n];
  for (let i = 0; i < boxes.length; i++) {
    if (host !== null && host !== undefined && i === host + hostOffset) continue;
    if (!boxes[i].opaque) continue;
    if (segmentHitsBox(a, pR, boxes[i])) return true;
  }
  return false;
}
