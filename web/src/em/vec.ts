// Tiny 3-vector helpers (plain tuples) for the EM / geometry layer.
export type Vec3 = [number, number, number];

export const dot = (a: Vec3, b: Vec3): number => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a: Vec3, b: Vec3): Vec3 => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const vadd = (a: Vec3, b: Vec3): Vec3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const vsub = (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const vscale = (a: Vec3, s: number): Vec3 => [a[0] * s, a[1] * s, a[2] * s];
export const norm = (a: Vec3): number => Math.hypot(a[0], a[1], a[2]);
export function normalize(a: Vec3): Vec3 {
  const n = norm(a);
  return [a[0] / n, a[1] / n, a[2] / n];
}

/** Rows-as-axes matrix (axes[i] = ê_{i+1} in the parent frame): parent → local is axes·v. */
export type Axes = [Vec3, Vec3, Vec3];
export const IDENTITY_AXES: Axes = [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
];
/** Components of a parent-frame vector in the local frame (ê1·v, ê2·v, ê3·v). */
export const toLocal = (ax: Axes, v: Vec3): Vec3 => [dot(ax[0], v), dot(ax[1], v), dot(ax[2], v)];
/** Parent-frame vector of local components: Σ q_i ê_i. */
export const fromLocal = (ax: Axes, q: Vec3): Vec3 => [
  ax[0][0] * q[0] + ax[1][0] * q[1] + ax[2][0] * q[2],
  ax[0][1] * q[0] + ax[1][1] * q[1] + ax[2][1] * q[2],
  ax[0][2] * q[0] + ax[1][2] * q[1] + ax[2][2] * q[2],
];
