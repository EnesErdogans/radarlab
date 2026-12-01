// Small helpers shared by the class models.
import type { Axes, Vec3 } from '../../em/vec';

export const TWO_PI = 2 * Math.PI;
export const DEG = Math.PI / 180;

export function unit(v: Vec3): Vec3 {
  const n = Math.hypot(v[0], v[1], v[2]);
  return [v[0] / n, v[1] / n, v[2] / n];
}
export const crs = (a: Vec3, b: Vec3): Vec3 => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
export const dt3 = (a: Vec3, b: Vec3): number => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const add3 = (a: Vec3, b: Vec3): Vec3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub3 = (a: Vec3, b: Vec3): Vec3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const mul3 = (a: Vec3, s: number): Vec3 => [a[0] * s, a[1] * s, a[2] * s];
/** a + s·b */
export const axpy = (a: Vec3, s: number, b: Vec3): Vec3 => [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]];

/** Rodrigues rotation of v about unit axis k by angle a (right-handed). */
export function rodrigues(v: Vec3, k: Vec3, a: number): Vec3 {
  const c = Math.cos(a),
    s = Math.sin(a);
  const kxv = crs(k, v),
    kv = dt3(k, v);
  return [v[0] * c + kxv[0] * s + k[0] * kv * (1 - c), v[1] * c + kxv[1] * s + k[1] * kv * (1 - c), v[2] * c + kxv[2] * s + k[2] * kv * (1 - c)];
}

/** Right-handed orthonormal axes with ê1 = e1 (unit) and ê2 ⟂ ê1 chosen from a reference vector. */
export function axesFromE1(e1: Vec3, ref: Vec3 = [0, 0, 1]): Axes {
  let r = ref;
  if (Math.abs(dt3(e1, r)) > 0.99) r = Math.abs(e1[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
  const e2 = unit(sub3(r, mul3(e1, dt3(e1, r))));
  return [e1, e2, crs(e1, e2)];
}
/** Right-handed axes with ê3 = e3 (unit), ê1 from a reference vector. */
export function axesFromE3(e3: Vec3, ref: Vec3 = [1, 0, 0]): Axes {
  let r = ref;
  if (Math.abs(dt3(e3, r)) > 0.99) r = Math.abs(e3[1]) < 0.9 ? [0, 1, 0] : [0, 0, 1];
  const e1 = unit(sub3(r, mul3(e3, dt3(e3, r))));
  return [e1, crs(e3, e1), e3];
}

/** Deep merge (plain objects only; arrays and scalars of `b` win). */
export function deepMerge<T>(a: T, b: unknown): T {
  if (b === undefined) return a;
  if (!a || typeof a !== 'object' || Array.isArray(a) || !b || typeof b !== 'object' || Array.isArray(b)) return b as T;
  const o: Record<string, unknown> = { ...(a as Record<string, unknown>) };
  for (const [k, v] of Object.entries(b as Record<string, unknown>)) o[k] = deepMerge(o[k], v);
  return o as T;
}

/** Python `segment_frame`: rows (ê1, ê2, ê3) with ê3 = d̂, ê1 = normalize(x̂ − (x̂·d̂)d̂) (ŷ if |d̂_x| > 1 − 1e-9), ê2 = ê3 × ê1. */
export function segmentFrame(d0: Vec3): Axes {
  const d = unit(d0);
  const ref: Vec3 = Math.abs(d[0]) > 1 - 1e-9 ? [0, 1, 0] : [1, 0, 0];
  const e1 = unit(sub3(ref, mul3(d, dt3(ref, d))));
  return [e1, crs(d, e1), d];
}
/** Python `tube_axes`: rows (ê1 = d̂, ê2, ê3) for a cylinder/wire along d. */
export function tubeAxes(d0: Vec3): Axes {
  const F = segmentFrame(d0);
  return [F[2], F[0], F[1]];
}
/** Rows of Rx(a)ᵀ, i.e. the columns of Rx(a) = [[1,0,0],[0,c,−s],[0,s,c]] as axes. */
export function rxAxes(a: number): Axes {
  const c = Math.cos(a),
    s = Math.sin(a);
  return [
    [1, 0, 0],
    [0, c, s],
    [0, -s, c],
  ];
}
