// Frames and conventions (docs/design/3d.md §1): rotZXY, mount pose, Euler-rate ω, radar-frame observables.
// Matrices are row-major 3×3 arrays [R11, R12, R13, R21, …, R33]. Columns = images of the frame's x, y, z axes.

import type { Vec3 } from '../em/vec';

export type Mat3 = number[];

export const DEG = Math.PI / 180;
export const G0 = 9.80665;

/** rotZXY(ψ, θ, φ) = Rz(−ψ)·Rx(θ)·Ry(φ) (§1.1, written literally). */
export function rotZXY(psi: number, theta: number, phi: number): Mat3 {
  const cps = Math.cos(psi),
    sps = Math.sin(psi),
    ct = Math.cos(theta),
    st = Math.sin(theta),
    cph = Math.cos(phi),
    sph = Math.sin(phi);
  return [
    cps * cph + sps * st * sph,
    sps * ct,
    cps * sph - sps * st * cph,
    -sps * cph + cps * st * sph,
    cps * ct,
    -sps * sph - cps * st * cph,
    -ct * sph,
    st,
    ct * cph,
  ];
}

export const matVec = (R: Mat3, v: Vec3): Vec3 => [
  R[0] * v[0] + R[1] * v[1] + R[2] * v[2],
  R[3] * v[0] + R[4] * v[1] + R[5] * v[2],
  R[6] * v[0] + R[7] * v[1] + R[8] * v[2],
];
/** Rᵀ·v */
export const matTVec = (R: Mat3, v: Vec3): Vec3 => [
  R[0] * v[0] + R[3] * v[1] + R[6] * v[2],
  R[1] * v[0] + R[4] * v[1] + R[7] * v[2],
  R[2] * v[0] + R[5] * v[1] + R[8] * v[2],
];
export function matMul(A: Mat3, B: Mat3): Mat3 {
  const C = new Array<number>(9);
  for (let i = 0; i < 3; i++)
    for (let j = 0; j < 3; j++) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
  return C;
}
export const transpose = (R: Mat3): Mat3 => [R[0], R[3], R[6], R[1], R[4], R[7], R[2], R[5], R[8]];

/** Euler angles from a matrix (§1.1): θ = asin(R32), ψ = atan2(R12, R22), φ = atan2(−R31, R33). */
export function eulerFromMatrix(R: Mat3): { yaw: number; pitch: number; roll: number } {
  return { pitch: Math.asin(R[7]), yaw: Math.atan2(R[1], R[4]), roll: Math.atan2(-R[6], R[8]) };
}

/** Wrap to (−π, π]. */
export function wrapPi(x: number): number {
  let y = x - 2 * Math.PI * Math.floor((x + Math.PI) / (2 * Math.PI));
  if (y <= -Math.PI) y += 2 * Math.PI;
  return y;
}

/** Central-difference rate (§1.6): wrap(x(t+h) − x(t−h)) / (2h), h = 1e-4 s. */
export const RATE_H = 1e-4;
export function centralRate(f: (t: number) => number, t: number, h = RATE_H, wrap = true): number {
  const d = f(t + h) - f(t - h);
  return (wrap ? wrapPi(d) : d) / (2 * h);
}

/** ω_W from Euler rates (§1.6): −ψ̇·ẑ + θ̇·(cψ, −sψ, 0) + φ̇·(sψcθ, cψcθ, sθ). */
export function omegaFromEulerRates(psi: number, theta: number, dpsi: number, dtheta: number, dphi: number): Vec3 {
  const cps = Math.cos(psi),
    sps = Math.sin(psi),
    ct = Math.cos(theta),
    st = Math.sin(theta);
  return [dtheta * cps + dphi * sps * ct, -dtheta * sps + dphi * cps * ct, -dpsi + dphi * st];
}

/** Radar mount pose (§1.3). Angles in rad; shared JSON may use yawDeg/pitchDeg/rollDeg. */
export interface MountPose {
  position: Vec3;
  yaw: number;
  pitch: number;
  roll: number;
  velocity?: Vec3;
}
export const IDENTITY_MOUNT: MountPose = { position: [0, 0, 0], yaw: 0, pitch: 0, roll: 0 };

/** Parse a mount object (rad fields or …Deg fields); missing ⇒ identity at the origin (D9). */
export function parseMount(m: unknown): MountPose {
  if (!m || typeof m !== 'object') return { ...IDENTITY_MOUNT, position: [0, 0, 0] };
  const o = m as Record<string, unknown>;
  const ang = (k: string): number => (typeof o[k] === 'number' ? (o[k] as number) : typeof o[k + 'Deg'] === 'number' ? (o[k + 'Deg'] as number) * DEG : 0);
  const v = (o.velocity as number[] | undefined) ?? [0, 0, 0];
  if (v.some((x) => x !== 0)) throw new Error('mount.velocity must be [0,0,0] (moving radar is not supported yet, 3d.md §1.3)');
  const p = (o.position as number[] | undefined) ?? [0, 0, 0];
  return { position: [p[0], p[1], p[2]], yaw: ang('yaw'), pitch: ang('pitch'), roll: ang('roll') };
}

export const mountMatrix = (m: MountPose): Mat3 => rotZXY(m.yaw, m.pitch, m.roll);

export interface Observables {
  p: Vec3; // position in M
  v: Vec3; // velocity in M
  R: number;
  theta: number; // atan2(px, py)
  phi: number; // atan2(pz, hypot(px, py))
  vr: number; // p·v/R (positive = receding)
  u: Vec3; // p/R
}

/** Radar-frame observables of a world state (§1.7). R_WM may be passed precomputed. */
export function observables(mount: MountPose, pW: Vec3, vW: Vec3, RWM: Mat3 = mountMatrix(mount)): Observables {
  const d: Vec3 = [pW[0] - mount.position[0], pW[1] - mount.position[1], pW[2] - mount.position[2]];
  const p = matTVec(RWM, d);
  const v = matTVec(RWM, vW);
  const R = Math.hypot(p[0], p[1], p[2]);
  return {
    p,
    v,
    R,
    theta: Math.atan2(p[0], p[1]),
    phi: Math.atan2(p[2], Math.hypot(p[0], p[1])),
    vr: (p[0] * v[0] + p[1] * v[1] + p[2] * v[2]) / R,
    u: [p[0] / R, p[1] / R, p[2] / R],
  };
}
