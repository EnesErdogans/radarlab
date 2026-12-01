// Attitude modes (docs/design/3d.md §2.3): fixed / ground / path / multirotor → ψ, θ, φ, rates, R_WB, ω_W.

import type { Vec3 } from '../em/vec';
import { DEG, G0, type Mat3, centralRate, omegaFromEulerRates, rotZXY } from './frames';
import type { TrajState, Trajectory } from './trajectory';

export type AttitudeMode = 'fixed' | 'ground' | 'path' | 'multirotor';

export interface AttitudeSpec {
  mode: AttitudeMode;
  yaw0?: number;
  pitch0?: number;
  roll0?: number;
  yawRate?: number;
  pitchRate?: number;
  rollRate?: number;
  vMin?: number;
  yawMode?: 'velocity' | 'fixed';
  drag?: number[];
  // degree variants accepted from shared JSON
  yaw0Deg?: number;
  pitch0Deg?: number;
  roll0Deg?: number;
  yawRateDeg?: number;
  pitchRateDeg?: number;
  rollRateDeg?: number;
}

export interface AttitudeState {
  yaw: number;
  pitch: number;
  roll: number;
  dyaw: number;
  dpitch: number;
  droll: number;
  R: Mat3; // R_WB
  omega: Vec3; // ω_W
  /** Multirotor specific force f (world), else undefined. */
  f?: Vec3;
}

const num = (o: AttitudeSpec, k: keyof AttitudeSpec, kd: keyof AttitudeSpec, def = 0): number => {
  const v = o[k];
  if (typeof v === 'number') return v;
  const d = o[kd];
  return typeof d === 'number' ? d * DEG : def;
};

export class Attitude {
  readonly mode: AttitudeMode;
  readonly yaw0: number;
  readonly pitch0: number;
  readonly roll0: number;
  readonly yawRate: number;
  readonly pitchRate: number;
  readonly rollRate: number;
  readonly vMin: number;
  readonly yawMode: 'velocity' | 'fixed';
  readonly c1: number;
  readonly c2: number;
  constructor(
    spec: AttitudeSpec,
    readonly traj: Trajectory,
  ) {
    this.mode = spec.mode;
    this.yaw0 = num(spec, 'yaw0', 'yaw0Deg');
    this.pitch0 = num(spec, 'pitch0', 'pitch0Deg');
    this.roll0 = num(spec, 'roll0', 'roll0Deg');
    this.yawRate = num(spec, 'yawRate', 'yawRateDeg');
    this.pitchRate = num(spec, 'pitchRate', 'pitchRateDeg');
    this.rollRate = num(spec, 'rollRate', 'rollRateDeg');
    this.vMin = spec.vMin ?? 0.1;
    this.yawMode = spec.yawMode ?? 'velocity';
    this.c1 = spec.drag?.[0] ?? 0.35;
    this.c2 = spec.drag?.[1] ?? 0;
  }

  /** Specific force f = a + (0,0,g) + (c1 + c2|v|)·v (multirotor). */
  specificForce(st: TrajState): Vec3 {
    const { v, a } = st;
    const k = this.c1 + this.c2 * Math.hypot(v[0], v[1], v[2]);
    return [a[0] + k * v[0], a[1] + k * v[1], a[2] + G0 + k * v[2]];
  }

  private headingYaw(v: Vec3): number {
    return Math.hypot(v[0], v[1]) > this.vMin ? Math.atan2(v[0], v[1]) : this.yaw0;
  }

  /** Euler angles at time t (no rates). */
  angles(t: number, st: TrajState = this.traj.state(t)): [number, number, number] {
    switch (this.mode) {
      case 'fixed':
        return [this.yaw0 + this.yawRate * t, this.pitch0 + this.pitchRate * t, this.roll0 + this.rollRate * t];
      case 'ground':
        return [this.headingYaw(st.v), 0, 0];
      case 'path': {
        const psi = this.headingYaw(st.v);
        const vh = Math.hypot(st.v[0], st.v[1]);
        const theta = Math.atan2(st.v[2], vh);
        const dpsi = centralRate((x) => this.headingYaw(this.traj.state(x).v), t);
        return [psi, theta, Math.atan((vh * dpsi) / G0)];
      }
      case 'multirotor': {
        const f = this.specificForce(st);
        const fn = Math.hypot(f[0], f[1], f[2]);
        const n: Vec3 = [f[0] / fn, f[1] / fn, f[2] / fn];
        const psi = this.yawMode === 'velocity' ? this.headingYaw(st.v) : this.yaw0;
        // n_h = Rz(ψ)·n̂, Rz(a) = [[cos a, −sin a, 0], [sin a, cos a, 0], [0, 0, 1]]
        const c = Math.cos(psi),
          s = Math.sin(psi);
        const nhx = c * n[0] - s * n[1],
          nhy = s * n[0] + c * n[1],
          nhz = n[2];
        const phi = Math.asin(nhx),
          theta = Math.atan2(-nhy, nhz);
        return [psi, theta + this.pitch0, phi + this.roll0];
      }
    }
  }

  state(t: number, st: TrajState = this.traj.state(t)): AttitudeState {
    const [yaw, pitch, roll] = this.angles(t, st);
    let dyaw: number, dpitch: number, droll: number;
    if (this.mode === 'fixed') {
      dyaw = this.yawRate;
      dpitch = this.pitchRate;
      droll = this.rollRate;
    } else {
      dyaw = centralRate((x) => this.angles(x)[0], t);
      if (this.mode === 'ground') dpitch = droll = 0;
      else {
        dpitch = centralRate((x) => this.angles(x)[1], t);
        droll = centralRate((x) => this.angles(x)[2], t);
      }
    }
    const out: AttitudeState = {
      yaw,
      pitch,
      roll,
      dyaw,
      dpitch,
      droll,
      R: rotZXY(yaw, pitch, roll),
      omega: omegaFromEulerRates(yaw, pitch, dyaw, dpitch, droll),
    };
    if (this.mode === 'multirotor') out.f = this.specificForce(st);
    return out;
  }
}
