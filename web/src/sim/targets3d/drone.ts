// Multirotor drone (docs/design/3d.md §2.8): blade primitives on tilted rotor discs, per-rotor rpm and phase.
import type { Vec3 } from '../../em/vec';
import type { AttitudeState } from '../../geom/attitude';
import { G0 } from '../../geom/frames';
import type { TrajState } from '../../geom/trajectory';
import { mulberry32 } from '../rng';
import type { ClassModel, ModelCtx, Part } from './model';
import { DEG, TWO_PI, crs, rodrigues, tubeAxes } from './util';

export interface DroneParams {
  nRotors: number;
  nBlades: number;
  armLength: number; // A
  rotorZ: number;
  rpmHover: number;
  rpmOffsets: number[] | null;
  psi0: (number | null)[] | null; // explicit per-rotor phases override the draws
  bladeLength: number; // L (tip radius)
  bladeRoot: number; // L0
  bladeChord: number;
  bladeEdgeRadius: number;
  bladePitchDeg: number;
  bladeMaterial: string;
  hullSemiAxes: Vec3;
  hullMaterial: string;
  coreSemiAxes: Vec3;
  coreMaterial: string;
  motorRadius: number;
  motorLength: number;
  motorMaterial: string;
  armRadius: number;
  armInner: number;
  frameMaterial: string;
  cameraRadius: number;
  cameraPos: Vec3;
  cameraMaterial: string;
}

const ZERO: Vec3 = [0, 0, 0];

export class DroneModel implements ClassModel {
  readonly occluders = [];
  readonly nParts: number;
  readonly centre: Vec3 = [0, 0, 0];
  readonly psi0: number[];
  private hubs: Vec3[] = [];
  private alpha: number[] = [];
  private staticParts: Part[] = [];
  constructor(readonly p: DroneParams, ctx: ModelCtx) {
    const nR = p.nRotors;
    const rng = mulberry32(ctx.seed);
    // §2.8 draw order: psi0_k = 2π·u_k for k = 0..nR−1 (always drawn; explicit values override)
    this.psi0 = Array.from({ length: nR }, (_, k) => {
      const u = TWO_PI * rng();
      return p.psi0?.[k] ?? u;
    });
    for (let k = 0; k < nR; k++) {
      const a = 45 * DEG + (k * TWO_PI) / nR;
      this.alpha.push(a);
      this.hubs.push([p.armLength * Math.sin(a), p.armLength * Math.cos(a), p.rotorZ]);
    }
    const sp = this.staticParts;
    sp.push({ prim: { kind: 'ellipsoid', c: [0, 0, 0], a1: p.hullSemiAxes[0], a2: p.hullSemiAxes[1], a3: p.hullSemiAxes[2], material: p.hullMaterial }, bdot: ZERO });
    sp.push({ prim: { kind: 'ellipsoid', c: [0, 0, 0], a1: p.coreSemiAxes[0], a2: p.coreSemiAxes[1], a3: p.coreSemiAxes[2], material: p.coreMaterial }, bdot: ZERO });
    const cr = p.cameraRadius;
    sp.push({ prim: { kind: 'sphere', c: p.cameraPos, r: cr, material: p.cameraMaterial }, bdot: ZERO });
    for (let k = 0; k < nR; k++) {
      const a = this.alpha[k];
      const h = this.hubs[k];
      sp.push({
        prim: { kind: 'cylinder', c: h, axes: [[0, 0, 1], [1, 0, 0], [0, 1, 0]], ra: p.motorRadius, L: p.motorLength, material: p.motorMaterial },
        bdot: ZERO,
      });
      const rm = 0.5 * (p.armInner + p.armLength);
      const e1: Vec3 = [Math.sin(a), Math.cos(a), 0];
      sp.push({
        prim: { kind: 'cylinder', c: [rm * e1[0], rm * e1[1], 0], axes: tubeAxes(e1), ra: p.armRadius, L: p.armLength - p.armInner, material: p.frameMaterial },
        bdot: ZERO,
      });
    }
    this.nParts = sp.length + nR * p.nBlades;
  }

  /** Rotor angular speeds Ω_k [rad/s] (rpm_k = rpmHover·√(|f|/g)·(1 + offset_k)). */
  omegas(att: AttitudeState): number[] {
    const f = att.f;
    const scale = f ? Math.sqrt(Math.hypot(f[0], f[1], f[2]) / G0) : 1;
    return this.hubs.map((_, k) => (TWO_PI * this.p.rpmHover * scale * (1 + (this.p.rpmOffsets?.[k] ?? 0))) / 60);
  }

  emit(t: number, _tr: TrajState, att: AttitudeState, out: Part[]): void {
    // Python order: hull, core, camera, then per rotor k: motor, arm, blades
    for (let i = 0; i < 3; i++) out.push(this.staticParts[i]);
    this.emitBlades(t, att, out, null);
  }

  private emitBlades(t: number, att: AttitudeState, out: Part[] | null, tips: { b: Vec3; bdot: Vec3 }[] | null): void {
    const p = this.p,
      nB = p.nBlades;
    const om = this.omegas(att);
    const rc = 0.5 * (p.bladeLength + p.bladeRoot);
    const zeta = p.bladePitchDeg * DEG;
    for (let k = 0; k < this.hubs.length; k++) {
      const sk = k % 2 === 0 ? 1 : -1;
      const h = this.hubs[k];
      if (out) out.push(this.staticParts[3 + 2 * k], this.staticParts[4 + 2 * k]);
      const psik = sk * om[k] * t + this.psi0[k];
      for (let b = 0; b < nB; b++) {
        const beta = psik + (TWO_PI * b) / nB;
        const cb = Math.cos(beta),
          sb = Math.sin(beta);
        const u: Vec3 = [cb, sb, 0];
        const w = sk * om[k];
        if (out) {
          const e3 = rodrigues([0, 0, 1], u, zeta);
          const e2 = crs(e3, u);
          out.push({
            prim: { kind: 'blade', c: [h[0] + rc * cb, h[1] + rc * sb, h[2]], axes: [u, e2, e3], l: p.bladeLength - p.bladeRoot, w: p.bladeChord, re: p.bladeEdgeRadius, twoSided: true, material: p.bladeMaterial },
            bdot: [-w * rc * sb, w * rc * cb, 0],
          });
        }
        if (tips) {
          const L = p.bladeLength;
          tips.push({ b: [h[0] + L * cb, h[1] + L * sb, h[2]], bdot: [-w * L * sb, w * L * cb, 0] });
        }
      }
    }
  }

  extraPoints(t: number, _tr: TrajState, att: AttitudeState): { b: Vec3; bdot: Vec3 }[] {
    const tips: { b: Vec3; bdot: Vec3 }[] = [];
    this.emitBlades(t, att, null, tips);
    return tips;
  }

  microPeriod(_tr: TrajState, att: AttitudeState): number {
    const om = Math.max(...this.omegas(att));
    return om > 0 ? TWO_PI / om : Infinity;
  }

  tipSpeed(_tr: TrajState, att: AttitudeState): number {
    return Math.max(...this.omegas(att)) * this.p.bladeLength;
  }
}
