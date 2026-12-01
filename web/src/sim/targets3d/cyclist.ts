// Cyclist (docs/design/3d.md §2.8): rolling spoked wheels (wire spokes + tangent rim wires), crank and pedals,
// frame tubes, rider with two-link IK legs (knee towards +y, clamped when out of reach).
import type { Vec3 } from '../../em/vec';
import type { AttitudeState } from '../../geom/attitude';
import type { TrajState } from '../../geom/trajectory';
import { mulberry32 } from '../rng';
import type { ClassModel, ModelCtx, Part } from './model';
import type { PrimitiveSpec } from '../../em/primitives';
import type { Axes } from '../../em/vec';

const ell = (c: Vec3, axes: Axes, a1: number, a2: number, a3: number, material: string): PrimitiveSpec => ({ kind: 'ellipsoid', c, axes, a1, a2, a3, material });
import { DEG, TWO_PI, add3, axpy, crs, dt3, mul3, rxAxes, segmentFrame, sub3, tubeAxes } from './util';

export interface CyclistParams {
  wheelRadius: number;
  wheelbase: number;
  nSpokes: number;
  spokeInset: number;
  spokeRadius: number;
  spokeMaterial: string;
  nRim: number;
  rimWireRadius: number;
  rimMaterial: string;
  bottomBracket: Vec3;
  crankLength: number;
  gearRatio: number;
  pedalX: number;
  pedalRadius: number;
  pedalMaterial: string;
  tubeRadius: number;
  frameMaterial: string;
  frameTubes: [Vec3, Vec3][];
  hip: Vec3;
  thigh: number;
  shank: number;
  thighRadius: number;
  shankRadius: number;
  torsoPitchDeg: number;
  torsoSemiAxes: Vec3;
  headCentre: Vec3;
  headSemiAxes: Vec3;
  shoulders: Vec3[];
  hands: Vec3[];
  armRadius: number;
  riderMaterial: string;
}

const ZERO: Vec3 = [0, 0, 0];
const X: Vec3 = [1, 0, 0];

/**
 * Port of the Python CyclistTarget3D. Emission order: frame tubes, torso, head, arm R, arm L, front spokes,
 * front rim, rear spokes, rear rim, pedal R, pedal L, thigh R, shank R, thigh L, shank L.
 * Wheel angle ϑ_w = s/r_w + ϑ0_w, crank χ = s/(r_w·G) + χ0 (s = travelled distance, ϑ̇ = |v|/r_w).
 */
export class CyclistModel implements ClassModel {
  readonly occluders = [];
  readonly nParts: number;
  readonly centre: Vec3 = [0, 0, 0.9];
  readonly chi0: number;
  readonly th0: [number, number]; // front, rear
  private staticParts: Part[] = [];
  constructor(
    readonly p: CyclistParams,
    ctx: ModelCtx,
  ) {
    const rng = mulberry32(ctx.seed);
    // draw order: u0 → χ0, u1 → ϑ0_front, u2 → ϑ0_rear
    this.chi0 = TWO_PI * rng();
    this.th0 = [TWO_PI * rng(), TWO_PI * rng()];
    for (const [a, b] of p.frameTubes) {
      const d = sub3(b, a);
      this.staticParts.push({ prim: { kind: 'cylinder', c: axpy(a, 0.5, d), axes: tubeAxes(d), ra: p.tubeRadius, L: Math.hypot(...d), material: p.frameMaterial }, bdot: ZERO });
    }
    const tp = p.torsoPitchDeg * DEG;
    const ts = p.torsoSemiAxes;
    this.staticParts.push({ prim: ell(axpy(p.hip, ts[2], [0, Math.sin(tp), Math.cos(tp)]), rxAxes(-tp), ts[0], ts[1], ts[2], p.riderMaterial), bdot: ZERO });
    const hs = p.headSemiAxes;
    this.staticParts.push({ prim: ell(p.headCentre, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], hs[0], hs[1], hs[2], p.riderMaterial), bdot: ZERO });
    p.shoulders.forEach((sh, k) => {
      const d = sub3(p.hands[k], sh);
      const r = p.armRadius;
      this.staticParts.push({ prim: ell(axpy(sh, 0.5, d), segmentFrame(d), r, r, Math.hypot(...d) / 2, p.riderMaterial), bdot: ZERO });
    });
    this.nParts = this.staticParts.length + 2 * (p.nSpokes + p.nRim) + 2 + 4;
  }

  private speed(tr: TrajState): number {
    return Math.hypot(tr.v[0], tr.v[1], tr.v[2]);
  }

  /** Pedal positions/velocities (right χ at x = +pedalX, left χ + π at −pedalX), body frame. */
  private pedals(tr: TrajState): { pos: Vec3; vel: Vec3 }[] {
    const p = this.p;
    const s = tr.s ?? 0;
    const chi = s / (p.wheelRadius * p.gearRatio) + this.chi0;
    const chid = this.speed(tr) / (p.wheelRadius * p.gearRatio);
    return (
      [
        [1, chi],
        [-1, chi + Math.PI],
      ] as [number, number][]
    ).map(([sg, c]) => ({
      pos: add3(p.bottomBracket, [sg * p.pedalX, p.crankLength * Math.sin(c), -p.crankLength * Math.cos(c)]),
      vel: [0, chid * p.crankLength * Math.cos(c), chid * p.crankLength * Math.sin(c)] as Vec3,
    }));
  }

  emit(_t: number, tr: TrajState, _a: AttitudeState, out: Part[]): void {
    const p = this.p;
    const rw = p.wheelRadius;
    if (tr.s === null) throw new Error('cyclist: trajectory has no travelled distance s(t)');
    for (const s of this.staticParts) out.push(s);
    const wd = this.speed(tr) / rw;
    const wheels: [number, number][] = [
      [p.wheelbase / 2, this.th0[0]],
      [-p.wheelbase / 2, this.th0[1]],
    ];
    for (const [yh, th0] of wheels) {
      const hub: Vec3 = [0, yh, rw];
      const th = tr.s / rw + th0;
      const rc = 0.5 * (p.spokeInset + rw);
      for (let j = 0; j < p.nSpokes; j++) {
        const g = th + (TWO_PI * j) / p.nSpokes;
        const d: Vec3 = [0, Math.sin(g), Math.cos(g)];
        const tg: Vec3 = [0, Math.cos(g), -Math.sin(g)];
        out.push({ prim: { kind: 'wire', c: axpy(hub, rc, d), axes: [d, X, crs(d, X)], L: rw - p.spokeInset, rw: p.spokeRadius, material: p.spokeMaterial }, bdot: mul3(tg, wd * rc) });
      }
      const rr = rw * Math.cos(Math.PI / p.nRim);
      const segL = 2 * rw * Math.sin(Math.PI / p.nRim);
      for (let j = 0; j < p.nRim; j++) {
        const g = th + (TWO_PI * j) / p.nRim;
        const d: Vec3 = [0, Math.sin(g), Math.cos(g)];
        const tg: Vec3 = [0, Math.cos(g), -Math.sin(g)];
        out.push({ prim: { kind: 'wire', c: axpy(hub, rr, d), axes: [tg, X, crs(tg, X)], L: segL, rw: p.rimWireRadius, material: p.rimMaterial }, bdot: mul3(tg, wd * rr) });
      }
    }
    const ped = this.pedals(tr);
    for (const q of ped) out.push({ prim: { kind: 'sphere', c: q.pos, r: p.pedalRadius, material: p.pedalMaterial }, bdot: q.vel });
    const L1 = p.thigh,
      L2 = p.shank;
    for (let i = 0; i < 2; i++) {
      const sg = i === 0 ? 1 : -1;
      const hip: Vec3 = [sg * p.pedalX, p.hip[1], p.hip[2]];
      const { K, Kd } = ik2(hip, ped[i].pos, ped[i].vel, L1, L2);
      for (const [A, B, Ad, Bd, L, r] of [
        [hip, K, ZERO, Kd, L1, p.thighRadius],
        [K, ped[i].pos, Kd, ped[i].vel, L2, p.shankRadius],
      ] as [Vec3, Vec3, Vec3, Vec3, number, number][]) {
        const seg = sub3(B, A);
        out.push({ prim: ell(axpy(A, 0.5, seg), segmentFrame(seg), r, r, L / 2, p.riderMaterial), bdot: mul3(add3(Ad, Bd), 0.5) });
      }
    }
  }

  extraPoints(_t: number, tr: TrajState): { b: Vec3; bdot: Vec3 }[] {
    // wheel tops move at +V relative to the body (2V absolute)
    const rw = this.p.wheelRadius,
      V = this.speed(tr);
    const pts = [this.p.wheelbase / 2, -this.p.wheelbase / 2].map((y) => ({ b: [0, y, 2 * rw] as Vec3, bdot: [0, V, 0] as Vec3 }));
    return pts.concat(this.pedals(tr).map((q) => ({ b: q.pos, bdot: q.vel })));
  }

  microPeriod(tr: TrajState): number {
    const V = this.speed(tr);
    return V > 0.05 ? (TWO_PI * this.p.wheelRadius * this.p.gearRatio) / V : Infinity;
  }
}

/**
 * Two-link leg IK in the (y, z) plane (Python CyclistTarget3D): D = |P − hip|; D ≥ thigh + shank → straight leg
 * towards the pedal; else the knee is on the +y side, thigh direction cos α·d̂ + sin α·n̂, n̂ = (0, −d̂_z, d̂_y),
 * cos α = (a² + D² − b²)/(2aD). Knee velocity from (K − hip)·K̇ = 0 and (P − K)·(Ṗ − K̇) = 0.
 */
export function ik2(hip: Vec3, P: Vec3, Pd: Vec3, a: number, b: number): { K: Vec3; Kd: Vec3 } {
  const d = sub3(P, hip);
  const D = Math.hypot(...d);
  const dh = mul3(d, 1 / D);
  const nh: Vec3 = [0, -dh[2], dh[1]];
  const reach = D < a + b;
  let ca = Math.min(1, Math.max(-1, (a * a + D * D - b * b) / (2 * a * D)));
  const sa = reach ? Math.sqrt(1 - ca * ca) : 0;
  if (!reach) ca = 1;
  const K = add3(hip, mul3(add3(mul3(dh, ca), mul3(nh, sa)), a));
  if (!reach) return { K, Kd: mul3(sub3(Pd, mul3(dh, dt3(Pd, dh))), a / D) };
  const Kh = sub3(K, hip);
  const perp: Vec3 = [0, -Kh[2], Kh[1]];
  const PK = sub3(P, K);
  const lam = dt3(PK, Pd) / dt3(PK, perp);
  return { K, Kd: mul3(perp, lam) };
}
