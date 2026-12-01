// Cyclist (docs/design/3d.md §2.8): rolling spoked wheels (wire spokes + tangent rim wires), crank and pedals,
// frame tubes, rider with two-link IK legs (knee towards +y, clamped when out of reach).
import type { Vec3 } from '../../em/vec';
import type { AttitudeState } from '../../geom/attitude';
import type { TrajState } from '../../geom/trajectory';
import { mulberry32 } from '../rng';
import type { ClassModel, ModelCtx, Part } from './model';
import { DEG, TWO_PI, add3, axesFromE1, axesFromE3, axpy, dt3, mul3, sub3, unit } from './util';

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
const ell = (c: Vec3, axes: [Vec3, Vec3, Vec3], a1: number, a2: number, a3: number, material: string) => ({ kind: 'ellipsoid' as const, c, axes, a1, a2, a3, material });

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
      const d = sub3(b, a),
        L = Math.hypot(...d);
      this.staticParts.push({ prim: { kind: 'cylinder', c: axpy(a, 0.5, d), axes: axesFromE1(unit(d), [1, 0, 0]), ra: p.tubeRadius, L, material: p.frameMaterial }, bdot: ZERO });
    }
    // rider upper body (static in the body frame): torso pitched forward about x, head, straight arms to the bar
    const tp = p.torsoPitchDeg * DEG;
    const ax: Vec3 = [0, Math.sin(tp), Math.cos(tp)];
    const ts = p.torsoSemiAxes;
    this.staticParts.push({ prim: ell(axpy(p.hip, ts[2], ax), axesFromE3(ax, [1, 0, 0]), ts[0], ts[1], ts[2], p.riderMaterial), bdot: ZERO });
    const hs = p.headSemiAxes;
    this.staticParts.push({ prim: ell(p.headCentre, [[1, 0, 0], [0, 1, 0], [0, 0, 1]], hs[0], hs[1], hs[2], p.riderMaterial), bdot: ZERO });
    p.shoulders.forEach((sh, i) => {
      const d = sub3(p.hands[i], sh),
        L = Math.hypot(...d);
      this.staticParts.push({ prim: ell(axpy(sh, 0.5, d), axesFromE3(unit(d), [1, 0, 0]), p.armRadius, p.armRadius, 0.5 * L, p.riderMaterial), bdot: ZERO });
    });
    this.nParts = 2 * (p.nSpokes + p.nRim) + 2 + this.staticParts.length + 4;
  }

  private speed(tr: TrajState): number {
    return Math.hypot(tr.v[0], tr.v[1], tr.v[2]);
  }

  /** Pedal positions/velocities (right = χ, left = χ + π), body frame. */
  private pedals(t: number, tr: TrajState): { pos: Vec3; vel: Vec3 }[] {
    const p = this.p;
    const fc = this.speed(tr) / (TWO_PI * p.wheelRadius * p.gearRatio);
    const w = TWO_PI * fc;
    const chi = w * t + this.chi0;
    return [
      [1, chi],
      [-1, chi + Math.PI],
    ].map(([sg, c]) => ({
      pos: add3(p.bottomBracket, [sg * p.pedalX, p.crankLength * Math.sin(c), -p.crankLength * Math.cos(c)]),
      vel: [0, p.crankLength * w * Math.cos(c), p.crankLength * w * Math.sin(c)] as Vec3,
    }));
  }

  emit(t: number, tr: TrajState, _a: AttitudeState, out: Part[]): void {
    const p = this.p;
    const rw = p.wheelRadius;
    const V = this.speed(tr);
    if (tr.s === null) throw new Error('cyclist: trajectory has no travelled distance s(t)');
    const wd = V / rw;
    const wheels: [number, number][] = [
      [p.wheelbase / 2, this.th0[0]],
      [-p.wheelbase / 2, this.th0[1]],
    ];
    for (const [yh, th0] of wheels) {
      const hub: Vec3 = [0, yh, rw];
      const th = tr.s / rw + th0;
      const r = 0.5 * (p.spokeInset + rw);
      for (let j = 0; j < p.nSpokes; j++) {
        const g = th + (TWO_PI * j) / p.nSpokes;
        const e: Vec3 = [0, Math.sin(g), Math.cos(g)];
        out.push({
          prim: { kind: 'wire', c: axpy(hub, r, e), axes: axesFromE1(e, [1, 0, 0]), L: rw - p.spokeInset, rw: p.spokeRadius, material: p.spokeMaterial },
          bdot: [0, wd * r * Math.cos(g), -wd * r * Math.sin(g)],
        });
      }
      const segL = (TWO_PI * rw) / p.nRim;
      for (let j = 0; j < p.nRim; j++) {
        const g = th + (TWO_PI * j) / p.nRim;
        const e: Vec3 = [0, Math.sin(g), Math.cos(g)];
        const tg: Vec3 = [0, Math.cos(g), -Math.sin(g)];
        out.push({ prim: { kind: 'wire', c: axpy(hub, rw, e), axes: axesFromE1(tg, [1, 0, 0]), L: segL, rw: p.rimWireRadius, material: p.rimMaterial }, bdot: mul3(tg, wd * rw) });
      }
    }
    const ped = this.pedals(t, tr);
    for (const q of ped) out.push({ prim: { kind: 'ellipsoid', c: q.pos, a1: p.pedalRadius, a2: p.pedalRadius, a3: p.pedalRadius, material: p.pedalMaterial }, bdot: q.vel });
    for (const s of this.staticParts) out.push(s);
    const a = p.thigh,
      b = p.shank;
    for (let i = 0; i < 2; i++) {
      const sg = i === 0 ? 1 : -1;
      const hip: Vec3 = [sg * p.pedalX, p.hip[1], p.hip[2]];
      const { K, Kd } = ik2(hip, ped[i].pos, ped[i].vel, a, b);
      const thighD = sub3(K, hip),
        shankD = sub3(ped[i].pos, K);
      out.push({ prim: ell(axpy(hip, 0.5, thighD), axesFromE3(unit(thighD), [1, 0, 0]), p.thighRadius, p.thighRadius, 0.5 * Math.hypot(...thighD), p.riderMaterial), bdot: mul3(Kd, 0.5) });
      out.push({ prim: ell(axpy(K, 0.5, shankD), axesFromE3(unit(shankD), [1, 0, 0]), p.shankRadius, p.shankRadius, 0.5 * Math.hypot(...shankD), p.riderMaterial), bdot: mul3(add3(Kd, ped[i].vel), 0.5) });
    }
  }

  extraPoints(t: number, tr: TrajState): { b: Vec3; bdot: Vec3 }[] {
    // wheel tops move at +V relative to the body (2V absolute)
    const rw = this.p.wheelRadius,
      V = this.speed(tr);
    const pts = [this.p.wheelbase / 2, -this.p.wheelbase / 2].map((y) => ({ b: [0, y, 2 * rw] as Vec3, bdot: [0, V, 0] as Vec3 }));
    return pts.concat(this.pedals(t, tr).map((q) => ({ b: q.pos, bdot: q.vel })));
  }

  microPeriod(tr: TrajState): number {
    const V = this.speed(tr);
    return V > 0.05 ? (TWO_PI * this.p.wheelRadius * this.p.gearRatio) / V : Infinity;
  }
}

/**
 * Two-link IK: knee K for hip → foot P with thigh a and shank b, bending towards +y; analytic K̇ for a moving
 * foot (hip fixed in the body). Out of reach: straight leg towards the foot.
 */
export function ik2(hip: Vec3, P: Vec3, Pd: Vec3, a: number, b: number): { K: Vec3; Kd: Vec3 } {
  const D = sub3(P, hip);
  const d = Math.hypot(...D);
  const u = mul3(D, 1 / d);
  const ud = mul3(sub3(Pd, mul3(u, dt3(u, Pd))), 1 / d);
  if (d >= a + b) return { K: axpy(hip, a, u), Kd: mul3(ud, a) };
  const dd = dt3(u, Pd);
  const al = (a * a - b * b + d * d) / (2 * d);
  const ald = 0.5 * dd * (1 - (a * a - b * b) / (d * d));
  const h = Math.sqrt(Math.max(0, a * a - al * al));
  const hd = h > 0 ? (-al * ald) / h : 0;
  const y: Vec3 = [0, 1, 0];
  const yu = dt3(y, u);
  const g = sub3(y, mul3(u, yu));
  const gn = Math.hypot(...g);
  const n = mul3(g, 1 / gn);
  const gd = mul3(add3(mul3(u, dt3(y, ud)), mul3(ud, yu)), -1);
  const nd = mul3(sub3(gd, mul3(n, dt3(n, gd))), 1 / gn);
  const K = add3(axpy(hip, al, u), mul3(n, h));
  const Kd = add3(add3(mul3(u, ald), mul3(ud, al)), add3(mul3(n, hd), mul3(nd, h)));
  return { K, Kd };
}
