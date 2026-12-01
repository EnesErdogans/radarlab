// Pedestrian (docs/design/3d.md §2.8; Boulic 1990 / Chen 2011): RV-dependent joint curves from
// shared/gait_boulic.json (8-harmonic Fourier series, linear in RV between breakpoints, clamped), pelvis motion,
// two-link legs and arms, ellipsoid segments of skin, rigid foot (pitch γ = θh − θk + θa), torso box occluder.
// Chain conventions follow python/scripts/fit_boulic.py: pelvis P = (lat, fwd, hipHeight·H + vert) (channels in
// units of H_T = 0.53·H), R_pel = rotZXY(pelvisRot, pelvisTilt, pelvisList), hips (0, fwd, hipHeight·H + vert) +
// R_pel·(±hipWidth/2·H, 0, 0); the lateral sway moves the upper body only.
import type { Axes, Vec3 } from '../../em/vec';
import type { AttitudeState } from '../../geom/attitude';
import { DEG, matVec, omegaFromEulerRates, rotZXY, type Mat3 } from '../../geom/frames';
import type { TrajState } from '../../geom/trajectory';
import { sharedJson } from '../../shared';
import { mulberry32 } from '../rng';
import type { ClassModel, ModelCtx, Part } from './model';
import { add3, axpy, crs, mul3, rxAxes } from './util';
import { fromLocal } from '../../em/vec';

export interface PedestrianParams {
  height: number;
  phase0: number | null;
  material: string;
  vStand: number;
  headSemiAxes: Vec3;
  torsoSemiAxes: Vec3;
  upperArmRadius: number;
  forearmRadius: number;
  thighRadius: number;
  shankRadius: number;
  footSemiAxes: Vec3;
  footOffset: Vec3;
  heelOffset: Vec3;
  ballOffset: Vec3;
  torsoBoxHalf: Vec3;
}

type Coef = { a0: number; a: number[]; b: number[] };
interface GaitFile {
  rvBreakpoints: number[];
  segments: Record<string, number | string>;
  channels: Record<string, Coef[]>;
}

export class Gait {
  constructor(readonly g: GaitFile) {}
  /** (a0, a, b) linearly interpolated in RV (clamped), as the Python reference. */
  private coef(name: string, rv: number): Coef | null {
    const tab = this.g.channels[name];
    if (!tab) return null;
    const bp = this.g.rvBreakpoints;
    const r = Math.min(Math.max(rv, bp[0]), bp[bp.length - 1]);
    let i = 0;
    while (i < bp.length - 2 && r >= bp[i + 1]) i++;
    const w = (r - bp[i]) / (bp[i + 1] - bp[i]);
    const A = tab[i],
      B = tab[i + 1];
    return { a0: (1 - w) * A.a0 + w * B.a0, a: A.a.map((x, n) => (1 - w) * x + w * B.a[n]), b: A.b.map((x, n) => (1 - w) * x + w * B.b[n]) };
  }
  /** Channel value and d/dϕ at phase ϕ (cycles) and RV. Raw units (deg, or H_T for pelvis translations). */
  eval(name: string, phase: number, rv: number): [number, number] {
    const c = this.coef(name, rv);
    if (!c) return [0, 0];
    let v = c.a0,
      d = 0;
    for (let n = 1; n <= c.a.length; n++) {
      const arg = 2 * Math.PI * n * phase;
      const cs = Math.cos(arg),
        sn = Math.sin(arg);
      v += c.a[n - 1] * cs + c.b[n - 1] * sn;
      d += 2 * Math.PI * n * (-c.a[n - 1] * sn + c.b[n - 1] * cs);
    }
    return [v, d];
  }
  seg(name: string): number {
    return this.g.segments[name] as number;
  }
}

let gaitCache: Gait | null = null;
export function gait(): Gait {
  if (!gaitCache) {
    const j = sharedJson<GaitFile>('gait_boulic.json');
    if (!j) throw new Error('shared/gait_boulic.json is missing');
    gaitCache = new Gait(j);
  }
  return gaitCache;
}

/** Sagittal direction (0, sin a, −cos a) and its time derivative for rate ȧ. */
const sag = (a: number, ad: number): [Vec3, Vec3] => [
  [0, Math.sin(a), -Math.cos(a)],
  [0, Math.cos(a) * ad, Math.sin(a) * ad],
];

type PV = [Vec3, Vec3];
export interface Skeleton {
  rv: number;
  Rp: Mat3;
  wp: Vec3;
  Pu: Vec3;
  Pud: Vec3;
  legs: { hip: PV; knee: PV; ankle: PV; thigh: [number, number]; shankA: [number, number]; foot: [number, number] }[];
  arms: { shoulder: PV; elbow: PV; upper: [number, number]; fore: [number, number] }[];
}

/**
 * Port of the Python PedestrianTarget3D. Emission order: torso (host of the torso box), head, R upper arm,
 * R forearm, L upper arm, L forearm, R thigh, R shank, R foot, L thigh, L shank, L foot.
 */
export class PedestrianModel implements ClassModel {
  readonly nParts = 12;
  readonly centre: Vec3;
  readonly phi0: number;
  readonly H: number;
  readonly HT: number;
  readonly gait = gait();
  private profile: [number, number, number][];
  constructor(
    readonly p: PedestrianParams,
    ctx: ModelCtx,
    profile: [number, number, number][] | null,
  ) {
    const u0 = mulberry32(ctx.seed)(); // draw ϕ0 = u0 (always drawn)
    this.phi0 = p.phase0 ?? u0;
    this.H = p.height;
    this.HT = 0.53 * this.H;
    if (!profile) throw new Error('pedestrian: the trajectory needs piecewise-constant horizontal speed (cv/ct/waypoints)');
    this.profile = profile;
    this.centre = [0, 0, (this.gait.seg('hipHeight') + 0.144) * this.H];
  }

  occluders(t: number) {
    const sk = this.skeleton(t);
    const o = matVec(sk.Rp, [0, 0, 0.144 * this.H]);
    const R = sk.Rp;
    return [{ c: add3(sk.Pu, o), axes: [[R[0], R[3], R[6]], [R[1], R[4], R[7]], [R[2], R[5], R[8]]] as Axes, half: mul3(this.p.torsoBoxHalf, this.H / 1.8) }];
  }

  /** (ϕ, dϕ/dt, RV used for the tables) at time t over the piecewise-constant speed profile. */
  gaitState(t: number): { phi: number; rate: number; rv: number } {
    let phi = this.phi0,
      rate = 0,
      rv = 0.5;
    const clip = (x: number, a: number, b: number) => Math.min(Math.max(x, a), b);
    for (const [t0, t1, V] of this.profile) {
      if (V < this.p.vStand) continue;
      const r = V / this.HT;
      const k = 1 / (1.346 / Math.sqrt(r));
      phi += k * (clip(t, t0, t1) - clip(0, t0, t1));
      if (t >= t0 && t < t1) {
        rate = k;
        rv = r;
      }
    }
    return { phi, rate, rv };
  }

  skeleton(t: number): Skeleton {
    const H = this.H,
      HT = this.HT,
      g = this.gait,
      S = (n: string) => g.seg(n) * H;
    const { phi, rate, rv } = this.gaitState(t);
    const ch = (n: string, ph: number, deg = true): [number, number] => {
      const [v, d] = g.eval(n, ph, rv);
      return deg ? [v * DEG, d * rate * DEG] : [v, d * rate];
    };
    const [fwd, fwdd] = ch('pelvisFwd', phi, false),
      [vert, vertd] = ch('pelvisVert', phi, false),
      [lat, latd] = ch('pelvisLat', phi, false);
    const [rot, rotd] = ch('pelvisRot', phi),
      [tilt, tiltd] = ch('pelvisTilt', phi),
      [lst, lstd] = ch('pelvisList', phi);
    const Pl: Vec3 = [0, fwd * HT, S('hipHeight') + vert * HT],
      Pld: Vec3 = [0, fwdd * HT, vertd * HT];
    const Pu: Vec3 = [lat * HT, Pl[1], Pl[2]],
      Pud: Vec3 = [latd * HT, Pld[1], Pld[2]];
    const Rp = rotZXY(rot, tilt, lst);
    const wp = omegaFromEulerRates(rot, tilt, rotd, tiltd, lstd);
    const rigid = (P: Vec3, Pd: Vec3, off: Vec3): PV => {
      const o = matVec(Rp, off);
      return [add3(P, o), add3(Pd, crs(wp, o))];
    };
    const legs: Skeleton['legs'] = [],
      arms: Skeleton['arms'] = [];
    for (const [sx, phl, pha] of [
      [1, phi, phi + 0.5],
      [-1, phi + 0.5, phi],
    ] as [number, number, number][]) {
      const hip = rigid(Pl, Pld, [(sx * S('hipWidth')) / 2, 0, 0]);
      const [th, thd] = ch('hipFlex', phl),
        [tk, tkd] = ch('kneeFlex', phl),
        [ta, tad] = ch('ankleFlex', phl);
      const lt = S('thigh'),
        ls = S('shank');
      const [d1, d1d] = sag(th, thd);
      const knee: PV = [axpy(hip[0], lt, d1), axpy(hip[1], lt, d1d)];
      const as = th - tk,
        asd = thd - tkd;
      const [d2, d2d] = sag(as, asd);
      const ankle: PV = [axpy(knee[0], ls, d2), axpy(knee[1], ls, d2d)];
      legs.push({ hip, knee, ankle, thigh: [th, thd], shankA: [as, asd], foot: [as + ta, asd + tad] });
      const shoulder = rigid(Pu, Pud, [(sx * S('shoulderWidth')) / 2, 0, S('shoulderHeight') - S('hipHeight')]);
      const [ts, tsd] = ch('shoulderFlex', pha),
        [te, ted] = ch('elbowFlex', pha);
      const lu = S('upperArm');
      const [u1, u1d] = sag(ts, tsd);
      arms.push({ shoulder, elbow: [axpy(shoulder[0], lu, u1), axpy(shoulder[1], lu, u1d)], upper: [ts, tsd], fore: [ts + te, tsd + ted] });
    }
    return { rv, Rp, wp, Pu, Pud, legs, arms };
  }

  /** Body-frame (pos, vel) of a foot-fixed point (offset given for H = 1.8 m). */
  footPoint(leg: Skeleton['legs'][number], offH18: Vec3): PV {
    const [gm, gmd] = leg.foot;
    const ro = fromLocal(rxAxes(gm), mul3(offH18, this.H / 1.8));
    return [add3(leg.ankle[0], ro), add3(leg.ankle[1], crs([gmd, 0, 0], ro))];
  }

  emit(t: number, _tr: TrajState, _a: AttitudeState, out: Part[]): void {
    const p = this.p,
      H = this.H,
      s = H / 1.8,
      m = p.material,
      g = this.gait;
    const sk = this.skeleton(t);
    const Rp = sk.Rp;
    const RpAxes: Axes = [
      [Rp[0], Rp[3], Rp[6]],
      [Rp[1], Rp[4], Rp[7]],
      [Rp[2], Rp[5], Rp[8]],
    ];
    const ell = (c: Vec3, v: Vec3, axes: Axes, a1: number, a2: number, a3: number, host?: number) =>
      out.push({ prim: { kind: 'ellipsoid', c, axes, a1, a2, a3, material: m, ...(host !== undefined ? { host } : {}) }, bdot: v });
    for (const [off, semi, host] of [
      [0.144, p.torsoSemiAxes, 0],
      [g.seg('headCentre') - g.seg('hipHeight'), p.headSemiAxes, undefined],
    ] as [number, Vec3, number | undefined][]) {
      const o = matVec(Rp, [0, 0, off * H]);
      ell(add3(sk.Pu, o), add3(sk.Pud, crs(sk.wp, o)), RpAxes, semi[0] * s, semi[1] * s, semi[2] * s, host);
    }
    const limb = (start: PV, ang: [number, number], L: number, r: number) => {
      const [dd, ddd] = sag(ang[0], ang[1]);
      ell(axpy(start[0], 0.5 * L, dd), axpy(start[1], 0.5 * L, ddd), rxAxes(ang[0]), r * s, r * s, L / 2);
    };
    for (const a of sk.arms) {
      limb(a.shoulder, a.upper, g.seg('upperArm') * H, p.upperArmRadius);
      limb(a.elbow, a.fore, g.seg('forearmHand') * H, p.forearmRadius);
    }
    for (const l of sk.legs) {
      limb(l.hip, l.thigh, g.seg('thigh') * H, p.thighRadius);
      limb(l.knee, l.shankA, g.seg('shank') * H, p.shankRadius);
      const [c, v] = this.footPoint(l, p.footOffset);
      const fs = p.footSemiAxes;
      ell(c, v, rxAxes(l.foot[0]), fs[0] * s, fs[1] * s, fs[2] * s);
    }
  }

  extraPoints(t: number): { b: Vec3; bdot: Vec3 }[] {
    const sk = this.skeleton(t);
    const feet = sk.legs.flatMap((l) => [this.p.heelOffset, this.p.ballOffset].map((o) => this.footPoint(l, o)));
    const hands = sk.arms.map((a) => {
      const [d, dd] = sag(a.fore[0], a.fore[1]);
      const L = this.gait.seg('forearmHand') * this.H;
      return [axpy(a.elbow[0], L, d), axpy(a.elbow[1], L, dd)] as PV;
    });
    return [...feet, ...hands].map(([b, bdot]) => ({ b, bdot }));
  }

  microPeriod(_tr: TrajState): number {
    const { rate } = this.gaitState(0);
    return rate > 0 ? 1 / rate : Infinity;
  }
}
