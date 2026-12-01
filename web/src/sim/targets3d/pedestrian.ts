// Pedestrian (docs/design/3d.md §2.8; Boulic 1990 / Chen 2011): RV-dependent joint curves from
// shared/gait_boulic.json (8-harmonic Fourier series, linear in RV between breakpoints, clamped), pelvis motion,
// two-link legs and arms, ellipsoid segments of skin, rigid foot (pitch γ = θh − θk + θa), torso box occluder.
// Chain conventions follow python/scripts/fit_boulic.py: pelvis P = (lat, fwd, hipHeight·H + vert) (channels in
// units of H_T = 0.53·H), R_pel = rotZXY(pelvisRot, pelvisTilt, pelvisList), hips (0, fwd, hipHeight·H + vert) +
// R_pel·(±hipWidth/2·H, 0, 0); the lateral sway moves the upper body only.
import type { Axes, Vec3 } from '../../em/vec';
import type { AttitudeState } from '../../geom/attitude';
import { DEG, matVec, rotZXY, type Mat3 } from '../../geom/frames';
import type { TrajState } from '../../geom/trajectory';
import { sharedJson } from '../../shared';
import { mulberry32 } from '../rng';
import type { ClassModel, ModelCtx, Part } from './model';
import { TWO_PI, add3, axesFromE3, axpy, mul3, sub3 } from './util';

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
  /** Channel value and d/dϕ at phase ϕ (cycles) and RV (linear between breakpoints, clamped). Raw units. */
  eval(name: string, phase: number, rv: number): [number, number] {
    const tab = this.g.channels[name];
    if (!tab) return [0, 0];
    const rvs = this.g.rvBreakpoints;
    const x = Math.min(Math.max(rv, rvs[0]), rvs[rvs.length - 1]);
    let i = 0;
    while (i < rvs.length - 2 && x > rvs[i + 1]) i++;
    const w = (x - rvs[i]) / (rvs[i + 1] - rvs[i]);
    const one = (c: Coef): [number, number] => {
      let v = c.a0,
        d = 0;
      for (let n = 1; n <= c.a.length; n++) {
        const cs = Math.cos(TWO_PI * n * phase),
          sn = Math.sin(TWO_PI * n * phase);
        v += c.a[n - 1] * cs + c.b[n - 1] * sn;
        d += TWO_PI * n * (-c.a[n - 1] * sn + c.b[n - 1] * cs);
      }
      return [v, d];
    };
    const [v0, d0] = one(tab[i]),
      [v1, d1] = one(tab[i + 1]);
    return [v0 + w * (v1 - v0), d0 + w * (d1 - d0)];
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

/** d/dt of rotZXY(ψ, θ, φ) by central difference of the analytic angle rates (exact to O(ε²) in ε, ε = 1e-6 rad). */
function rotAndRate(psi: number, th: number, ph: number, dpsi: number, dth: number, dph: number): [Mat3, Mat3] {
  const e = 1e-6;
  const R = rotZXY(psi, th, ph);
  const Rp = rotZXY(psi + e * dpsi, th + e * dth, ph + e * dph),
    Rm = rotZXY(psi - e * dpsi, th - e * dth, ph - e * dph);
  return [R, R.map((_, i) => (Rp[i] - Rm[i]) / (2 * e))];
}

export interface Skeleton {
  rv: number;
  pelvis: Vec3;
  pelvisD: Vec3;
  upper: Vec3; // upper-body reference (lateral sway applied)
  upperD: Vec3;
  legs: { hip: Vec3; hipD: Vec3; knee: Vec3; kneeD: Vec3; ankle: Vec3; ankleD: Vec3; gamma: number; dgamma: number }[];
  arms: { sh: Vec3; shD: Vec3; el: Vec3; elD: Vec3; hand: Vec3; handD: Vec3 }[];
}

export class PedestrianModel implements ClassModel {
  readonly occluders;
  readonly nParts = 13;
  readonly centre: Vec3;
  readonly phi0: number;
  readonly gait = gait();
  constructor(
    readonly p: PedestrianParams,
    ctx: ModelCtx,
  ) {
    const H = p.height;
    const u0 = mulberry32(ctx.seed)(); // draw ϕ0 = u0 (always drawn)
    this.phi0 = p.phase0 ?? u0;
    this.centre = [0, 0, 0.5 * (this.gait.seg('hipHeight') + this.gait.seg('shoulderHeight')) * H];
    this.occluders = [{ c: this.centre, half: mul3(p.torsoBoxHalf, H / 1.8) }];
  }

  /** RV, T_c and gait phase ϕ(t) = ϕ0 + t/T_c (piecewise-constant speed). */
  phase(t: number, tr: TrajState): { rv: number; Tc: number; phi: number; dphi: number } {
    const V = Math.hypot(tr.v[0], tr.v[1]);
    if (V < this.p.vStand) return { rv: 0, Tc: Infinity, phi: this.phi0, dphi: 0 };
    const rv = V / (this.gait.seg('HT') * this.p.height);
    const Tc = 1.346 / Math.sqrt(rv);
    return { rv, Tc, phi: this.phi0 + t / Tc, dphi: 1 / Tc };
  }

  skeleton(t: number, tr: TrajState): Skeleton {
    const H = this.p.height,
      g = this.gait,
      S = (n: string) => g.seg(n) * H;
    const HT = g.seg('HT') * H;
    const { rv, phi, dphi } = this.phase(t, tr);
    const ang = (n: string, ph: number): [number, number] => {
      const [v, d] = g.eval(n, ph, rv);
      return [v * DEG, d * dphi * DEG];
    };
    const tr3 = (n: string): [number, number] => {
      const [v, d] = g.eval(n, phi, rv);
      return [v * HT, d * dphi * HT];
    };
    const [vert, vertD] = tr3('pelvisVert'),
      [lat, latD] = tr3('pelvisLat'),
      [fwd, fwdD] = tr3('pelvisFwd');
    const [rot, rotD] = ang('pelvisRot', phi),
      [tilt, tiltD] = ang('pelvisTilt', phi),
      [list, listD] = ang('pelvisList', phi);
    const [Rp, Rpd] = rotAndRate(rot, tilt, list, rotD, tiltD, listD);
    const hipC: Vec3 = [0, fwd, S('hipHeight') + vert],
      hipCD: Vec3 = [0, fwdD, vertD];
    const upper: Vec3 = [lat, fwd, vert],
      upperD: Vec3 = [latD, fwdD, vertD];
    const legs: Skeleton['legs'] = [],
      arms: Skeleton['arms'] = [];
    for (const [sg, lp, ap] of [
      [1, phi, phi + 0.5],
      [-1, phi + 0.5, phi],
    ] as [number, number, number][]) {
      const off: Vec3 = [(sg * S('hipWidth')) / 2, 0, 0];
      const hip = add3(hipC, matVec(Rp, off)),
        hipD = add3(hipCD, matVec(Rpd, off));
      const [th, thd] = ang('hipFlex', lp),
        [tk, tkd] = ang('kneeFlex', lp),
        [ta, tad] = ang('ankleFlex', lp);
      const [d1, d1d] = sag(th, thd),
        [d2, d2d] = sag(th - tk, thd - tkd);
      const knee = axpy(hip, S('thigh'), d1),
        kneeD = axpy(hipD, S('thigh'), d1d);
      const ankle = axpy(knee, S('shank'), d2),
        ankleD = axpy(kneeD, S('shank'), d2d);
      legs.push({ hip, hipD, knee, kneeD, ankle, ankleD, gamma: th - tk + ta, dgamma: thd - tkd + tad });
      const so: Vec3 = [(sg * S('shoulderWidth')) / 2, 0, S('shoulderHeight')];
      const sh = add3(upper, matVec(Rp, so)),
        shD = add3(upperD, matVec(Rpd, so));
      const [ts, tsd] = ang('shoulderFlex', ap),
        [te, ted] = ang('elbowFlex', ap);
      const [u1, u1d] = sag(ts, tsd),
        [u2, u2d] = sag(ts + te, tsd + ted);
      const el = axpy(sh, S('upperArm'), u1),
        elD = axpy(shD, S('upperArm'), u1d);
      const hand = axpy(el, S('forearmHand'), u2),
        handD = axpy(elD, S('forearmHand'), u2d);
      arms.push({ sh, shD, el, elD, hand, handD });
    }
    return { rv, pelvis: hipC, pelvisD: hipCD, upper, upperD, legs, arms };
  }

  /** Foot frame Rx(γ) (+γ = toe up) applied to a sagittal offset, and its time derivative. */
  static footPoint(ankle: Vec3, ankleD: Vec3, gamma: number, dgamma: number, off: Vec3): [Vec3, Vec3] {
    const c = Math.cos(gamma),
      s = Math.sin(gamma);
    const o: Vec3 = [off[0], c * off[1] - s * off[2], s * off[1] + c * off[2]];
    const od: Vec3 = [0, (-s * off[1] - c * off[2]) * dgamma, (c * off[1] - s * off[2]) * dgamma];
    return [add3(ankle, o), add3(ankleD, od)];
  }

  emit(t: number, tr: TrajState, _a: AttitudeState, out: Part[]): void {
    const p = this.p,
      H = p.height,
      k = H / 1.8,
      m = p.material,
      g = this.gait;
    const sk = this.skeleton(t, tr);
    const ell = (c: Vec3, cd: Vec3, ax: Axes, sa: Vec3, host: number | null = null) =>
      out.push({ prim: { kind: 'ellipsoid', c, axes: ax, a1: sa[0] * k, a2: sa[1] * k, a3: sa[2] * k, material: m, host }, bdot: cd });
    const seg = (a: Vec3, ad: Vec3, b: Vec3, bd: Vec3, r: number) => {
      const d = sub3(b, a),
        L = Math.hypot(...d);
      out.push({
        prim: { kind: 'ellipsoid', c: axpy(a, 0.5, d), axes: axesFromE3(mul3(d, 1 / L), [1, 0, 0]), a1: r * k, a2: r * k, a3: 0.5 * L, material: m },
        bdot: mul3(add3(ad, bd), 0.5),
      });
    };
    const I: Axes = [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ];
    ell(add3(sk.upper, [0, 0, g.seg('headCentre') * H]), sk.upperD, I, p.headSemiAxes);
    ell(add3(sk.upper, this.centre), sk.upperD, I, p.torsoSemiAxes, 0);
    for (const a of sk.arms) {
      seg(a.sh, a.shD, a.el, a.elD, p.upperArmRadius);
      seg(a.el, a.elD, a.hand, a.handD, p.forearmRadius);
    }
    for (const l of sk.legs) {
      seg(l.hip, l.hipD, l.knee, l.kneeD, p.thighRadius);
      seg(l.knee, l.kneeD, l.ankle, l.ankleD, p.shankRadius);
      const [fc, fd] = PedestrianModel.footPoint(l.ankle, l.ankleD, l.gamma, l.dgamma, mul3(p.footOffset, k));
      const c = Math.cos(l.gamma),
        s = Math.sin(l.gamma);
      ell(fc, fd, [[1, 0, 0], [0, c, s], [0, -s, c]], p.footSemiAxes);
    }
  }

  extraPoints(t: number, tr: TrajState): { b: Vec3; bdot: Vec3 }[] {
    const sk = this.skeleton(t, tr);
    const k = this.p.height / 1.8;
    const feet = sk.legs.flatMap((l) =>
      [this.p.heelOffset, this.p.ballOffset].map((o) => {
        const [b, bdot] = PedestrianModel.footPoint(l.ankle, l.ankleD, l.gamma, l.dgamma, mul3(o, k));
        return { b, bdot };
      }),
    );
    return [...feet, ...sk.arms.map((a) => ({ b: a.hand, bdot: a.handD }))];
  }

  microPeriod(tr: TrajState): number {
    return this.phase(0, tr).Tc;
  }
}
