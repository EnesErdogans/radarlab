// Bird (docs/design/3d.md §2.8): two-segment wings with flap ψ1, elbow ψ2, sweep ξ, twist ζ and a flap/glide schedule.
import type { Vec3 } from '../../em/vec';
import type { AttitudeState } from '../../geom/attitude';
import type { TrajState } from '../../geom/trajectory';
import { mulberry32 } from '../rng';
import type { ClassModel, ModelCtx, Part } from './model';
import { DEG, TWO_PI, add3, axpy, crs, dt3, mul3, rodrigues, sub3, unit, axesFromE1 } from './util';

export interface BirdParams {
  mass: number;
  flapFreqHz: number | null; // explicit flap frequency (overrides the mass law)
  tau0: number | null; // explicit flap-time offset (overrides the draw)
  nFlap: number;
  glideSeconds: number;
  psi10Deg: number;
  A1Deg: number;
  A2Deg: number;
  phi2Deg: number;
  AxiDeg: number;
  phixiDeg: number;
  AzetaDeg: number;
  phizetaDeg: number;
  shoulder: Vec3; // (|x|, y, z); x gets the side sign
  L1: number;
  L2: number;
  chord: number;
  upperRadius: number;
  bodySemiAxes: Vec3;
  bodyMaterial: string;
  wingMaterial: string;
}

const ZERO: Vec3 = [0, 0, 0];

export class BirdModel implements ClassModel {
  readonly occluders = [];
  readonly nParts = 5;
  readonly centre: Vec3 = [0, 0, 0];
  readonly f: number;
  readonly tau0: number;
  constructor(
    readonly p: BirdParams,
    ctx: ModelCtx,
  ) {
    this.f = p.flapFreqHz ?? 6.0 * Math.pow(p.mass / 0.35, -1 / 3);
    const rng = mulberry32(ctx.seed);
    const u0 = rng(); // draw τ0 = u0/f (always drawn)
    this.tau0 = p.tau0 ?? u0 / this.f;
  }

  /** Flap time τ(t) and dτ/dt (1 while flapping, 0 while gliding). */
  flapTime(t: number): [number, number] {
    const p = this.p,
      tp = t + this.tau0;
    if (!(p.glideSeconds > 0)) return [tp, 1];
    const Tf = p.nFlap / this.f,
      P = Tf + p.glideSeconds;
    const k = Math.floor(tp / P),
      r = tp - k * P;
    return r < Tf ? [k * Tf + r, 1] : [k * Tf + Tf, 0];
  }

  /** Wing angles and their time derivatives. */
  angles(t: number) {
    const p = this.p;
    const [tau, dtau] = this.flapTime(t);
    const w = TWO_PI * this.f;
    const Phi = w * tau,
      dPhi = w * dtau;
    const A1 = p.A1Deg * DEG,
      A2 = p.A2Deg * DEG,
      Ax = p.AxiDeg * DEG,
      Az = p.AzetaDeg * DEG;
    const ph2 = p.phi2Deg * DEG,
      phx = p.phixiDeg * DEG,
      phz = p.phizetaDeg * DEG;
    return {
      psi1: p.psi10Deg * DEG + A1 * Math.sin(Phi),
      dpsi1: A1 * Math.cos(Phi) * dPhi,
      psi2: A2 * Math.sin(Phi + ph2),
      dpsi2: A2 * Math.cos(Phi + ph2) * dPhi,
      xi: Ax * Math.sin(Phi + phx),
      dxi: Ax * Math.cos(Phi + phx) * dPhi,
      zeta: Az * Math.sin(Phi + phz),
    };
  }

  /** d = (σ·cosψ·cosξ, cosψ·sinξ, sinψ) and ḋ = ∂d/∂ψ·ψ̇ + ∂d/∂ξ·ξ̇. */
  private static dir(sg: number, psi: number, xi: number, dpsi: number, dxi: number): [Vec3, Vec3] {
    const cp = Math.cos(psi),
      sp = Math.sin(psi),
      cx = Math.cos(xi),
      sx = Math.sin(xi);
    return [
      [sg * cp * cx, cp * sx, sp],
      [sg * (-sp * cx * dpsi - cp * sx * dxi), -sp * sx * dpsi + cp * cx * dxi, cp * dpsi],
    ];
  }

  private wing(t: number, sg: number) {
    const p = this.p,
      a = this.angles(t);
    const S: Vec3 = [sg * p.shoulder[0], p.shoulder[1], p.shoulder[2]];
    const [d1, dd1] = BirdModel.dir(sg, a.psi1, a.xi, a.dpsi1, a.dxi);
    const [d2, dd2] = BirdModel.dir(sg, a.psi1 + a.psi2, a.xi, a.dpsi1 + a.dpsi2, a.dxi);
    const E = axpy(S, p.L1, d1);
    return { S, d1, dd1, d2, dd2, E, zeta: a.zeta };
  }

  emit(t: number, _tr: TrajState, _a: AttitudeState, out: Part[]): void {
    const p = this.p;
    out.push({ prim: { kind: 'ellipsoid', c: [0, 0, 0], a1: p.bodySemiAxes[0], a2: p.bodySemiAxes[1], a3: p.bodySemiAxes[2], material: p.bodyMaterial }, bdot: ZERO });
    for (const sg of [1, -1]) {
      const w = this.wing(t, sg);
      out.push({
        prim: { kind: 'cylinder', c: axpy(w.S, p.L1 / 2, w.d1), axes: axesFromE1(w.d1), ra: p.upperRadius, L: p.L1, material: p.bodyMaterial },
        bdot: mul3(w.dd1, p.L1 / 2),
      });
      const e2r = rodrigues([0, 1, 0], w.d2, w.zeta);
      const e2 = unit(sub3(e2r, mul3(w.d2, dt3(w.d2, e2r))));
      out.push({
        prim: { kind: 'plate', c: axpy(w.E, p.L2 / 2, w.d2), axes: [w.d2, e2, crs(w.d2, e2)], a: p.L2, b: p.chord, twoSided: true, material: p.wingMaterial },
        bdot: add3(mul3(w.dd1, p.L1), mul3(w.dd2, p.L2 / 2)),
      });
    }
  }

  extraPoints(t: number): { b: Vec3; bdot: Vec3 }[] {
    const p = this.p;
    return [1, -1].map((sg) => {
      const w = this.wing(t, sg);
      return { b: axpy(w.E, p.L2, w.d2), bdot: add3(mul3(w.dd1, p.L1), mul3(w.dd2, p.L2)) };
    });
  }

  microPeriod(): number {
    return 1 / this.f;
  }
}
