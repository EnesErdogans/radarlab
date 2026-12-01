// Target assembly (docs/design/3d.md §1.5–1.7, §2.6): body → world → radar frame, primitive evaluation per chirp,
// per-frame box occlusion, stride-8 samples [x, y, z, vx, vy, vz, ampRe, ampIm] in M.
import { evalPrimitive, primitiveAmplitude, type Polarization, type PrimitiveSpec } from '../../em/primitives';
import type { MaterialLibrary } from '../../em/materials';
import { IDENTITY_AXES, fromLocal, toLocal, type Axes, type Vec3 } from '../../em/vec';
import { Attitude, type AttitudeState } from '../../geom/attitude';
import { type Mat3, type MountPose, matTVec, matVec, mountMatrix, observables } from '../../geom/frames';
import { makeTrajectory, type TrajState, type Trajectory } from '../../geom/trajectory';
import type { ClassModel, Part } from './model';
import { boxToWorld, occluded, type WorldBox } from './occlusion';
import { resolveSpec, type ResolvedSpec, type TargetSpec } from './spec';
import { pointModel, sphereModel, cornerModel, customModel } from './simple';
import { DroneModel, type DroneParams } from './drone';
import { BirdModel, type BirdParams } from './bird';
import { PedestrianModel, type PedestrianParams } from './pedestrian';
import { CyclistModel, type CyclistParams } from './cyclist';
import { CarModel, type CarParams } from './car';

export const SAMPLE_STRIDE = 8;

/** Radar-side context of the synthesis: mount, polarization (in M), carrier and material library. */
export interface RadarEnv {
  mount: MountPose;
  RWM: Mat3;
  fc: number;
  pol: Polarization;
  lib: MaterialLibrary | null;
}

export function makeEnv(mount: MountPose, fc: number, pol: Polarization, lib: MaterialLibrary | null): RadarEnv {
  return { mount, RWM: mountMatrix(mount), fc, pol, lib };
}

/** A primitive in the world frame (for occlusion, the scene3d protocol and tests). */
export interface WorldPart {
  prim: PrimitiveSpec;
  cW: Vec3;
  vW: Vec3;
  axesW: Axes;
}

export interface TruthM {
  R: number;
  theta: number;
  phi: number;
  vr: number;
  uX: number;
  uZ: number;
  groundRange: number;
  heightW: number;
}

const mulRows = (R: Mat3, ax: Axes): Axes => [matVec(R, ax[0]), matVec(R, ax[1]), matVec(R, ax[2])];
const mulRowsT = (R: Mat3, ax: Axes): Axes => [matTVec(R, ax[0]), matTVec(R, ax[1]), matTVec(R, ax[2])];

export class Target3D {
  readonly spec: ResolvedSpec;
  readonly traj: Trajectory;
  readonly att: Attitude;
  readonly model: ClassModel;
  private parts: Part[] = [];
  /** Box occlusion flags of the current frame (1 = visible), per part. */
  occ: Uint8Array;

  constructor(spec: TargetSpec, mount: MountPose) {
    const r = resolveSpec(spec);
    this.spec = r;
    this.traj = makeTrajectory(r.trajectory);
    this.att = new Attitude(r.attitude, this.traj);
    const ctx = { mount, seed: r.seed };
    const p = r.params;
    switch (r.cls) {
      case 'point':
        this.model = pointModel(p);
        break;
      case 'sphere':
        this.model = sphereModel(p);
        break;
      case 'corner': {
        const s0 = this.traj.state(0);
        this.model = cornerModel(p, ctx, s0, this.att.state(0, s0));
        break;
      }
      case 'custom':
        this.model = customModel(r.primitives, r.occluders);
        break;
      case 'drone':
        this.model = new DroneModel(p as DroneParams, ctx);
        break;
      case 'bird':
        this.model = new BirdModel(p as BirdParams, ctx);
        break;
      case 'pedestrian':
        this.model = new PedestrianModel(p as PedestrianParams, ctx, this.traj.speedProfile());
        break;
      case 'cyclist':
        if (this.traj.state(0).s === null) throw new Error('cyclist: trajectory needs a travelled distance s(t) (a ∥ v0)');
        this.model = new CyclistModel(p as CyclistParams, ctx);
        break;
      case 'car':
        this.model = new CarModel(p as CarParams);
        break;
      default:
        throw new Error(`unknown target class '${r.cls}'`);
    }
    this.occ = new Uint8Array(this.model.nParts).fill(1);
  }

  get id(): number {
    return this.spec.id;
  }
  get nParts(): number {
    return this.model.nParts;
  }

  body(t: number): { tr: TrajState; att: AttitudeState } {
    const tr = this.traj.state(t);
    return { tr, att: this.att.state(t, tr) };
  }

  /** Emit the parts at time t and transform them to the world frame. */
  world(t: number): { tr: TrajState; att: AttitudeState; parts: WorldPart[] } {
    const { tr, att } = this.body(t);
    this.parts.length = 0;
    this.model.emit(t, tr, att, this.parts);
    const R = att.R,
      w = att.omega;
    const out: WorldPart[] = new Array(this.parts.length);
    for (let i = 0; i < this.parts.length; i++) {
      const { prim, bdot } = this.parts[i];
      const c = prim.c ?? [0, 0, 0];
      const rc = matVec(R, c),
        rb = matVec(R, bdot);
      out[i] = {
        prim,
        cW: [tr.p[0] + rc[0], tr.p[1] + rc[1], tr.p[2] + rc[2]],
        vW: [tr.v[0] + w[1] * rc[2] - w[2] * rc[1] + rb[0], tr.v[1] + w[2] * rc[0] - w[0] * rc[2] + rb[1], tr.v[2] + w[0] * rc[1] - w[1] * rc[0] + rb[2]],
        axesW: mulRows(R, prim.axes ?? IDENTITY_AXES),
      };
    }
    return { tr, att, parts: out };
  }

  /** World-frame occluder boxes at time t. */
  boxes(t: number): WorldBox[] {
    const occ = this.model.occluders;
    const list = typeof occ === 'function' ? occ.call(this.model, t) : occ;
    if (!list.length) return [];
    const { tr, att } = this.body(t);
    return list.map((o) => boxToWorld(o, tr.p, att.R));
  }

  /**
   * Per-frame box occlusion at t_mid (§2.7): own occluders (G1 default) plus `extra` boxes of other
   * targets when scene occlusion is on (their indices start at `own.length`, so `host` never matches them).
   */
  updateOcclusion(tMid: number, env: RadarEnv, extra: WorldBox[] = []): void {
    const own = this.boxes(tMid);
    const boxes = extra.length ? own.concat(extra) : own;
    if (!boxes.length) {
      this.occ.fill(1);
      return;
    }
    const { parts } = this.world(tMid);
    const pR = env.mount.position;
    for (let i = 0; i < parts.length; i++) {
      const Q = this.phaseCentreW(parts[i], env);
      this.occ[i] = Q && occluded(Q, pR, boxes, parts[i].prim.host ?? null) ? 0 : 1;
    }
  }

  /** Phase centre c_W + R_WP·q of a world part (null if degenerate). */
  phaseCentreW(wp: WorldPart, env: RadarEnv): Vec3 | null {
    const pR = env.mount.position;
    const d: Vec3 = [pR[0] - wp.cW[0], pR[1] - wp.cW[1], pR[2] - wp.cW[2]];
    const n = Math.hypot(d[0], d[1], d[2]);
    if (n < 1e-12) return null;
    const s: Vec3 = [d[0] / n, d[1] / n, d[2] / n];
    const polW: Polarization = { tx: matVec(env.RWM, env.pol.tx), rx: matVec(env.RWM, env.pol.rx) };
    const r = evalPrimitive(wp.prim, toLocal(wp.axesW, s), env.fc, toLocal(wp.axesW, polW.tx), toLocal(wp.axesW, polW.rx), env.lib);
    const q = fromLocal(wp.axesW, r.q);
    return [wp.cW[0] + q[0], wp.cW[1] + q[1], wp.cW[2] + q[2]];
  }

  /**
   * Write the samples at time t (one per part, emission order) into out[off..] (stride 8, radar frame M).
   * amp = √(σ_PEC·10^(rcsScaleDb/10))·m·V·O (before the range law, Swerling and antenna gain). Returns the count.
   */
  samples(t: number, env: RadarEnv, out: Float64Array, off = 0, vis?: Uint8Array, sigma?: Float64Array): number {
    const { parts } = this.world(t);
    const RWM = env.RWM,
      pR = env.mount.position;
    const scaleDb = this.spec.rcsScaleDb;
    let o = off;
    for (let i = 0; i < parts.length; i++) {
      const wp = parts[i];
      const cM = matTVec(RWM, [wp.cW[0] - pR[0], wp.cW[1] - pR[1], wp.cW[2] - pR[2]]);
      const vM = matTVec(RWM, wp.vW);
      const axM = mulRowsT(RWM, wp.axesW);
      const R = Math.hypot(cM[0], cM[1], cM[2]);
      let ar = 0,
        ai = 0,
        pos = cM;
      if (R > 1e-9) {
        const s: Vec3 = [-cM[0] / R, -cM[1] / R, -cM[2] / R];
        const r = evalPrimitive(wp.prim, toLocal(axM, s), env.fc, toLocal(axM, env.pol.tx), toLocal(axM, env.pol.rx), env.lib);
        if (vis) vis[i] = r.visible ? 1 : 0;
        if (sigma) sigma[i] = r.sigma;
        if (this.occ[i]) {
          const a = primitiveAmplitude(r, scaleDb);
          ar = a.re;
          ai = a.im;
        }
        const q = fromLocal(axM, r.q);
        pos = [cM[0] + q[0], cM[1] + q[1], cM[2] + q[2]];
      }
      out[o] = pos[0];
      out[o + 1] = pos[1];
      out[o + 2] = pos[2];
      out[o + 3] = vM[0];
      out[o + 4] = vM[1];
      out[o + 5] = vM[2];
      out[o + 6] = ar;
      out[o + 7] = ai;
      o += SAMPLE_STRIDE;
    }
    return parts.length;
  }

  /** Truth of the target centre in the radar frame (§5.5 truthM). */
  truthM(t: number, env: RadarEnv, point: Vec3 = this.model.centre): TruthM {
    const { tr, att } = this.body(t);
    const rc = matVec(att.R, point),
      w = att.omega;
    const pW: Vec3 = [tr.p[0] + rc[0], tr.p[1] + rc[1], tr.p[2] + rc[2]];
    const vW: Vec3 = [tr.v[0] + w[1] * rc[2] - w[2] * rc[1], tr.v[1] + w[2] * rc[0] - w[0] * rc[2], tr.v[2] + w[0] * rc[1] - w[1] * rc[0]];
    const o = observables(env.mount, pW, vW, env.RWM);
    const pR = env.mount.position;
    return { R: o.R, theta: o.theta, phi: o.phi, vr: o.vr, uX: o.u[0], uZ: o.u[2], groundRange: Math.hypot(pW[0] - pR[0], pW[1] - pR[1]), heightW: pW[2] };
  }

  /**
   * Micro-Doppler extent with the 3-D line of sight (S7-F2): max |v_r| over every part reference point and the
   * model's extra points (blade tips, wing tips, feet, hands, wheel tops), sampled over one micro-motion period.
   */
  maxRadialSpeed(t: number, env: RadarEnv, nSamples = 48): number {
    const { tr, att } = this.body(t);
    const T = this.model.microPeriod(tr, att);
    const n = isFinite(T) ? nSamples : 1;
    const pR = env.mount.position;
    let mx = 0;
    for (let i = 0; i < n; i++) {
      const ti = t + (isFinite(T) ? (i * T) / n : 0);
      const { tr: s, att: a, parts } = this.world(ti);
      const pts: { p: Vec3; v: Vec3 }[] = parts.map((p) => ({ p: p.cW, v: p.vW }));
      for (const e of this.model.extraPoints?.(ti, s, a) ?? []) {
        const rc = matVec(a.R, e.b),
          rb = matVec(a.R, e.bdot),
          w = a.omega;
        pts.push({
          p: [s.p[0] + rc[0], s.p[1] + rc[1], s.p[2] + rc[2]],
          v: [s.v[0] + w[1] * rc[2] - w[2] * rc[1] + rb[0], s.v[1] + w[2] * rc[0] - w[0] * rc[2] + rb[1], s.v[2] + w[0] * rc[1] - w[1] * rc[0] + rb[2]],
        });
      }
      for (const q of pts) {
        const dx = q.p[0] - pR[0],
          dy = q.p[1] - pR[1],
          dz = q.p[2] - pR[2];
        const R = Math.hypot(dx, dy, dz);
        if (R > 0) mx = Math.max(mx, Math.abs((dx * q.v[0] + dy * q.v[1] + dz * q.v[2]) / R));
      }
    }
    return mx;
  }

  tipSpeed(t: number): number {
    if (!this.model.tipSpeed) return 0;
    const { tr, att } = this.body(t);
    return this.model.tipSpeed(tr, att);
  }

  /** §5.5 scene3d entry (world frame). */
  describe(t: number, env: RadarEnv) {
    const { tr, att, parts } = this.world(t);
    return {
      id: this.spec.id,
      class: this.spec.cls,
      pW: tr.p,
      R_WB: att.R.slice(),
      primitives: parts.map((p, i) => {
        const { kind, c: _c, axes: _a, material, host: _h, ...dims } = p.prim;
        return { kind, cW: p.cW, axesW: p.axesW, dims, material: material ?? 'pec', visible: this.occ[i] === 1 };
      }),
      truthM: this.truthM(t, env, [0, 0, 0]),
    };
  }
}

export type Scene3DTarget = ReturnType<Target3D['describe']>;

export function targetFromSpec(spec: TargetSpec, mount: MountPose): Target3D {
  return new Target3D(spec, mount);
}
