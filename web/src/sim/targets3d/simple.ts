// Simple classes (§2.8): point = iso, sphere = ellipsoid with equal axes, corner = trihedral (aimAtRadar),
// custom = user primitives (static in the body frame).
import type { PrimitiveSpec } from '../../em/primitives';
import type { Axes, Vec3 } from '../../em/vec';
import { matTVec } from '../../geom/frames';
import type { ClassModel, ModelCtx, Part } from './model';
import type { OccluderSpec } from './occlusion';
import type { TrajState } from '../../geom/trajectory';
import type { AttitudeState } from '../../geom/attitude';
import { crs, unit } from './util';

const ZERO: Vec3 = [0, 0, 0];

class StaticModel implements ClassModel {
  readonly nParts: number;
  readonly centre: Vec3 = [0, 0, 0];
  constructor(
    private prims: PrimitiveSpec[],
    readonly occluders: OccluderSpec[] = [],
  ) {
    this.nParts = prims.length;
  }
  emit(_t: number, _tr: TrajState, _a: AttitudeState, out: Part[]): void {
    for (const p of this.prims) out.push({ prim: p, bdot: ZERO });
  }
  microPeriod(): number {
    return Infinity;
  }
}

export function pointModel(params: Record<string, any>): ClassModel {
  return new StaticModel([{ kind: 'iso', c: [0, 0, 0], rcs: params.rcs ?? 1 }]);
}

export function sphereModel(params: Record<string, any>): ClassModel {
  const r = params.radius ?? 0.1;
  return new StaticModel([{ kind: 'sphere', c: [0, 0, 0], r, material: params.material ?? 'pec' }]);
}

/** Corner reflector: trihedral whose symmetry axis ê3 points at the radar at t = 0 (body frame), then fixed. */
export function cornerModel(params: Record<string, any>, ctx: ModelCtx, tr0: TrajState, att0: AttitudeState): ClassModel {
  let axes: Axes = [
    [1, 0, 0],
    [0, 0, 1],
    [0, -1, 0],
  ];
  if (params.aimAtRadar !== false) {
    const pR = ctx.mount.position;
    const sW = unit([pR[0] - tr0.p[0], pR[1] - tr0.p[1], pR[2] - tr0.p[2]]);
    const e3 = matTVec(att0.R, sW);
    // ê1 = normalize(ẑ × ê3) (x̂ if ê3 ∥ ẑ), ê2 = ê3 × ê1 (Python CornerTarget3D)
    const z: Vec3 = [-e3[1], e3[0], 0];
    const n = Math.hypot(z[0], z[1]);
    const e1: Vec3 = n < 1e-12 ? [1, 0, 0] : [z[0] / n, z[1] / n, 0];
    axes = [e1, crs(e3, e1), e3];
  } else if (params.axes) axes = params.axes;
  return new StaticModel([{ kind: 'trihedral', c: [0, 0, 0], axes, a: params.a ?? params.edge ?? 0.1, material: params.material ?? 'pec' }]);
}

export function customModel(prims: PrimitiveSpec[], occluders: OccluderSpec[] = []): ClassModel {
  if (!prims.length) throw new Error("class 'custom' needs a non-empty 'primitives' list");
  return new StaticModel(prims, occluders);
}
