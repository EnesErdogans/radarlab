// Simple classes (§2.8): point = iso, sphere = ellipsoid with equal axes, corner = trihedral (aimAtRadar),
// custom = user primitives (static in the body frame).
import type { PrimitiveSpec } from '../../em/primitives';
import type { Axes, Vec3 } from '../../em/vec';
import { matTVec } from '../../geom/frames';
import type { ClassModel, ModelCtx, Part } from './model';
import type { OccluderSpec } from './occlusion';
import type { TrajState } from '../../geom/trajectory';
import type { AttitudeState } from '../../geom/attitude';
import { axesFromE3, unit } from './util';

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
  return new StaticModel([{ kind: 'ellipsoid', c: [0, 0, 0], a1: r, a2: r, a3: r, material: params.material ?? 'pec' }]);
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
    axes = axesFromE3(matTVec(att0.R, sW));
  } else if (params.axes) axes = params.axes;
  return new StaticModel([{ kind: 'trihedral', c: [0, 0, 0], axes, a: params.a ?? params.edge ?? 0.1, material: params.material ?? 'pec' }]);
}

export function customModel(prims: PrimitiveSpec[], occluders: OccluderSpec[] = []): ClassModel {
  if (!prims.length) throw new Error("class 'custom' needs a non-empty 'primitives' list");
  return new StaticModel(prims, occluders);
}
