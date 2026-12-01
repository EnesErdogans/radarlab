// Car (docs/design/3d.md §2.8): curved panels, glass, licence plates, rear retroreflectors, wheels, box occluders.
import type { PrimitiveSpec } from '../../em/primitives';
import type { Vec3 } from '../../em/vec';
import type { ClassModel, Part } from './model';
import type { OccluderSpec } from './occlusion';

export interface CarParams {
  primitives: (PrimitiveSpec & { name?: string })[];
  occluders: (OccluderSpec & { name?: string })[];
}

const ZERO: Vec3 = [0, 0, 0];

/** Car primitives and occluders from the class parameters (shared/targets.json: `primitives`, `occluders`). */
export function carPrimitives(p: CarParams): { prims: PrimitiveSpec[]; occluders: OccluderSpec[] } {
  const prims = p.primitives.map(({ name: _n, ...q }) => q as PrimitiveSpec);
  const occluders = p.occluders.map(({ name: _n, ...o }) => o as OccluderSpec);
  return { prims, occluders };
}

export class CarModel implements ClassModel {
  readonly occluders: OccluderSpec[];
  readonly nParts: number;
  readonly centre: Vec3 = [0, 0, 0.7];
  private parts: Part[];
  constructor(p: CarParams) {
    const { prims, occluders } = carPrimitives(p);
    this.occluders = occluders;
    this.parts = prims.map((prim) => ({ prim, bdot: ZERO }));
    this.nParts = this.parts.length;
  }
  emit(_t: number, _tr: unknown, _a: unknown, out: Part[]): void {
    for (const p of this.parts) out.push(p);
  }
  microPeriod(): number {
    return Infinity;
  }
}
