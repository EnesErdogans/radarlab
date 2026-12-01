// TargetSpec (docs/design/3d.md §2.1): JSON-shaped target description, class defaults, validation, legacy mapping.
import type { PrimitiveSpec } from '../../em/primitives';
import type { AttitudeSpec } from '../../geom/attitude';
import type { TrajectorySpec } from '../../geom/trajectory';
import { sharedJson } from '../../shared';
import type { Target } from '../targets';
import type { OccluderSpec } from './occlusion';
import { deepMerge } from './util';

export type TargetClass = 'drone' | 'bird' | 'pedestrian' | 'cyclist' | 'car' | 'point' | 'corner' | 'sphere' | 'custom';
export const TARGET_CLASSES: TargetClass[] = ['drone', 'bird', 'pedestrian', 'cyclist', 'car', 'point', 'corner', 'sphere', 'custom'];

export interface TargetSpec {
  id?: number;
  class: TargetClass;
  seed?: number;
  trajectory: TrajectorySpec;
  attitude?: Partial<AttitudeSpec>;
  params?: Record<string, any>;
  rcsScaleDb?: number;
  swerling?: 0 | 1 | 3;
  primitives?: PrimitiveSpec[];
  occluders?: OccluderSpec[];
}

const SPEC_KEYS = new Set(['id', 'class', 'seed', 'trajectory', 'attitude', 'params', 'rcsScaleDb', 'swerling', 'primitives', 'occluders']);

interface ClassDefaults {
  attitude: AttitudeSpec;
  params: Record<string, any>;
  swerling?: 0 | 1 | 3;
  rcsScaleDb?: number;
}

/** Class defaults from shared/targets.json (single source of truth, 3d.md §6.3). */
export function classDefaults(cls: TargetClass): ClassDefaults {
  const sh = sharedJson<{ classes: Record<string, ClassDefaults> }>('targets.json');
  if (!sh) throw new Error('shared/targets.json is missing');
  const d = sh.classes[cls];
  if (!d) throw new Error(`unknown target class '${cls}'`);
  return d;
}

export interface ResolvedSpec {
  id: number;
  cls: TargetClass;
  seed: number;
  trajectory: TrajectorySpec;
  attitude: AttitudeSpec;
  params: Record<string, any>;
  rcsScaleDb: number;
  swerling: 0 | 1 | 3;
  primitives: PrimitiveSpec[];
  occluders: OccluderSpec[];
}

/** Validate and merge defaults (unknown top-level keys are an error, §2.1). */
export function resolveSpec(spec: TargetSpec): ResolvedSpec {
  for (const k of Object.keys(spec)) if (!SPEC_KEYS.has(k)) throw new Error(`TargetSpec: unknown key '${k}'`);
  const cls = spec.class;
  const d = classDefaults(cls);
  const sw = spec.swerling ?? d.swerling ?? 0;
  if ((sw as number) === 2 || (sw as number) === 4) throw new Error('Swerling 2/4 are removed from synthesis (docs/design/3d.md §4)');
  return {
    id: spec.id ?? 0,
    cls,
    seed: spec.seed ?? 0,
    trajectory: spec.trajectory,
    attitude: deepMerge(d.attitude, spec.attitude ?? {}) as AttitudeSpec,
    params: deepMerge(d.params, spec.params ?? {}),
    rcsScaleDb: spec.rcsScaleDb ?? d.rcsScaleDb ?? 0,
    swerling: sw,
    primitives: spec.primitives ?? [],
    occluders: spec.occluders ?? [],
  };
}

/**
 * Legacy flat UI target → TargetSpec (kept for saved scenes and the G1 UI, 3d.md §6.6).
 * Ground classes are put on the ground (z = 0); `rcs` maps to the iso σ0 of points only — composite
 * classes get their RCS from geometry and materials, scaled by `rcsScaleDb`.
 */
export function legacyToSpec(t: Target): TargetSpec {
  const cls = t.type as TargetClass;
  const ground = cls === 'car' || cls === 'pedestrian' || cls === 'cyclist';
  const spec: TargetSpec = {
    id: t.id,
    class: cls,
    seed: t.seed ?? t.id,
    trajectory: { type: 'cv', p0: [t.x, t.y, ground ? 0 : t.z], v0: [t.vx, t.vy, ground ? 0 : t.vz] },
    rcsScaleDb: t.rcsScaleDb ?? 0,
  };
  const p: Record<string, any> = {};
  switch (cls) {
    case 'point':
      p.rcs = t.rcs;
      break;
    case 'drone':
      if (t.rpm !== undefined) p.rpmHover = t.rpm;
      if (t.bladeLength !== undefined) p.bladeLength = t.bladeLength;
      if (t.bladeRoot !== undefined) p.bladeRoot = t.bladeRoot;
      if (t.nRotors !== undefined) p.nRotors = t.nRotors;
      if (t.nBlades !== undefined) p.nBlades = t.nBlades;
      if (t.armLength !== undefined) p.armLength = t.armLength;
      if (t.rotorZ !== undefined) p.rotorZ = t.rotorZ;
      if (t.bladeMaterial) p.bladeMaterial = t.bladeMaterial;
      break;
    case 'bird':
      if (t.flapHz !== undefined) p.mass = 0.35 * Math.pow(6 / t.flapHz, 3); // f = 6·(m/0.35)^(−1/3)
      break;
  }
  if (Object.keys(p).length) spec.params = p;
  return spec;
}
