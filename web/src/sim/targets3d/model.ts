// Class-model interface for 3-D targets (docs/design/3d.md §2.8).
import type { Vec3 } from '../../em/vec';
import type { PrimitiveSpec } from '../../em/primitives';
import type { AttitudeState } from '../../geom/attitude';
import type { TrajState } from '../../geom/trajectory';
import type { MountPose } from '../../geom/frames';
import type { OccluderSpec } from './occlusion';

/** One emitted primitive: c and axes in the body frame, ḃ = analytic body-frame velocity of c. */
export interface Part {
  prim: PrimitiveSpec;
  bdot: Vec3;
}

export interface ModelCtx {
  mount: MountPose;
  seed: number;
}

export interface ClassModel {
  /** Box occluders in the body frame (may move, e.g. the pedestrian torso box): array or function of t. */
  readonly occluders: OccluderSpec[] | ((t: number) => OccluderSpec[]);
  /** Number of parts emitted at every time (fixed per target). */
  readonly nParts: number;
  emit(t: number, tr: TrajState, att: AttitudeState, out: Part[]): void;
  /** Extra kinematic points (body frame, with ḃ) used only for the micro-Doppler extent (blade/wing tips). */
  extraPoints?(t: number, tr: TrajState, att: AttitudeState): { b: Vec3; bdot: Vec3 }[];
  /** Period of the dominant micro-motion [s] (for the extent search); Infinity if none. */
  microPeriod(tr: TrajState, att: AttitudeState): number;
  /** Blade tip speed Ω·L [m/s] (max over rotors) or 0. */
  tipSpeed?(tr: TrajState, att: AttitudeState): number;
  /** Body-frame reference point of the target centre (truth readouts, micro-Doppler gate). */
  readonly centre: Vec3;
}
