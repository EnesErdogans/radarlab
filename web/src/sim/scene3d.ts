// 3-D scene (docs/design/3d.md §2, §5.5): Target3D list + radar mount → per-(TX, chirp) samples (stride 8, frame M).
import type { MaterialLibrary } from '../em/materials';
import type { Polarization } from '../em/primitives';
import type { MountPose } from '../geom/frames';
import { Target3D, makeEnv, type RadarEnv, type Scene3DTarget } from './targets3d/assemble';
import type { TargetSpec } from './targets3d/spec';

export interface SceneEntry {
  target: Target3D;
  /** Scene time at which the target's trajectory time is 0. */
  t0: number;
}

export class Scene3D {
  env: RadarEnv;
  entries: SceneEntry[] = [];
  sceneOcclusion = false;
  constructor(mount: MountPose, fc: number, pol: Polarization, lib: MaterialLibrary | null) {
    this.env = makeEnv(mount, fc, pol, lib);
  }
  static fromSpecs(specs: TargetSpec[], mount: MountPose, fc: number, pol: Polarization, lib: MaterialLibrary | null, t0 = 0): Scene3D {
    const s = new Scene3D(mount, fc, pol, lib);
    s.entries = specs.map((sp) => ({ target: new Target3D(sp, mount), t0 }));
    return s;
  }
  get maxParts(): number {
    let n = 0;
    for (const e of this.entries) n = Math.max(n, e.target.nParts);
    return n;
  }
  /** Box occlusion of the frame, evaluated once at t_mid (scene time). */
  beginFrame(tMid: number): void {
    const boxes = this.sceneOcclusion ? this.entries.map((e) => e.target.boxes(tMid - e.t0)) : null;
    this.entries.forEach((e, i) => {
      const extra = boxes ? boxes.filter((_, j) => j !== i).flat() : [];
      e.target.updateOcclusion(tMid - e.t0, this.env, extra);
    });
  }
  describe(t: number, patternFovDeg = 90) {
    const m = this.env.mount;
    return {
      radar: { mount: m, polarization: this.env.pol, patternFovDeg },
      ground: null,
      targets: this.entries.map((e) => e.target.describe(t - e.t0, this.env)) as Scene3DTarget[],
    };
  }
}

export type Scene3DFrame = ReturnType<Scene3D['describe']>;
