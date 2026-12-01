// Default scenes per preset family. The UI edits flat targets; the engine converts them with legacyToSpec()
// (sim/targets3d/spec.ts). Positions are in the world frame W (ground at z = 0; the radar sits on its mount).
import { PRESET_ALIASES, PRESET_FAMILY, type PresetAlias, type PresetId } from '../config/radar';
import { defaultTarget, type Target } from './targets';
import { legacyToSpec, type TargetSpec } from './targets3d/spec';

export function defaultScene(p: PresetId | PresetAlias): Target[] {
  const id = (PRESET_ALIASES as Record<string, PresetId>)[p] ?? (p as PresetId);
  switch (PRESET_FAMILY[id]) {
    case 'automotive':
      return [
        { ...defaultTarget('car', 1), x: -1.8, y: 30, vx: 0, vy: -8 },
        { ...defaultTarget('car', 2), x: 2.2, y: 14, vx: 0, vy: 4 },
        { ...defaultTarget('pedestrian', 3), x: -6, y: 9, vx: 1.3, vy: 0 },
        { ...defaultTarget('point', 4), x: 5, y: 22, vx: 0, vy: 0, rcs: 3 },
      ];
    case 'drone':
      return [
        { ...defaultTarget('drone', 1), x: -20, y: 180, z: 30, vx: 2, vy: -6 },
        { ...defaultTarget('bird', 2), x: 40, y: 120, z: 20, vx: -5, vy: 3 },
        { ...defaultTarget('car', 3), x: 60, y: 300, z: 0, vx: 0, vy: -12 },
      ];
    case 'micro':
      // S7-F8: the three targets stay > 3 range bins apart (drone ≈ 10 m, pedestrian 15–26 m, bird ≈ 33 m) and
      // the hovering drone's carbon blades flash in every frame (rotor modulation visible at |v| > 20 m/s).
      return [
        { ...defaultTarget('drone', 1), x: -1, y: 10, z: 2, vx: 0, vy: 0, rpm: 5400, bladeLength: 0.12, bladeMaterial: 'cfrp' },
        { ...defaultTarget('pedestrian', 2), x: 2, y: 15, vx: 0, vy: 1.4, loopSec: 8 },
        { ...defaultTarget('bird', 3), x: -8, y: 33, z: 5, vx: 1, vy: 0, flapHz: 6, loopSec: 16 },
      ];
  }
}

/** The default scene as TargetSpecs (Rev 2 schema). */
export function defaultSceneSpecs(p: PresetId | PresetAlias): TargetSpec[] {
  return defaultScene(p).map(legacyToSpec);
}
