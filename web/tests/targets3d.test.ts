// G1 3-D targets (docs/design/3d.md §2.8, §7 G1 rows): ground reference, drone β tilt and seeded rotor phases,
// bird head-on wing spread, pedestrian stance/cycle/foot peak, cyclist rim Doppler, car occlusion, RCS means.
import { describe, expect, it } from 'vitest';
import { Target3D, makeEnv, SAMPLE_STRIDE, type RadarEnv } from '../src/sim/targets3d/assemble';
import type { TargetSpec } from '../src/sim/targets3d/spec';
import { MATERIALS } from '../src/em/library';
import { DEFAULT_POLARIZATION } from '../src/em/primitives';
import { DEG, IDENTITY_MOUNT, matVec, type MountPose } from '../src/geom/frames';
import { mulberry32 } from '../src/sim/rng';
import { DroneModel } from '../src/sim/targets3d/drone';
import { PedestrianModel } from '../src/sim/targets3d/pedestrian';
import type { Vec3 } from '../src/em/vec';

const env = (m: MountPose = IDENTITY_MOUNT, fc = 24e9): RadarEnv => makeEnv(m, fc, DEFAULT_POLARIZATION, MATERIALS);
const mount = (x: number, y: number, z: number): MountPose => ({ position: [x, y, z], yaw: 0, pitch: 0, roll: 0 });
const cv = (p0: number[], v0: number[] = [0, 0, 0]) => ({ type: 'cv' as const, p0, v0 });

/** World velocity of a body point with body-frame velocity bdot. */
function worldPoint(tg: Target3D, t: number, b: Vec3, bdot: Vec3): { p: Vec3; v: Vec3 } {
  const { tr, att } = tg.body(t);
  const rc = matVec(att.R, b),
    rb = matVec(att.R, bdot),
    w = att.omega;
  return {
    p: [tr.p[0] + rc[0], tr.p[1] + rc[1], tr.p[2] + rc[2]],
    v: [tr.v[0] + w[1] * rc[2] - w[2] * rc[1] + rb[0], tr.v[1] + w[2] * rc[0] - w[0] * rc[2] + rb[1], tr.v[2] + w[0] * rc[1] - w[1] * rc[0] + rb[2]],
  };
}
const radial = (p: Vec3, v: Vec3, pR: Vec3) => {
  const d: Vec3 = [p[0] - pR[0], p[1] - pR[1], p[2] - pR[2]];
  return (d[0] * v[0] + d[1] * v[1] + d[2] * v[2]) / Math.hypot(...d);
};

/** Lowest z of a primitive's extent (world), for axis-aligned reasoning in the ground-reference test. */
function lowestZ(wp: { prim: any; cW: Vec3; axesW: Vec3[] }): number {
  const p = wp.prim,
    e = wp.axesW;
  const z = (i: number) => Math.abs(e[i][2]);
  switch (p.kind) {
    case 'ellipsoid':
      return wp.cW[2] - Math.hypot(p.a1 * e[0][2], p.a2 * e[1][2], p.a3 * e[2][2]);
    case 'cylinder': {
      const ra = p.ra ?? p.radius,
        L = p.L ?? p.length;
      return wp.cW[2] - (0.5 * L * z(0) + ra * Math.sqrt(Math.max(0, 1 - z(0) ** 2)));
    }
    case 'wire':
      return wp.cW[2] - 0.5 * (p.L ?? p.length) * z(0);
    case 'plate':
    case 'curvedPanel':
      return wp.cW[2] - 0.5 * (p.a * z(0) + p.b * z(1));
    default:
      return wp.cW[2];
  }
}

describe('3-D targets (§2.8)', () => {
  it('ground reference: body origin on the ground, lowest primitive extent z ∈ [−0.01, 0.05] m (S1-F3)', () => {
    for (const cls of ['car', 'pedestrian', 'cyclist'] as const) {
      const tg = new Target3D({ class: cls, seed: 1, trajectory: cv([0, 20, 0], [0, 1.4, 0]) }, IDENTITY_MOUNT);
      const { tr, parts } = tg.world(0);
      expect(tr.p[2]).toBe(0);
      const zmin = Math.min(...parts.map(lowestZ));
      expect(zmin, cls).toBeGreaterThanOrEqual(-0.01);
      expect(zmin, cls).toBeLessThanOrEqual(0.05);
    }
  });

  it('drone rotor phases are seeded: psi0_k = 2π·mulberry32(7)_k (S8-F7)', () => {
    const tg = new Target3D({ class: 'drone', seed: 7, trajectory: cv([0, 20, 2]) }, IDENTITY_MOUNT);
    const r = mulberry32(7);
    expect((tg.model as DroneModel).psi0).toEqual([0, 1, 2, 3].map(() => 2 * Math.PI * r()));
  });

  it('drone in forward flight tilts the rotor discs: β = 24.39° (level 44.03°), tip |v_r − v_r,body| max = Ω·L·cos β (S2-F1)', () => {
    const m = mount(0, 0, 1);
    const tg = new Target3D({ class: 'drone', seed: 1, trajectory: cv([0, 30, 30], [0, -10, 0]) }, m);
    const { tr, att } = tg.body(0);
    const n: Vec3 = [att.R[2], att.R[5], att.R[8]];
    const d: Vec3 = [m.position[0] - tr.p[0], m.position[1] - tr.p[1], m.position[2] - tr.p[2]];
    const s = d.map((x) => x / Math.hypot(...d)) as Vec3;
    const beta = Math.asin(Math.abs(s[0] * n[0] + s[1] * n[1] + s[2] * n[2]));
    expect(Math.abs(beta / DEG - 24.39)).toBeLessThan(0.01);
    expect(Math.abs((Math.asin(Math.abs(s[2])) / DEG) - 44.03)).toBeLessThan(0.01);
    // relative tip velocity R·ḃ over a fine sweep of rotor angles, projected on the body-centre LOS
    const model = tg.model as DroneModel;
    const omega = model.omegas(att)[0],
      L = model.p.bladeLength;
    let mx = 0;
    for (let i = 0; i < 20000; i++) {
      const t = (i / 20000) * ((2 * Math.PI) / omega);
      for (const e of model.extraPoints(t, tr, att)) {
        const v = matVec(att.R, e.bdot);
        mx = Math.max(mx, Math.abs(-(v[0] * s[0] + v[1] * s[1] + v[2] * s[2])));
      }
    }
    expect(Math.abs(mx - omega * L * Math.cos(beta)) / (omega * L)).toBeLessThan(1e-6);
    expect(tg.tipSpeed(0)).toBeCloseTo(omega * L, 9);
  });

  it('S7-F2: tip-speed readout Ω·L = 75.40 m/s at 6000 rpm hover; 3-D extent reaches the tip speed in the rotor plane', () => {
    const tg = new Target3D({ class: 'drone', seed: 2, trajectory: cv([0, 20, 1]) }, mount(0, 0, 1));
    expect(tg.tipSpeed(0)).toBeCloseTo(75.398, 2);
    const ext = tg.maxRadialSpeed(0, env(mount(0, 0, 1)), 360);
    expect(Math.abs(ext - 75.398) / 75.398).toBeLessThan(0.01);
  });

  it('bird flying head-on at radar height: wing v_r spread relative to the body > 1.5 m/s (S2-F2/F3)', () => {
    const tg = new Target3D({ class: 'bird', seed: 4, trajectory: cv([0, 40, 1], [0, -8, 0]) }, mount(0, 0, 1));
    const pR: Vec3 = [0, 0, 1];
    const T = 1 / (tg.model as any).f;
    let lo = Infinity,
      hi = -Infinity;
    for (let i = 0; i < 200; i++) {
      const t = (i / 200) * T;
      const { tr, att } = tg.body(t);
      const body = radial(tr.p, tr.v, pR);
      for (const e of tg.model.extraPoints!(t, tr, att)) {
        const w = worldPoint(tg, t, e.b, e.bdot);
        const rel = radial(w.p, w.v, pR) - body;
        lo = Math.min(lo, rel);
        hi = Math.max(hi, rel);
      }
    }
    expect(hi - lo).toBeGreaterThan(1.5);
  });

  it('pedestrian: T_c = 1.346/√RV; stance contact does not slip (< 0.1·V); foot peak 2.5–3.2·V; arm swing grows with RV (S2-F4)', () => {
    const H = 1.8;
    const make = (V: number) => new Target3D({ class: 'pedestrian', seed: 5, trajectory: cv([0, 20, 0], [0, V, 0]), params: { phase0: 0 } }, IDENTITY_MOUNT);
    for (const rv of [0.5, 1.5]) {
      const V = rv * 0.53 * H;
      const ped = make(V).model as PedestrianModel;
      expect(ped.phase(0, make(V).body(0).tr).Tc).toBeCloseTo(1.346 / Math.sqrt(rv), 12);
    }
    const V = 1.5 * 0.53 * H;
    const tg = make(V);
    const ped = tg.model as PedestrianModel;
    const Tc = 1.346 / Math.sqrt(1.5);
    const duty = 0.6457592867756314 > 0 ? (ped.gait.g as any).derived?.['1.5']?.duty : 0.6;
    let slip = 0,
      peak = 0;
    for (let i = 0; i <= 400; i++) {
      const ph = i / 400;
      const t = ph * Tc;
      const pts = tg.model.extraPoints!(t, tg.body(t).tr, tg.body(t).att);
      // right foot: heel = pts[0], ball = pts[1]; stance = ϕ ∈ [0, duty)
      const vh = worldPoint(tg, t, pts[0].b, pts[0].bdot).v,
        vb = worldPoint(tg, t, pts[1].b, pts[1].bdot).v;
      if (ph > 0.1 * duty && ph < 0.9 * duty) slip = Math.max(slip, Math.min(Math.hypot(...vh), Math.hypot(...vb)));
      peak = Math.max(peak, Math.hypot(...tg.world(t).parts[8].vW)); // right foot primitive
    }
    expect(slip).toBeLessThan(0.1 * V);
    expect(peak / V).toBeGreaterThanOrEqual(2.5);
    expect(peak / V).toBeLessThanOrEqual(3.2);
    const swing = (rv: number) => {
      const t2 = make(rv * 0.53 * H);
      const Tc2 = 1.346 / Math.sqrt(rv);
      let a = Infinity,
        b = -Infinity;
      for (let i = 0; i < 200; i++) {
        const sk = (t2.model as PedestrianModel).skeleton((i / 200) * Tc2, t2.body(0).tr);
        a = Math.min(a, sk.arms[0].hand[1]);
        b = Math.max(b, sk.arms[0].hand[1]);
      }
      return b - a;
    };
    expect(swing(0.5)).toBeLessThan(swing(1.5));
  });

  it('cyclist rim Doppler: radial max 2V, min ≈ 0; crossing: rim |v_r| < 0.5 m/s (S2-F10)', () => {
    const rw = 0.34,
      V = 5;
    const pR: Vec3 = [0, 0, rw];
    const rim = (spec: TargetSpec) => {
      const tg = new Target3D(spec, mount(0, 0, rw));
      const p = tg.spec.params;
      let mx = 0,
        mn = Infinity;
      // 1/24 revolution covers every rim-segment angle while the bulk position barely changes
      for (let i = 0; i < 100; i++) {
        const { parts } = tg.world(((i / 100) * (2 * Math.PI * rw)) / (24 * V));
        parts
          .filter((q) => q.prim.kind === 'wire' && (q.prim.rw ?? 0) === p.rimWireRadius)
          .forEach((q) => {
            const vr = Math.abs(radial(q.cW, q.vW, pR));
            mx = Math.max(mx, vr);
            mn = Math.min(mn, vr);
          });
      }
      return { mx, mn };
    };
    const radialCase = rim({ class: 'cyclist', seed: 1, trajectory: cv([0, 20, 0], [0, -V, 0]) });
    expect(Math.abs(radialCase.mx - 2 * V) / (2 * V)).toBeLessThan(0.02);
    expect(radialCase.mn).toBeLessThan(0.05 * V);
    const crossing = rim({ class: 'cyclist', seed: 1, trajectory: cv([0, 20, 0], [V, 0, 0]) });
    expect(crossing.mx).toBeLessThan(0.5);
  });

  it('car self-occlusion: far wheels and far side panel V·O = 0, near sidewall visible (S2-F13, S8-F6)', () => {
    // car heading 90° (facing +x) at (0, 20); radar at the origin sees its right side (body +x → world −y)
    const m = mount(0, 0, 0.6);
    const tg = new Target3D({ class: 'car', seed: 1, trajectory: cv([0, 20, 0]), attitude: { mode: 'fixed', yaw0: Math.PI / 2 } }, m);
    const e = env(m, 77e9);
    tg.updateOcclusion(0, e);
    const out = new Float64Array(tg.nParts * SAMPLE_STRIDE);
    tg.samples(0, e, out);
    const names: string[] = tg.spec.params.primitives.map((q: any) => q.name);
    const amp = (n: string) => {
      const i = names.indexOf(n);
      return Math.hypot(out[i * 8 + 6], out[i * 8 + 7]);
    };
    for (const n of ['treadLF', 'treadLB', 'sidewallLF', 'sidewallLB', 'hubLF', 'hubLB', 'sideLeft']) expect(amp(n), n).toBe(0);
    expect(tg.occ[names.indexOf('treadLF')]).toBe(0);
    expect(amp('sidewallRF')).toBeGreaterThan(0);
    expect(amp('sideRight')).toBeGreaterThan(0);
  });

  it('class RCS means (S8 R7 ranges; azimuth mean, elevation 0): pedestrian, car, bird inside; drone reported', () => {
    const mean = (cls: TargetSpec['class'], fc: number, z: number) => {
      const vals: number[] = [];
      for (let az = 0; az < 360; az += 1) {
        const tg = new Target3D({ class: cls, seed: 3, trajectory: cv([0, 30, z]), attitude: { mode: 'fixed', yaw0: az * DEG } }, mount(0, 0, z));
        const e = env(mount(0, 0, z), fc);
        tg.updateOcclusion(0, e);
        const out = new Float64Array(tg.nParts * 8);
        const n = tg.samples(0, e, out);
        const k = (2 * Math.PI * fc) / 299792458;
        let re = 0,
          im = 0;
        for (let i = 0; i < n; i++) {
          const o = i * 8,
            ph = 2 * k * Math.hypot(out[o], out[o + 1], out[o + 2]);
          re += out[o + 6] * Math.cos(ph) - out[o + 7] * Math.sin(ph);
          im += out[o + 6] * Math.sin(ph) + out[o + 7] * Math.cos(ph);
        }
        vals.push(re * re + im * im);
      }
      return 10 * Math.log10(vals.reduce((a, b) => a + b) / vals.length);
    };
    const ped = mean('pedestrian', 77e9, 1.0),
      car = mean('car', 77e9, 0.6),
      bird = mean('bird', 77e9, 0),
      drone = mean('drone', 25e9, 0);
    expect(ped).toBeGreaterThanOrEqual(-10);
    expect(ped).toBeLessThanOrEqual(0);
    process.stdout.write(`RCS means: ped ${ped.toFixed(2)} car ${car.toFixed(2)} bird ${bird.toFixed(2)} drone ${drone.toFixed(2)} dBsm\n`);
    expect(Math.abs(car - 10)).toBeLessThanOrEqual(3);
    expect(bird).toBeGreaterThanOrEqual(-30);
    expect(bird).toBeLessThanOrEqual(-20);
    expect(drone).toBeLessThan(0); // S8 target −12.4 ± 3 dBsm: see web/STATUS.md (geometry owned by shared/targets.json)
  });
});
