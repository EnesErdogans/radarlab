// G1 frames / trajectories / attitudes (docs/design/3d.md §1, §2.2, §2.3, §7 S1-F3/S1-F4/S2-F1 rows).
// Golden frames.json (M2) is compared when it exists.
import { describe, expect, it } from 'vitest';
import { DEG, IDENTITY_MOUNT, matVec, observables, rotZXY, eulerFromMatrix, type MountPose } from '../src/geom/frames';
import { makeTrajectory } from '../src/geom/trajectory';
import { Attitude } from '../src/geom/attitude';
import { mulberry32 } from '../src/sim/rng';
import type { Vec3 } from '../src/em/vec';
import { checkFramesGolden, loadGolden } from './frames_golden';

const close = (a: number, b: number, tol = 1e-12) => expect(Math.abs(a - b)).toBeLessThanOrEqual(tol * Math.max(1, Math.abs(b)));

describe('frames (§1)', () => {
  it('rotZXY golden check and Euler extraction', () => {
    const R = rotZXY(30 * DEG, 10 * DEG, -5 * DEG);
    const ref = [0.855162697712, 0.492403876506, -0.161972784268, -0.511204155008, 0.852868531952, -0.1062336063, 0.085831651177, 0.173648177667, 0.98106026219];
    R.forEach((v, i) => close(v, ref[i], 1e-12));
    const e = eulerFromMatrix(R);
    close(e.yaw, 30 * DEG);
    close(e.pitch, 10 * DEG);
    close(e.roll, -5 * DEG);
  });
  it('mount transform (§1.7 golden case)', () => {
    const m: MountPose = { position: [2, -1, 1.5], yaw: 20 * DEG, pitch: 10 * DEG, roll: 0 };
    const o = observables(m, [10, 30, 20], [1, -4, 0.5]);
    [-3.085083476808, 34.594997927854, 12.685360787652].forEach((v, i) => close(o.p[i], v));
    close(o.R, 36.976343788969);
    close(o.theta / DEG, -5.09599437167);
    close(o.phi / DEG, 20.06383863974);
    close(o.vr, -2.886980946771);
  });
  it('tilted mount height (S1-F3)', () => {
    for (const [pitch, phiRef] of [
      [10, 3.134022306396],
      [-10, 23.134022306396],
    ]) {
      const m: MountPose = { position: [0, 0, 1], yaw: 0, pitch: pitch * DEG, roll: 0 };
      const o = observables(m, [0, 30, 8], [0, 0, 0]);
      close(o.phi / DEG, phiRef);
      const back = matVec(rotZXY(0, pitch * DEG, 0), o.p);
      close(back[0] + 0, 0);
      close(back[1], 30);
      close(back[2] + 1, 8);
    }
    expect(observables(IDENTITY_MOUNT, [0, 10, 0], [0, 0, 0]).R).toBe(10);
  });
  it('mulberry32 draws (§1.10) are uint32-exact', () => {
    const r = mulberry32(12345);
    const xs = [r(), r(), r()];
    xs.forEach((x) => expect(Number.isInteger(x * 2 ** 32)).toBe(true));
  });
});

describe('trajectories and attitudes (§2.2, §2.3)', () => {
  it('constant turn + path attitude (S1-F4)', () => {
    const tr = makeTrajectory({ type: 'ct', p0: [0, 0, 0], speed: 10, heading0: 0, turnRate: 0.2, climbRate: 0 });
    const s = tr.state(3);
    [8.733219254516, 28.232123669752, 0].forEach((v, i) => close(s.p[i], v));
    const att = new Attitude({ mode: 'path' }, tr).state(3);
    close(att.yaw / DEG, 34.377467707849);
    close(att.roll / DEG, 11.527008320905, 1e-9);
    close(att.pitch, 0);
  });
  it('multirotor pitch / roll (S1-F4, S2-F1)', () => {
    const fwd = new Attitude({ mode: 'multirotor' }, makeTrajectory({ type: 'cv', p0: [0, 0, 10], v0: [0, 10, 0] })).state(0);
    close(fwd.pitch / DEG, -19.641516761155);
    close(fwd.roll, 0);
    const n: Vec3 = [fwd.R[2], fwd.R[5], fwd.R[8]];
    [0, 0.336134100391, 0.941814135886].forEach((v, i) => close(n[i], v));
    const crab = new Attitude({ mode: 'multirotor', yawMode: 'fixed', yaw0: 0 }, makeTrajectory({ type: 'cv', p0: [0, 0, 10], v0: [10, 0, 0] })).state(0);
    close(crab.pitch, 0);
    close(crab.roll / DEG, 19.641516761155);
  });
  it('ω × r equals the central difference of p_W (S1-F4)', () => {
    const tr = makeTrajectory({ type: 'ct', p0: [5, 20, 0], speed: 8, heading0: 0.3, turnRate: 0.2 });
    const att = new Attitude({ mode: 'ground' }, tr);
    const b: Vec3 = [0.9, 2.25, 0.5];
    const pW = (t: number): Vec3 => {
      const s = tr.state(t),
        R = att.state(t, s).R,
        q = matVec(R, b);
      return [s.p[0] + q[0], s.p[1] + q[1], s.p[2] + q[2]];
    };
    const t = 1.7,
      h = 1e-6;
    const s = tr.state(t),
      a = att.state(t, s),
      rb = matVec(a.R, b);
    const w = a.omega;
    const v: Vec3 = [s.v[0] + w[1] * rb[2] - w[2] * rb[1], s.v[1] + w[2] * rb[0] - w[0] * rb[2], s.v[2] + w[0] * rb[1] - w[1] * rb[0]];
    const p1 = pW(t + h),
      p0 = pW(t - h);
    for (let i = 0; i < 3; i++) expect(Math.abs(v[i] - (p1[i] - p0[i]) / (2 * h))).toBeLessThan(1e-6 * Math.hypot(...v));
  });
  it('waypoints: fillet geometry, continuous position, hold at the end', () => {
    const tr = makeTrajectory({ type: 'waypoints', points: [[0, 0, 0], [0, 20, 2], [20, 20, 2]], speeds: [5, 4], turnRadius: 3 });
    let prev = tr.state(0).p;
    for (let t = 0.05; t < 12; t += 0.05) {
      const p = tr.state(t).p;
      expect(Math.hypot(p[0] - prev[0], p[1] - prev[1])).toBeLessThan(5 * 0.05 + 1e-9);
      prev = p;
    }
    const end = tr.state(100);
    close(end.p[0], 20, 1e-9);
    close(end.p[1], 20, 1e-9);
    expect(end.v).toEqual([0, 0, 0]);
    // right turn (Δ < 0) increases ψ
    const a = new Attitude({ mode: 'ground' }, tr);
    expect(a.state(4.5).yaw).toBeGreaterThan(a.state(3).yaw - 1e-12);
  });
});

describe('golden frames.json (M2)', () => {
  const g = loadGolden('frames.json');
  it.skipIf(!g)('matches golden/frames.json within 1e-12', () => checkFramesGolden(g!));
});
