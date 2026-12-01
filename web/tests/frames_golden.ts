// Loader + checker for golden/frames.json (M2, docs/design/3d.md §6.5: 1e-12; finite-difference rates 1e-7 abs).
import { existsSync, readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { expect } from 'vitest';
import { DEG, observables, omegaFromEulerRates, rotZXY, eulerFromMatrix, parseMount, mountMatrix } from '../src/geom/frames';
import { makeTrajectory } from '../src/geom/trajectory';
import { Attitude } from '../src/geom/attitude';
import { mulberry32 } from '../src/sim/rng';

export function loadGolden(name: string): any | null {
  const p = resolve(__dirname, '../../golden', name);
  // Python's json.dump may write Infinity / NaN (not JSON): map them before parsing
  return existsSync(p) ? JSON.parse(readFileSync(p, 'utf8').replace(/-Infinity/g, '-1e999').replace(/Infinity/g, '1e999').replace(/NaN/g, 'null')) : null;
}

const flat = (x: any): number[] => (Array.isArray(x) ? x.flat(Infinity) : [x]);

export function expectClose(got: any, want: any, abs: number, rel: number, what: string): void {
  const a = flat(got),
    b = flat(want);
  expect(a.length, what).toBe(b.length);
  for (let i = 0; i < a.length; i++) {
    const err = Math.abs(a[i] - b[i]);
    if (!(err <= abs + rel * Math.abs(b[i]))) throw new Error(`${what}[${i}]: got ${a[i]}, want ${b[i]} (err ${err})`);
  }
}

export function checkFramesGolden(g: any): void {
  const T = g.tolerances ?? {};
  const abs = T.abs ?? 1e-12,
    rel = T.rel ?? 1e-12,
    rAbs = T.ratesAbs ?? 1e-7;
  for (const [seed, draws] of Object.entries(g.rng as Record<string, number[]>)) {
    const r = mulberry32(Number(seed));
    for (const x of draws) expect(r()).toBe(x);
  }
  for (const c of g.rotations) {
    const R = rotZXY(c.yawDeg * DEG, c.pitchDeg * DEG, c.rollDeg * DEG);
    expectClose(R, c.R, abs, rel, 'rotation R');
    const e = eulerFromMatrix(R);
    expectClose([e.yaw, e.pitch, e.roll], c.euler, abs, rel, 'euler');
  }
  for (const c of g.omega) expectClose(omegaFromEulerRates(c.yaw, c.pitch, c.rates[0], c.rates[1], c.rates[2]), c.omega, abs, rel, 'omega');
  for (const c of g.mounts) {
    const m = parseMount(c.mount);
    const RWM = mountMatrix(m);
    expectClose(RWM, c.R_WM, abs, rel, 'R_WM');
    const o = observables(m, c.pW, c.vW, RWM);
    expectClose(o.p, c.p, abs, rel, 'p');
    expectClose(o.v, c.v, abs, rel, 'v');
    expectClose([o.R, o.theta, o.phi, o.vr], [c.R, c.theta, c.phi, c.vr], abs, rel, 'R θ φ vr');
    expectClose(o.u, c.u, abs, rel, 'u');
    expectClose([-RWM[0] * o.u[0] - RWM[1] * o.u[1] - RWM[2] * o.u[2], -RWM[3] * o.u[0] - RWM[4] * o.u[1] - RWM[5] * o.u[2], -RWM[6] * o.u[0] - RWM[7] * o.u[1] - RWM[8] * o.u[2]], c.sW, abs, rel, 'sW');
  }
  const times: number[] = g.times;
  const trajs = g.trajectories.map((c: any) => makeTrajectory(c.spec));
  g.trajectories.forEach((c: any, i: number) => {
    times.forEach((t, k) => {
      const s = trajs[i].state(t);
      const w = `traj ${i} (${c.spec.type}) t=${t}`;
      expectClose(s.p, c.p[k], abs, rel, w + ' p');
      expectClose(s.v, c.v[k], abs, rel, w + ' v');
      expectClose(s.a, c.a[k], abs, rel, w + ' a');
      if (c.s === null) expect(s.s, w + ' s').toBeNull();
      else expectClose(s.s, c.s[k], abs, rel, w + ' s');
    });
  });
  g.attitudes.forEach((c: any, i: number) => {
    const att = new Attitude(c.attitude, trajs[c.trajectory]);
    const derived = c.attitude.mode !== 'fixed';
    times.forEach((t, k) => {
      const a = att.state(t);
      const w = `attitude ${i} (${c.attitude.mode}, traj ${c.trajectory}) t=${t}`;
      expectClose(a.yaw, c.yaw[k], abs, rel, w + ' yaw');
      expectClose(a.pitch, c.pitch[k], abs, rel, w + ' pitch');
      // path roll uses the finite-difference yaw rate
      expectClose(a.roll, c.roll[k], c.attitude.mode === 'path' ? rAbs : abs, rel, w + ' roll');
      expectClose([a.dyaw, a.dpitch, a.droll], c.rates[k], derived ? rAbs : abs, rel, w + ' rates');
      expectClose(a.R, c.R_WB[k], c.attitude.mode === 'path' ? rAbs : abs, rel, w + ' R_WB');
      expectClose(a.omega, c.omegaW[k], derived ? rAbs : abs, rel, w + ' omegaW');
    });
  });
}
