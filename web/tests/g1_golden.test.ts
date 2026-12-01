// G1 golden files M3/M4 (docs/design/3d.md §6.4–6.5): targets3d.json, scene3d_cube.json, microdoppler_drone.json (v3).
import { describe, expect, it } from 'vitest';
import { Target3D, makeEnv, SAMPLE_STRIDE } from '../src/sim/targets3d/assemble';
import { MATERIALS } from '../src/em/library';
import { DEFAULT_POLARIZATION, type Polarization } from '../src/em/primitives';
import { parseMount } from '../src/geom/frames';
import { defaultSettings, derive, presetFromShared, type RadarConfig, type SimSettings } from '../src/config/radar';
import { Scene3D } from '../src/sim/scene3d';
import { Synthesizer, configPolarization } from '../src/sim/synth';
import { Engine } from '../src/engine/engine';
import { DroneModel } from '../src/sim/targets3d/drone';
import { expectClose, loadGolden } from './frames_golden';
import type { Vec3 } from '../src/em/vec';

const pol = (p: any): Polarization => (p ? { tx: p.tx, rx: p.rx } : DEFAULT_POLARIZATION);

function toCfg(c: any): RadarConfig {
  const cfg = presetFromShared({ name: c.name ?? 'golden', description: '', config: c }, {}).cfg;
  if (c.mount) cfg.mount = c.mount;
  return cfg;
}
function toSettings(g: any): SimSettings {
  return { ...defaultSettings(), amplitudeMode: g.amplitudeMode ?? 'snr', snrRefDb: g.snrRefDb ?? 20, refRange: g.refRange ?? 10, noise: false };
}
function cubeCheck(re: Float64Array, im: Float64Array, g: any, rel: number, what: string) {
  const gr: number[] = g.cube.re.flat(Infinity),
    gi: number[] = g.cube.im.flat(Infinity);
  expect(gr.length, what).toBe(re.length);
  let mx = 0,
    err = 0,
    at = 0;
  for (let i = 0; i < gr.length; i++) mx = Math.max(mx, Math.hypot(gr[i], gi[i]));
  for (let i = 0; i < gr.length; i++) {
    const e = Math.hypot(re[i] - gr[i], im[i] - gi[i]);
    if (e > err) [err, at] = [e, i];
  }
  expect(err, `${what}: max|Δ| at ${at}: ts=(${re[at]}, ${im[at]}) py=(${gr[at]}, ${gi[at]})`).toBeLessThanOrEqual(rel * mx);
}

describe('golden targets3d.json (M3)', () => {
  const g = loadGolden('targets3d.json');
  if (!g) return it.skip('targets3d.json not present', () => {});
  const rel = g.tolerances?.rel ?? 1e-10,
    abs = g.tolerances?.abs ?? 1e-12;
  g.cases.forEach((c: any, ci: number) => {
    it(`case ${ci}: ${c.spec.class} (${c.polarization ? 'mounted, V-pol' : 'identity mount'})`, () => {
      const mount = parseMount(c.mount);
      const env = makeEnv(mount, c.fc, pol(c.polarization), MATERIALS);
      const tg = new Target3D(c.spec, mount);
      const P = c.primitives.length;
      expect(tg.nParts, 'primitive count').toBe(P);
      tg.updateOcclusion(c.tOcc, env);
      expect(Array.from(tg.occ, (o) => o === 0), 'occluded').toEqual(c.samples.occluded);
      const out = new Float64Array(P * SAMPLE_STRIDE),
        vis = new Uint8Array(P),
        sig = new Float64Array(P);
      c.times.forEach((t: number, k: number) => {
        const w = `case ${ci} t=${t}`;
        const { tr, att, parts } = tg.world(t);
        expectClose(tr.p, c.body.p[k], abs, rel, w + ' body p');
        expectClose(tr.v, c.body.v[k], abs, rel, w + ' body v');
        expectClose(att.R, c.body.R_WB[k], abs, rel, w + ' R_WB');
        expectClose(att.omega, c.body.omegaW[k], 1e-9, 1e-7, w + ' omegaW');
        parts.forEach((p, i) => {
          const gp = c.primitives[i];
          expect(p.prim.kind === gp.kind || (p.prim.kind === 'ellipsoid' && gp.kind === 'sphere') || (p.prim.kind === 'sphere' && gp.kind === 'ellipsoid'), `${w} ${gp.name} kind`).toBe(true);
          expectClose(p.cW, gp.cW[k], abs, rel, `${w} ${gp.name} cW`);
          expectClose(p.vW, gp.vW[k], 1e-9, 1e-8, `${w} ${gp.name} vW`);
          const R = gp.R_WP[k]; // columns = local axes
          const ax = p.axesW;
          expectClose([ax[0][0], ax[1][0], ax[2][0], ax[0][1], ax[1][1], ax[2][1], ax[0][2], ax[1][2], ax[2][2]], R, abs, rel, `${w} ${gp.name} R_WP`);
        });
        tg.samples(t, env, out, 0, vis, sig);
        for (let i = 0; i < P; i++) {
          const n = `${w} ${c.primitives[i].name}`;
          expect(vis[i] === 1, n + ' visible').toBe(c.samples.visible[i][k]);
          expectClose(sig[i], c.samples.sigma[i][k], abs, rel, n + ' sigma');
          const o = i * SAMPLE_STRIDE;
          const amp = Math.hypot(c.samples.amp.re[i][k], c.samples.amp.im[i][k]);
          expectClose([out[o + 6], out[o + 7]], [c.samples.amp.re[i][k], c.samples.amp.im[i][k]], abs * Math.max(1, amp), rel, n + ' amp');
          if (amp > 0) expectClose([out[o], out[o + 1], out[o + 2]], c.samples.pos[i][k], abs, rel, n + ' pos');
          expectClose([out[o + 3], out[o + 4], out[o + 5]], c.samples.vel[i][k], 1e-9, 1e-8, n + ' vel');
        }
      });
    });
  });
});

describe('golden scene3d_cube.json (M4)', () => {
  const g = loadGolden('scene3d_cube.json');
  if (!g) return it.skip('scene3d_cube.json not present', () => {});
  it('mounted radar, plate + drone + pedestrian: derived values and beat cube (exact and phasor recurrence)', () => {
    const cfg = toCfg(g.config);
    const d = derive(cfg);
    expect(d.lambda).toBeCloseTo(g.derived.wavelength, 15);
    expect(d.rMax).toBeCloseTo(g.derived.maxRange, 9);
    const s = toSettings(g);
    const scene = Scene3D.fromSpecs(g.targets, parseMount(g.mount), cfg.fc, configPolarization(cfg), MATERIALS);
    scene.beginFrame(g.tFrame + 0.5 * d.frameActive);
    const n = d.nVirt * cfg.nChirps * cfg.nSamples;
    for (const exact of [true, false]) {
      const re = new Float64Array(n),
        im = new Float64Array(n);
      new Synthesizer(cfg, d).synthScene(re, im, scene, g.tFrame, s, exact);
      cubeCheck(re, im, g, (g.tolerances?.cubeRelMax ?? 1e-9) * (exact ? 1 : 100), exact ? 'exact' : 'fast');
    }
  });
  it('samples per (TX, chirp) match (pos, vel, amp)', () => {
    const cfg = toCfg(g.config);
    const d = derive(cfg);
    const scene = Scene3D.fromSpecs(g.targets, parseMount(g.mount), cfg.fc, configPolarization(cfg), MATERIALS);
    scene.beginFrame(g.tFrame + 0.5 * d.frameActive);
    const rel = g.tolerances?.samplesRel ?? 1e-10;
    let row = 0;
    const buf = new Float64Array(scene.maxParts * SAMPLE_STRIDE);
    scene.entries.forEach((e) => {
      const nP = e.target.nParts;
      for (let tx = 0; tx < d.nTx; tx++)
        for (let m = 0; m < cfg.nChirps; m++) {
          const k = tx * cfg.nChirps + m;
          e.target.samples(g.tFrame + m * d.te + tx * cfg.chirpPeriod, scene.env, buf);
          for (let i = 0; i < nP; i++) {
            const o = i * SAMPLE_STRIDE,
              j = row + i;
            const w = `${g.samples.names[j]} k=${k}`;
            expectClose([buf[o + 6], buf[o + 7]], [g.samples.amp.re[j][k], g.samples.amp.im[j][k]], 1e-12, rel, w + ' amp');
            if (Math.hypot(buf[o + 6], buf[o + 7]) > 0) expectClose([buf[o], buf[o + 1], buf[o + 2]], g.samples.pos[j][k], 1e-12, rel, w + ' pos');
          }
        }
      row += nP;
    });
    expect(row).toBe(g.samples.names.length);
  });
});

describe('golden microdoppler_drone.json (v3, M4)', () => {
  const g = loadGolden('microdoppler_drone.json');
  if (!g || (g.conventionVersion ?? 0) < 3) return it.skip('v3 microdoppler_drone.json not present', () => {});
  const cfg = toCfg(g.config);
  const s = toSettings(g);
  const mount = parseMount(g.mount);
  it('rotor kinematics: psi0, rpm, tip speed, β per rotor, body pitch', () => {
    const tg = new Target3D(g.target, mount);
    const dm = tg.model as DroneModel;
    const { tr, att } = tg.body(0);
    const md = g.microDoppler;
    expectClose(dm.psi0, md.psi0, 1e-12, 1e-12, 'psi0');
    expectClose(dm.omegas(att), md.omegaRadPerS, 1e-9, 1e-12, 'omega');
    expectClose(dm.omegas(att).map((w) => w * dm.p.bladeLength), md.tipSpeed, 1e-9, 1e-12, 'tip speed');
    expectClose((att.pitch * 180) / Math.PI, md.pitchDeg, 1e-9, 1e-12, 'pitch');
    const n: Vec3 = [att.R[2], att.R[5], att.R[8]];
    const beta = (dm as any).hubs.map((h: Vec3) => {
      const R = att.R;
      const hw: Vec3 = [tr.p[0] + R[0] * h[0] + R[1] * h[1] + R[2] * h[2], tr.p[1] + R[3] * h[0] + R[4] * h[1] + R[5] * h[2], tr.p[2] + R[6] * h[0] + R[7] * h[1] + R[8] * h[2]];
      const dd = [mount.position[0] - hw[0], mount.position[1] - hw[1], mount.position[2] - hw[2]];
      const L = Math.hypot(...dd);
      return (Math.asin(Math.abs((dd[0] * n[0] + dd[1] * n[1] + dd[2] * n[2]) / L)) * 180) / Math.PI;
    });
    expectClose(beta, md.betaDeg, 1e-9, 1e-10, 'beta');
  });
  it('3-D drone beat cube and slow time y[m] at the target range bin', () => {
    const d = derive(cfg);
    const e = new Engine(cfg, { ...s, mti: false }, []);
    e.scene.entries = [{ target: new Target3D(g.target, e.scene.env.mount), t0: 0 }];
    e.time = g.tFrame;
    const n = d.nVirt * cfg.nChirps * cfg.nSamples;
    for (const exact of [true, false]) {
      const re = new Float64Array(n),
        im = new Float64Array(n);
      e.scene.beginFrame(g.tFrame + 0.5 * d.frameActive);
      e.synth.synthScene(re, im, e.scene, g.tFrame, s, exact);
      cubeCheck(re, im, g, (g.tolerances?.cubeRelMax ?? 1e-9) * (exact ? 1 : 100), exact ? 'exact' : 'fast');
    }
    e.synthesizeAndTransform(true);
    const M = cfg.nChirps,
      N = cfg.nSamples,
      rb = g.slowTime.rangeBin,
      ch = g.slowTime.channel ?? 0;
    const ys: number[] = [];
    for (let m = 0; m < M; m++) ys.push(e.cubeRe[(ch * M + m) * N + rb], e.cubeIm[(ch * M + m) * N + rb]);
    const want: number[] = [];
    g.slowTime.re.forEach((x: number, i: number) => want.push(x, g.slowTime.im[i]));
    const mx = Math.max(...want.map(Math.abs));
    expectClose(ys, want, (g.tolerances?.slowTimeRelMax ?? 1e-9) * mx * 2, 0, 'slow time');
  });
});
