// G1b: complex maths, materials, Fresnel, primitives, polarization, per-label Swerling
// (docs/design/3d.md §2.4–2.5, §3, §4; §7 G1b rows). Analytic/reference values; golden M1 checks
// live in em_golden.test.ts.
import { describe, it, expect } from 'vitest';
import { abs, abs2, cx, div, exp, mul, sqrt, sub, add, scale } from '../src/em/complex';
import { C0, interfaceR, layeredGamma } from '../src/em/fresnel';
import { MaterialLibrary, type MaterialsFile } from '../src/em/materials';
import { MATERIALS } from '../src/em/library';
import { evalPrimitive, evalPrimitiveParent, effectiveRcs, type PrimitiveSpec } from '../src/em/primitives';
import { primitiveSample, Synthesizer, swerlingLabelIndex, type PointScatterer } from '../src/sim/synth';
import { PRESETS, defaultSettings, derive, type SimSettings } from '../src/config/radar';
import { Engine } from '../src/engine/engine';
import { defaultTarget } from '../src/sim/targets';
import { defaultImpairments } from '../src/sim/impairments';
import type { Axes, Vec3 } from '../src/em/vec';
import materialsJson from '../../shared/materials.json';

const dB = (x: number) => 10 * Math.log10(x);
const D2R = Math.PI / 180;
const GHz = 1e9;
const H: Vec3 = [1, 0, 0];

describe('complex.ts', () => {
  it('principal sqrt incl. Im = ±0 on the branch cut, and the elementary operations', () => {
    expect(sqrt(cx(4))).toEqual({ re: 2, im: 0 });
    const a = sqrt(cx(-4, -0));
    expect(a.re).toBe(0);
    expect(a.im).toBe(2); // sgn(−0) = +1 (§1.10, golden csqrt)
    expect(sqrt(cx(-4, 0)).im).toBe(2);
    const z = cx(-3.7, -1e-9);
    const r = sqrt(z);
    expect(r.im).toBeLessThan(0);
    const back = mul(r, r);
    expect(abs(sub(back, z))).toBeLessThan(1e-15);
    const w = cx(0.3, -2.2);
    expect(abs(sub(mul(div(w, cx(1.5, 0.7)), cx(1.5, 0.7)), w))).toBeLessThan(1e-15);
    expect(abs(sub(exp(cx(0, Math.PI)), cx(-1)))).toBeLessThan(1e-15);
  });
});

describe('materials + Fresnel (S8 R2 reference values)', () => {
  const L = MATERIALS;
  const g0 = (id: string, f: number, perp = false) => L.gamma(id, f, 0, perp);
  it('library loads shared/materials.json with every §3.2 entry', () => {
    for (const id of ['pec', 'aluminium', 'steel', 'paint_steel', 'pp_bumper', 'abs', 'abs_2mm', 'cfrp', 'skin', 'bird_body', 'feathers', 'concrete', 'glass', 'asphalt', 'grass_dry', 'grass_wet', 'rubber', 'air'])
      expect(L.has(id), id).toBe(true);
    const gp = L.gammaN('pec', 77 * GHz, 0.3);
    expect([gp.te.re, gp.te.im, gp.tm.re, gp.tm.im].map((v) => v + 0)).toEqual([1, 0, 1, 0]);
  });
  it('ABS half-space 77 GHz normal: |Γ|² = −12.5992 dB; skin 60 GHz |Γ|² = 0.37759', () => {
    expect(dB(abs2(g0('abs', 77 * GHz).te))).toBeCloseTo(-12.5992, 3);
    expect(abs2(g0('skin', 60 * GHz).te)).toBeCloseTo(0.37759, 5);
    // normal incidence: Γ̃_TE = Γ̃_TM
    const n = L.gammaN('skin', 60 * GHz, 0);
    expect(abs(sub(n.te, n.tm))).toBeLessThan(1e-15);
  });
  it('skin 77 GHz: TM (Brewster-like) minimum at 73.0°, |Γ_TM| = 0.2209', () => {
    let best = 1e9,
      th = 0;
    for (let d = 60; d <= 85; d += 0.001) {
      const v = abs(L.gamma('skin', 77 * GHz, d * D2R).tm);
      if (v < best) [best, th] = [v, d];
    }
    expect(Math.abs(th - 73.0)).toBeLessThan(0.05);
    expect(best).toBeCloseTo(0.2209, 4);
  });
  it('asphalt 77 GHz θ0 = 80°: |Γ_TE| = 0.792, |Γ_TM| = 0.458', () => {
    const g = L.gamma('asphalt', 77 * GHz, 80 * D2R);
    expect(abs(g.te)).toBeCloseTo(0.792, 3);
    expect(abs(g.tm)).toBeCloseTo(0.458, 3);
  });
  it('slabs: abs 1.5 mm @60 GHz −26.157 dB, abs_2mm @77 GHz −8.066 dB, layered = Airy form', () => {
    const lib = new MaterialLibrary({
      materials: [...(materialsJson as unknown as MaterialsFile).materials, { id: 'abs15', model: { type: 'layered', layers: [{ material: 'abs', thickness: 0.0015 }], backing: 'air' } }],
    });
    expect(dB(abs2(lib.gamma('abs15', 60 * GHz, 0).te))).toBeCloseTo(-26.157, 3);
    expect(dB(abs2(g0('abs_2mm', 77 * GHz).te))).toBeCloseTo(-8.066, 3);
    // Airy: Γ = r(1 − P)/(1 − r²P), at oblique incidence, both polarizations
    const eps = cx(2.6, -0.0156),
      d = 0.002,
      f = 60 * GHz,
      th = 0.6;
    const sin2 = Math.sin(th) ** 2;
    const r = interfaceR(cx(1), eps, sin2);
    const kz = sqrt(cx(eps.re - sin2, eps.im));
    const P = exp(mul(cx(0, (-2 * 2 * Math.PI * f * d) / C0), kz));
    const airy = (rr: typeof r.te) => div(mul(rr, sub(cx(1), P)), sub(cx(1), mul(mul(rr, rr), P)));
    const g = layeredGamma([{ eps, thickness: d }], cx(1), f, th);
    expect(abs(sub(g.te, airy(r.te)))).toBeLessThan(1e-14);
    expect(abs(sub(g.tm, airy(r.tm)))).toBeLessThan(1e-14);
  });
  it('CFRP σ∥ −0.142/−0.224/−0.254 dB, σ⊥ −2.016/−3.208/−3.645 dB (24/60/77 GHz)', () => {
    const fs = [24, 60, 77];
    const par = [-0.142, -0.224, -0.254],
      perp = [-2.016, -3.208, -3.645];
    fs.forEach((f, i) => {
      expect(dB(abs2(g0('cfrp', f * GHz).te))).toBeCloseTo(par[i], 3);
      expect(dB(abs2(g0('cfrp', f * GHz, true).te))).toBeCloseTo(perp[i], 3);
    });
    expect(L.isAnisotropic('cfrp')).toBe(true);
  });
  it('model types: alias, table interpolation/clamp, ITU warning, Debye, PEC backing', () => {
    expect(L.eps('bird_body', 60 * GHz)).toEqual(L.eps('skin', 60 * GHz));
    const e = L.eps('skin', 26 * GHz) as { re: number; im: number };
    expect(e.re).toBeCloseTo(18, 12);
    expect(L.eps('skin', 100 * GHz)).toEqual(cx(6.5, -8.9));
    const lib = new MaterialLibrary({
      materials: [
        { id: 'g', model: { type: 'itu', a: 6.31, b: 0, c: 0.0036, d: 1.3394, validGHz: [0.1, 100] } },
        { id: 'w', model: { type: 'debye', epsInf: 4.9, epsS: 80, fRelaxGHz: 20, sigma: 0 } },
        { id: 'thin', model: { type: 'layered', layers: [{ eps: [4, -0.3], thickness: 0 }], backing: 'pec' } },
      ],
    });
    lib.eps('g', 120 * GHz);
    expect(lib.warnings.length).toBe(1);
    const w = lib.eps('w', 20 * GHz) as { re: number; im: number };
    expect(w.re).toBeCloseTo(4.9 + 75.1 / 2, 12);
    expect(w.im).toBeCloseTo(-75.1 / 2, 12);
    // zero-thickness layer over PEC → PEC
    const t = lib.gammaN('thin', 77 * GHz, 0.4);
    expect(abs(sub(t.te, cx(1)))).toBeLessThan(1e-14);
    expect(abs(sub(t.tm, cx(1)))).toBeLessThan(1e-14);
  });
});

const lam = (f: number) => C0 / f;
const ev = (p: PrimitiveSpec, s: Vec3, f: number, et: Vec3 = H, er: Vec3 = et) => evalPrimitive(p, s, f, et, er, MATERIALS);
const rcsDb = (p: PrimitiveSpec, s: Vec3, f: number, et: Vec3 = H, er: Vec3 = et) => dB(effectiveRcs(ev(p, s, f, et, er)));

describe('primitives (S8 reference values)', () => {
  const plate: PrimitiveSpec = { kind: 'plate', a: 0.1, b: 0.1, material: 'pec' };
  it('plate 0.1 × 0.1 m PEC 77 GHz: 19.1855 dBsm, −3.83 dBsm at 5°, first null at 1.1157°', () => {
    const at = (deg: number): Vec3 => [Math.sin(deg * D2R), 0, Math.cos(deg * D2R)];
    expect(rcsDb(plate, at(0), 77 * GHz)).toBeCloseTo(19.1855, 2);
    expect(Math.abs(rcsDb(plate, at(5), 77 * GHz) + 3.83)).toBeLessThan(0.01);
    const nul = Math.asin(lam(77 * GHz) / 0.2);
    // asin(λ/2a) = 1.11545° at λ = c/77 GHz; the doc quotes 1.1157° (rounding, see STATUS parity notes)
    expect(Math.abs(nul / D2R - 1.1157)).toBeLessThan(5e-4);
    expect(ev(plate, [Math.sin(nul), 0, Math.cos(nul)], 77 * GHz).sigma).toBeLessThan(1e-25);
    expect(ev(plate, [Math.sin(nul - 1e-6), 0, Math.cos(nul - 1e-6)], 77 * GHz).sigma).toBeGreaterThan(0);
    // back face invisible unless two-sided
    expect(ev(plate, [0, 0, -1], 77 * GHz).visible).toBe(false);
    expect(ev({ ...plate, twoSided: true }, [0, 0, -1], 77 * GHz).visible).toBe(true);
  });
  it('frequency scaling: trihedral a 4.35 cm −10.1717 / −0.0461 dBsm; sphere a 0.1 −15.03 at both', () => {
    const tri: PrimitiveSpec = { kind: 'trihedral', a: 0.0435, material: 'pec' };
    expect(rcsDb(tri, [0, 0, 1], 24 * GHz)).toBeCloseTo(-10.1717, 3);
    expect(rcsDb(tri, [0, 0, 1], 77 * GHz)).toBeCloseTo(-0.0461, 3);
    const sph: PrimitiveSpec = { kind: 'sphere', r: 0.1, material: 'pec' };
    for (const f of [24, 77]) expect(rcsDb(sph, [0.3, 0.4, Math.sqrt(0.75)], f * GHz)).toBeCloseTo(-15.03, 2);
    // trihedral visibility cone χ < 54.7356°
    const c = (deg: number): Vec3 => [Math.sin(deg * D2R), 0, Math.cos(deg * D2R)];
    expect(ev(tri, c(54.7356 - 1e-6), 77 * GHz).visible).toBe(true);
    expect(ev(tri, c(54.7356 + 1e-6), 77 * GHz).visible).toBe(false);
  });
  it('end-to-end (snr mode): cube power follows σ(fc), trihedral 24 vs 77 GHz Δ = 10.1256 dB', () => {
    const pw = (fGHz: number, prim: PrimitiveSpec) => {
      const cfg = { ...PRESETS.automotive.cfg, fc: fGHz * GHz, nChirps: 4, nSamples: 16 };
      const d = derive(cfg);
      const s: SimSettings = { ...defaultSettings(), noise: false, snrRefDb: 20, refRange: 10 };
      const sy = new Synthesizer(cfg, d);
      const L = d.nVirt * cfg.nChirps * cfg.nSamples;
      const re = new Float64Array(L),
        im = new Float64Array(L);
      sy.synthPoints(re, im, [{ x: 0, y: 20, z: 0, vx: 0, vy: 0, vz: 0, rcs: 0, phase0: 0, prim: { ...prim, axes: [[1, 0, 0], [0, 0, 1], [0, -1, 0]] } }], s, true);
      return dB((re[5] ** 2 + im[5] ** 2) / (Math.pow(10, 20 / 10) * Math.pow(10 / 20, 4)));
    };
    const tri: PrimitiveSpec = { kind: 'trihedral', a: 0.0435, material: 'pec' };
    // the sample sits at the phase centre (vertex): R differs from 20 m by nothing (q = 0)
    expect(pw(24, tri)).toBeCloseTo(-10.1717, 3);
    expect(pw(77, tri)).toBeCloseTo(-0.0461, 3);
    expect(pw(24, tri) - pw(77, tri)).toBeCloseTo(-10.1256, 3);
    // sphere: same σ at both frequencies (range law uses the phase centre at R − a)
    const sph: PrimitiveSpec = { kind: 'sphere', r: 0.1, material: 'pec' };
    const corr = 40 * Math.log10(20 / 19.9);
    expect(pw(24, sph) - corr).toBeCloseTo(-15.03, 2);
    expect(pw(77, sph) - corr).toBeCloseTo(-15.03, 2);
  });
  it('blade 0.12 × 0.015, re 1 mm: face-on 4.2909 / −5.8346 dBsm, edge-on −17.5921 dBsm, cfrp − abs_2mm = 7.81 dB', () => {
    const b: PrimitiveSpec = { kind: 'blade', l: 0.12, w: 0.015, re: 0.001, twoSided: true, material: 'pec' };
    expect(Math.abs(rcsDb(b, [0, 0, 1], 77 * GHz) - 4.2909)).toBeLessThan(0.05);
    expect(Math.abs(rcsDb(b, [0, 0, 1], 24 * GHz) + 5.8346)).toBeLessThan(0.05);
    const edge = ev(b, [0, 1, 0], 77 * GHz);
    expect(edge.term).toBe('wire');
    expect(Math.abs(dB(effectiveRcs(edge)) + 17.5921)).toBeLessThan(0.05);
    const cf = rcsDb({ ...b, material: 'cfrp' }, [0, 0, 1], 77 * GHz),
      ab = rcsDb({ ...b, material: 'abs_2mm' }, [0, 0, 1], 77 * GHz);
    expect(Math.abs(cf - ab - 7.81)).toBeLessThan(0.05);
    expect(cf - 4.2909).toBeCloseTo(-0.254, 2);
  });
  it('wire L 0.12 m, rw 1 mm, 77 GHz: −17.5921 dBsm; polarization cos⁴ law', () => {
    const w: PrimitiveSpec = { kind: 'wire', L: 0.12, rw: 0.001, material: 'pec' };
    expect(rcsDb(w, [0, 1, 0], 77 * GHz)).toBeCloseTo(-17.5921, 3);
    const e45: Vec3 = [Math.SQRT1_2, 0, Math.SQRT1_2];
    expect(effectiveRcs(ev(w, [0, 1, 0], 77 * GHz, e45)) / effectiveRcs(ev(w, [0, 1, 0], 77 * GHz))).toBeCloseTo(0.25, 12);
    expect(effectiveRcs(ev(w, [0, 1, 0], 77 * GHz, [0, 0, 1]))).toBeLessThan(1e-30);
  });
  it('ellipsoid σ and phase centre; cylinder broadside; curvedPanel specular region', () => {
    const e: PrimitiveSpec = { kind: 'ellipsoid', a1: 0.1, a2: 0.2, a3: 0.3 };
    const r = ev(e, [0, 0, 1], 77 * GHz);
    expect(r.sigma).toBeCloseTo((Math.PI * 0.01 * 0.04) / 0.09, 14); // π a1²a2²/a3²
    expect(r.q).toEqual([0, 0, 0.3]);
    const cyl = ev({ kind: 'cylinder', ra: 0.05, L: 0.2 }, [0, 0, 1], 77 * GHz);
    expect(cyl.sigma).toBeCloseTo(((2 * Math.PI) / lam(77 * GHz)) * 0.05 * 0.04, 12);
    expect(cyl.q).toEqual([0, 0, 0.05]);
    expect(ev({ kind: 'cylinder', ra: 0.05, L: 0.2 }, [1, 0, 0], 77 * GHz).visible).toBe(false);
    const cp: PrimitiveSpec = { kind: 'curvedPanel', a: 1.7, b: 0.6, rho1: 3, rho2: 1.5, material: 'pec' };
    expect(ev(cp, [0, 0, 1], 77 * GHz).sigma).toBeCloseTo(Math.PI * 4.5, 12);
    // inside the specular cone the σ is flat, the phase centre slides to the specular point
    const s: Vec3 = [Math.sin(0.1), 0, Math.cos(0.1)];
    const c2 = ev(cp, s, 77 * GHz);
    expect(c2.sigma).toBeCloseTo(Math.PI * 4.5, 12);
    expect(c2.q[0]).toBeCloseTo(3 * Math.sin(0.1), 14);
    expect(abs(sub(c2.m, cx(1)))).toBeLessThan(1e-12); // PEC, n̂_s = ŝ
    // outside it the taper falls off
    const far = ev(cp, [Math.sin(0.6), 0, Math.cos(0.6)], 77 * GHz);
    expect(far.sigma).toBeLessThan(1e-3 * Math.PI * 4.5);
  });
  it('legacy iso / line: σ0 and σ0·sinc²(k·seg·ŝ), m = 1', () => {
    expect(ev({ kind: 'iso', rcs: 2.5 }, [0.6, 0.8, 0], 24 * GHz).sigma).toBe(2.5);
    const k = (2 * Math.PI) / lam(24 * GHz);
    const x = k * 0.1 * 0.6;
    expect(ev({ kind: 'line', rcs: 2, seg: [0.1, 0, 0] }, [0.6, 0.8, 0], 24 * GHz).sigma).toBeCloseTo(2 * (Math.sin(x) / x) ** 2, 14);
  });
});

describe('polarization (S8 R6/F8)', () => {
  // radar on −y of the primitive: ŝ_W = (0, −1, 0); bisector/symmetry axis ê3 towards the radar, rolled about it
  const rolled = (deg: number): Axes => {
    const c = Math.cos(deg * D2R),
      s = Math.sin(deg * D2R);
    return [
      [c, 0, s],
      [-s, 0, c],
      [0, -1, 0],
    ];
  };
  const sW: Vec3 = [0, -1, 0];
  const pol = { tx: H, rx: H };
  it('dihedral 0.1 × 0.1 PEC 77 GHz H co-pol, roll 0/22.5/45°: 22.20 / 19.19 dBsm / null', () => {
    const r = (deg: number) => dB(effectiveRcs(evalPrimitiveParent({ kind: 'dihedral', a: 0.1, b: 0.1, material: 'pec', axes: rolled(deg) }, sW, 77 * GHz, pol, MATERIALS)));
    expect(r(0)).toBeCloseTo(22.2, 2);
    expect(r(22.5)).toBeCloseTo(19.19, 2);
    expect(r(45)).toBeLessThan(22.2 - 100);
    // PEC: m = −cos 2α
    const m = evalPrimitiveParent({ kind: 'dihedral', a: 0.1, b: 0.1, material: 'pec', axes: rolled(30) }, sW, 77 * GHz, pol, MATERIALS).m;
    expect(m.re).toBeCloseTo(-Math.cos(60 * D2R), 14);
  });
  it('trihedral is roll-invariant (PEC and dielectric)', () => {
    for (const material of ['pec', 'abs', 'skin']) {
      const ref = effectiveRcs(evalPrimitiveParent({ kind: 'trihedral', a: 0.05, material, axes: rolled(0) }, sW, 77 * GHz, pol, MATERIALS));
      for (const deg of [10, 22.5, 45, 77])
        expect(Math.abs(effectiveRcs(evalPrimitiveParent({ kind: 'trihedral', a: 0.05, material, axes: rolled(deg) }, sW, 77 * GHz, pol, MATERIALS)) / ref - 1)).toBeLessThan(1e-12);
    }
  });
  it('single bounce: PEC co-pol m = 1, cross-pol 0; dielectric normal incidence m = Γ̃', () => {
    const s: Vec3 = [0, 0, 1];
    expect(ev({ kind: 'sphere', r: 0.1 }, s, 77 * GHz).m).toEqual(cx(1));
    expect(abs(ev({ kind: 'sphere', r: 0.1 }, s, 77 * GHz, H, [0, 1, 0]).m)).toBeLessThan(1e-15);
    const m = ev({ kind: 'plate', a: 0.1, b: 0.1, material: 'abs' }, s, 77 * GHz).m;
    expect(abs(sub(m, MATERIALS.gammaN('abs', 77 * GHz, 0).te))).toBeLessThan(1e-15);
  });
  it('two PEC spheres 0.3 m apart: σ_tot = |√σ1 + √σ2·e^{j2kΔ}|² over yaw 0..90°', () => {
    const f = 77 * GHz,
      k = (2 * Math.PI) / lam(f),
      a = 0.05,
      R0 = 40;
    const pol0 = { tx: H, rx: H };
    for (let yaw = 0; yaw <= 90; yaw += 7.5) {
      const c = Math.cos(yaw * D2R),
        s = Math.sin(yaw * D2R);
      // body x axis rotated by yaw (clockwise from +y): R_WB·(1,0,0) = (cos ψ, −sin ψ, 0)
      const ctr = [
        [0.15 * c, R0 - 0.15 * s, 0],
        [-0.15 * c, R0 + 0.15 * s, 0],
      ];
      let tot = cx(0);
      for (const p of ctr) {
        const smp = primitiveSample({ kind: 'sphere', r: a, material: 'pec' }, p[0], p[1], p[2], f, pol0, MATERIALS)!;
        const Ri = Math.hypot(...smp.pos);
        tot = add(tot, mul(cx(smp.ampRe, smp.ampIm), exp(cx(0, -2 * k * Ri))));
      }
      const ref = Math.hypot(...ctr[0]) - a;
      const sig = abs2(tot);
      const d = Math.hypot(...ctr[1]) - Math.hypot(...ctr[0]);
      const ana = abs2(add(cx(Math.sqrt(Math.PI * a * a)), scale(exp(cx(0, -2 * k * d)), Math.sqrt(Math.PI * a * a))));
      expect(Math.abs(sig / ana - 1), `yaw ${yaw}`).toBeLessThan(1e-9);
      expect(ref).toBeGreaterThan(0);
    }
  });
});

describe('Swerling per label (3d.md §4)', () => {
  it('label index: ascending labels, default = own index', () => {
    expect(Array.from(swerlingLabelIndex([{ label: 7 }, { label: 2 }, { label: 7 }]).index)).toEqual([1, 0, 1]);
    expect(swerlingLabelIndex([{}, {}, {}]).nLabels).toBe(3);
  });
  it('SW2/SW4 are rejected', () => {
    const s: SimSettings = { ...defaultSettings(), noise: false, imp: { ...defaultImpairments(), swerling: 2 as never } };
    const e = new Engine(PRESETS.automotive.cfg, s, [defaultTarget('point', 1)]);
    expect(() => e.prepareFrameImpairments()).toThrow(/removed/);
  });
  it('Doppler coherence: SW1 and SW3, point 20 m at 5 m/s, Doppler peak ±1 bin ≥ 90 % of the range-bin energy (50 frames)', () => {
    for (const sw of [1, 3] as const) {
      const cfg = PRESETS.automotive.cfg;
      const s: SimSettings = { ...defaultSettings(), noise: false, mti: false, imp: { ...defaultImpairments(), swerling: sw } };
      const e = new Engine(cfg, s, []);
      e.points = [{ x: 0, y: 20, z: 0, vx: 0, vy: 5, vz: 0, rcs: 1, phase0: 0 }];
      const M = cfg.nChirps,
        nR = e.d.nRangeBins;
      for (let fr = 0; fr < 50; fr++) {
        e.frame = fr;
        e.synthesizeAndTransform(false);
        let best = 0,
          br = 0;
        for (let i = 0; i < nR * M; i++) if (e.P[i] > best) [best, br] = [e.P[i], Math.floor(i / M)];
        const row = e.P.subarray(br * M, br * M + M);
        let tot = 0,
          pk = 0,
          pd = 0;
        for (let j = 0; j < M; j++) {
          tot += row[j];
          if (row[j] > row[pd]) pd = j;
        }
        for (let j = -1; j <= 1; j++) pk += row[(pd + j + M) % M];
        expect(pk / tot).toBeGreaterThanOrEqual(0.9);
      }
    }
  });
  it('per-target gain: one gain shared by all scatterers of a target; |g|² exponential (KS, 2000 frames)', () => {
    const cfg = { ...PRESETS.automotive.cfg, nChirps: 8, nSamples: 32 };
    const d = derive(cfg);
    const s: SimSettings = { ...defaultSettings(), noise: false };
    const car = defaultTarget('car', 1);
    const sy = new Synthesizer(cfg, d);
    const L = d.nVirt * cfg.nChirps * cfg.nSamples;
    const r0 = new Float64Array(L),
      i0 = new Float64Array(L),
      r1 = new Float64Array(L),
      i1 = new Float64Array(L);
    sy.synthTargets(r0, i0, [car], 0, s, true);
    const gr = 0.7,
      gi = -0.9;
    sy.setSwerlingGains(Float64Array.from([gr, gi]));
    sy.synthTargets(r1, i1, [car], 0, s, true);
    let err = 0,
      mx = 0;
    for (let i = 0; i < L; i++) {
      err = Math.max(err, Math.hypot(r1[i] - (gr * r0[i] - gi * i0[i]), i1[i] - (gr * i0[i] + gi * r0[i])));
      mx = Math.max(mx, Math.hypot(r0[i], i0[i]));
    }
    expect(err).toBeLessThan(1e-12 * mx * 11);
    // engine draws exactly one gain per target per frame
    const e = new Engine(cfg, { ...s, imp: { ...defaultImpairments(), swerling: 1 } }, [car, defaultTarget('pedestrian', 2)]);
    const pw: number[] = [];
    for (let fr = 0; fr < 2000; fr++) {
      e.frame = fr;
      e.prepareFrameImpairments();
      const g = (e as unknown as { swBuf: Float64Array }).swBuf;
      expect(g.length).toBe(4);
      pw.push(g[0] * g[0] + g[1] * g[1]);
    }
    pw.sort((a, b) => a - b);
    let D = 0;
    pw.forEach((x, i) => {
      const F = 1 - Math.exp(-x);
      D = Math.max(D, Math.abs(F - i / pw.length), Math.abs(F - (i + 1) / pw.length));
    });
    expect(D).toBeLessThan(1.628 / Math.sqrt(pw.length)); // KS p > 0.01
  });
  it('legacy points without labels keep one gain per point (impairments golden semantics)', () => {
    const pts: PointScatterer[] = [
      { x: 0, y: 10, z: 0, vx: 0, vy: 0, vz: 0, rcs: 1, phase0: 0 },
      { x: 1, y: 12, z: 0, vx: 0, vy: 0, vz: 0, rcs: 1, phase0: 0, label: 5 },
    ];
    expect(swerlingLabelIndex(pts).nLabels).toBe(2);
  });
});
