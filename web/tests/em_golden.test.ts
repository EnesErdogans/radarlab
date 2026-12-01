// Golden M1 (python reference): golden/materials.json and golden/primitives.json, §6.5 tolerances
// (relative 1e-12, absolute 1e-15). Skipped until the files exist.
import { describe, it, expect } from 'vitest';
import { existsSync, readFileSync } from 'node:fs';
import { join, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';
import { type Complex, cx, sqrt } from '../src/em/complex';
import { MaterialLibrary, type MaterialsFile } from '../src/em/materials';
import { layeredGamma } from '../src/em/fresnel';
import { evalPrimitive, type PrimitiveSpec } from '../src/em/primitives';
import { type Axes, type Vec3, IDENTITY_AXES, toLocal } from '../src/em/vec';
import sharedMaterials from '../../shared/materials.json';

// eslint-disable-next-line @typescript-eslint/no-explicit-any
type Json = any;
const dir = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'golden');
const load = (f: string): Json | null => (existsSync(join(dir, f)) ? JSON.parse(readFileSync(join(dir, f), 'utf8')) : null);
const D2R = Math.PI / 180;

function close(a: number, b: number, rel: number, abs: number): boolean {
  return Math.abs(a - b) <= Math.max(abs, rel * Math.abs(b));
}
/** Complex compare: error relative to |b| (componentwise for tiny parts via abs). */
function cclose(a: Complex, b: [number, number], rel: number, abs: number): boolean {
  const e = Math.hypot(a.re - b[0], a.im - b[1]);
  return e <= Math.max(abs, rel * Math.hypot(b[0], b[1]));
}

const mg = load('materials.json');
describe.skipIf(!mg)('golden materials.json (M1)', () => {
  const T = mg?.tolerances ?? {};
  const rel = T.rel ?? 1e-12,
    ab = T.abs ?? 1e-15;
  it('embedded library equals shared/materials.json', () => {
    expect(mg.library).toEqual(sharedMaterials);
  });
  it('complex principal sqrt', () => {
    for (const c of mg.csqrt) {
      const r = sqrt(cx(c.z[0], c.z[1]));
      expect(cclose(r, c.sqrt, rel, ab), `sqrt(${c.z}) = ${r.re},${r.im} vs ${c.sqrt}`).toBe(true);
    }
  });
  it('ε and raw / normalized Γ for every material × f × θ0 (+ extra models)', () => {
    const extra = (mg.extraModels ?? []).map((e: Json) => e.material);
    const lib = new MaterialLibrary({ materials: [...(mg.library as MaterialsFile).materials, ...extra] });
    let n = 0,
      worst = 0;
    for (const m of [...mg.materials, ...(mg.extraModels ?? [])]) {
      for (const row of m.rows) {
        const f = row.fGHz * 1e9;
        if (row.eps) {
          const e = lib.eps(m.id, f) as Complex;
          expect(cclose(e, row.eps, rel, ab), `${m.id} ε @${row.fGHz}`).toBe(true);
        }
        if (row.epsPerp) expect(cclose(lib.eps(m.id, f, true) as Complex, row.epsPerp, rel, ab), `${m.id} ε⊥`).toBe(true);
        for (const a of row.angles) {
          const th = a.thetaDeg * D2R;
          const g = lib.gamma(m.id, f, th),
            gn = lib.gammaN(m.id, f, th);
          const chk = (v: Complex, ref: [number, number], what: string) => {
            n++;
            worst = Math.max(worst, Math.hypot(v.re - ref[0], v.im - ref[1]) / Math.max(1e-300, Math.hypot(ref[0], ref[1])));
            expect(cclose(v, ref, rel, ab), `${m.id} ${what} @${row.fGHz} GHz ${a.thetaDeg}°: ${v.re},${v.im} vs ${ref}`).toBe(true);
          };
          chk(g.te, a.gammaTE, 'Γ_TE');
          chk(g.tm, a.gammaTM, 'Γ_TM');
          chk(gn.te, a.gammaTildeTE, 'Γ̃_TE');
          chk(gn.tm, a.gammaTildeTM, 'Γ̃_TM');
          if (a.gammaPerpTE) {
            const gp = lib.gamma(m.id, f, th, true);
            chk(gp.te, a.gammaPerpTE, 'Γ⊥_TE');
            chk(gp.tm, a.gammaPerpTM, 'Γ⊥_TM');
          }
        }
      }
    }
    expect(n).toBeGreaterThan(300);
    expect(worst).toBeLessThan(rel);
  });
  it('slab (Airy) case and S8 R2 reference numbers', () => {
    const sl = mg.slab;
    const g = layeredGamma([{ eps: cx(sl.eps[0], sl.eps[1]), thickness: sl.thickness }], cx(1), sl.fGHz * 1e9, sl.thetaDeg * D2R);
    expect(cclose(g.te, sl.gammaTE, rel, ab)).toBe(true);
    expect(cclose(g.tm, sl.gammaTM, rel, ab)).toBe(true);
    const lib = new MaterialLibrary(mg.library as MaterialsFile);
    const R = mg.references;
    const dB = (c: Complex) => 10 * Math.log10(c.re * c.re + c.im * c.im);
    expect(dB(lib.gamma('abs', 77e9, 0).te)).toBeCloseTo(R.absHalfSpace77NormalDb, 10);
    expect(dB(lib.gamma('abs_2mm', 77e9, 0).te)).toBeCloseTo(R.abs2mm77Db, 10);
    const [lo, hi, st] = R.skin77TmMinimum.gridDeg;
    let best = 9,
      th = 0;
    for (let i = 0; lo + i * st <= hi + 1e-9; i++) {
      const d = lo + i * st;
      const v = Math.hypot(lib.gamma('skin', 77e9, d * D2R).tm.re, lib.gamma('skin', 77e9, d * D2R).tm.im);
      if (v < best) [best, th] = [v, d];
    }
    expect(th).toBeCloseTo(R.skin77TmMinimum.thetaDeg, 9);
    expect(best).toBeCloseTo(R.skin77TmMinimum.absGammaTM, 12);
  });
});

const pg = load('primitives.json');
describe.skipIf(!pg)('golden primitives.json (M1)', () => {
  const T = pg?.tolerances ?? {};
  const rel = T.rel ?? 1e-12,
    ab = T.abs ?? 1e-15;
  const lib = new MaterialLibrary(sharedMaterials as unknown as MaterialsFile);
  it('σ, m, q, V for every kind × aspect × frequency × HH/VV/HV', () => {
    const bad: string[] = [];
    for (const c of pg.cases) {
      const spec = pg.specs[c.label] as PrimitiveSpec;
      const ax = (spec.axes ?? IDENTITY_AXES) as Axes;
      const s = toLocal(ax, c.s as Vec3),
        et = toLocal(ax, c.eTx as Vec3),
        er = toLocal(ax, c.eRx as Vec3);
      const r = evalPrimitive(spec, s, c.fGHz * 1e9, et, er, lib);
      const tag = `${c.label} ${c.fGHz} GHz ${c.pol} s=${c.s}`;
      if (r.visible !== c.visible) bad.push(`${tag}: visible ${r.visible}`);
      if (!close(r.sigma, c.sigma, rel, ab)) bad.push(`${tag}: σ ${r.sigma} vs ${c.sigma}`);
      if (!cclose(r.m, c.m, rel, ab)) bad.push(`${tag}: m ${r.m.re},${r.m.im} vs ${c.m}`);
      for (let i = 0; i < 3; i++) if (!close(r.q[i], c.q[i], rel, ab)) bad.push(`${tag}: q ${r.q} vs ${c.q}`);
      if (c.term && r.term !== c.term) bad.push(`${tag}: term ${r.term} vs ${c.term}`);
    }
    expect(bad.slice(0, 20), `${bad.length} mismatches`).toEqual([]);
    expect(pg.cases.length).toBeGreaterThan(500);
  });
  it('reference dB values (S8)', () => {
    const R = pg.references;
    const k = (deg: number): Vec3 => [Math.sin(deg * D2R), 0, Math.cos(deg * D2R)];
    const H: Vec3 = [1, 0, 0];
    const db = (p: PrimitiveSpec, s: Vec3, f: number) => {
      const r = evalPrimitive(p, s, f * 1e9, H, H, lib);
      return 10 * Math.log10(r.sigma * (r.m.re ** 2 + r.m.im ** 2));
    };
    const tol = 1e-9;
    expect(db({ kind: 'plate', a: 0.1, b: 0.1, material: 'pec' }, k(0), 77)).toBeCloseTo(R.plate77Db[0], 9);
    expect(db({ kind: 'plate', a: 0.1, b: 0.1, material: 'pec' }, k(5), 77)).toBeCloseTo(R.plate77Db[1], 9);
    expect(Math.abs(Math.asin(299792458 / 77e9 / 0.2) / D2R - R.plateFirstNullDeg)).toBeLessThan(tol);
    expect(db({ kind: 'trihedral', a: 0.0435 }, [0, 0, 1], 24)).toBeCloseTo(R.trihedral4p35cmDb[0], 9);
    expect(db({ kind: 'trihedral', a: 0.0435 }, [0, 0, 1], 77)).toBeCloseTo(R.trihedral4p35cmDb[1], 9);
    const bl: PrimitiveSpec = { kind: 'blade', l: 0.12, w: 0.015, re: 0.001, twoSided: true };
    expect(db(bl, [0, 0, 1], 77)).toBeCloseTo(R.bladeFaceOnDb[0], 9);
    expect(db(bl, [0, 0, 1], 24)).toBeCloseTo(R.bladeFaceOnDb[1], 9);
    expect(db(bl, [0, 1, 0], 77)).toBeCloseTo(R.bladeEdgeOn77Db, 9);
    expect(db({ ...bl, material: 'cfrp' }, [0, 0, 1], 77) - db({ ...bl, material: 'abs_2mm' }, [0, 0, 1], 77)).toBeCloseTo(R.bladeCfrpMinusAbs2mm77Db, 9);
    expect(db({ kind: 'dihedral', a: 0.1, b: 0.1 }, [0, 0, 1], 77)).toBeCloseTo(R.dihedralRollDb[0], 9);
  });
});
