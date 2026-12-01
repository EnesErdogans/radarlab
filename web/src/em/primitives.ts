// Scattering primitives (docs/design/3d.md §2.4): σ_PEC(ŝ, λ), visibility V(ŝ), phase-centre offset q
// (local) and the material/polarization factor m (§2.5). ŝ is the unit vector from the primitive's
// reference point to the radar, in the primitive's local axes (ê1, ê2, ê3 = n̂). k = 2π/λ_c.

import { type Complex, ONE, ZERO, abs, scale } from './complex';
import type { MaterialLibrary } from './materials';
import { C0 } from './fresnel';
import { type MaterialCtx, PEC_CTX, dihedralFactor, singleBounce, trihedralFactor, wireFactor } from './polarization';
import { type Axes, type Vec3, IDENTITY_AXES, cross, dot, norm, normalize, toLocal } from './vec';

export type PrimitiveKind = 'iso' | 'line' | 'ellipsoid' | 'sphere' | 'plate' | 'curvedPanel' | 'cylinder' | 'wire' | 'blade' | 'dihedral' | 'trihedral';
export const PRIMITIVE_KINDS: PrimitiveKind[] = ['iso', 'line', 'ellipsoid', 'sphere', 'plate', 'curvedPanel', 'cylinder', 'wire', 'blade', 'dihedral', 'trihedral'];

export interface PrimitiveSpec {
  kind: PrimitiveKind;
  /** Reference point (parent frame). */
  c?: Vec3;
  /** Rows ê1, ê2, ê3 in the parent frame (orthonormal). */
  axes?: Axes;
  material?: string;
  twoSided?: boolean;
  host?: number | null;
  /** Fibre axis (local) of anisotropic materials, default ê1. */
  fibreAxis?: Vec3;
  // dims (see the §2.4 table)
  rcs?: number; // iso, line
  seg?: Vec3; // line (local vector)
  a1?: number; // ellipsoid semi-axes
  a2?: number;
  a3?: number;
  r?: number; // sphere radius
  a?: number; // plate / curvedPanel / dihedral / trihedral
  b?: number;
  rho1?: number; // curvedPanel radii
  rho2?: number;
  ra?: number; // cylinder radius
  L?: number; // cylinder / wire length
  rw?: number; // wire radius
  l?: number; // blade length ℓ
  w?: number; // blade chord
  re?: number; // blade edge radius
  // Python-style aliases (golden primitives.json): sphere/cylinder/wire `radius`, `length`,
  // ellipsoid `semiAxes`, blade `length`/`chord`/`edgeRadius`.
  radius?: number;
  length?: number;
  semiAxes?: Vec3;
  chord?: number;
  edgeRadius?: number;
}

/** Map the Python-style dimension names onto the canonical TS fields. */
export function normalizeSpec(p: PrimitiveSpec): PrimitiveSpec {
  const q: PrimitiveSpec = { ...p };
  switch (p.kind) {
    case 'sphere':
      q.r ??= p.radius;
      break;
    case 'ellipsoid':
      if (p.semiAxes) [q.a1, q.a2, q.a3] = p.semiAxes;
      break;
    case 'cylinder':
      q.ra ??= p.radius;
      q.L ??= p.length;
      break;
    case 'wire':
      q.rw ??= p.radius;
      q.L ??= p.length;
      break;
    case 'blade':
      q.l ??= p.length;
      q.w ??= p.chord;
      q.re ??= p.edgeRadius;
      break;
  }
  return q;
}

export interface PrimitiveResponse {
  /** σ_PEC [m²] (before rcsScaleDb). */
  sigma: number;
  /** Material/polarization factor (PEC co-pol = 1). */
  m: Complex;
  /** Phase-centre offset (local). */
  q: Vec3;
  visible: boolean;
  /** Blade only: which term dominated. */
  term?: 'plate' | 'wire';
  /**
   * Sign (±1) of the sinc product inside σ_PEC (G1 convention, same as Python `po_sign`): the PO amplitude is
   * sgn·√σ·m. line sinc(k·seg·ŝ); plate sinc(k·a·s1)·sinc(k·b·s2); cylinder/wire sinc(k·L·s1); dihedral
   * sinc(k·a·s1); blade: the chosen term; every other kind +1. Without it a blade return is |sinc| instead of the
   * uniform-line integral, and the rotor spectrum spreads beyond the tip speed.
   */
  sgn?: number;
}
/** PO_OPTIONS.signedLobes = false reproduces the unsigned 3d.md §2.6 text (experiments only). */
export const PO_OPTIONS = { signedLobes: true };
const sgnOf = (x: number): number => (x < 0 ? -1 : 1);

export interface Polarization {
  tx: Vec3;
  rx: Vec3;
}
export const DEFAULT_POLARIZATION: Polarization = { tx: [1, 0, 0], rx: [1, 0, 0] };

export const TRIHEDRAL_Q = 11.1434;
export const TRIHEDRAL_CHI_MAX = (54.7356 * Math.PI) / 180;

export function sinc(x: number): number {
  return Math.abs(x) < 1e-12 ? 1 : Math.sin(x) / x;
}

const Z3: Vec3 = [0, 0, 0];

function need(v: number | undefined, kind: string, name: string): number {
  if (v === undefined || !Number.isFinite(v)) throw new Error(`primitive '${kind}': missing dimension '${name}'`);
  return v;
}

/** Material context (Γ̃ at the primitive's frequency) for a material id; undefined/pec → PEC. */
export function materialCtx(lib: MaterialLibrary | null, id: string | undefined, fHz: number, fibre: Vec3 = [1, 0, 0]): MaterialCtx {
  if (!id || !lib) return PEC_CTX;
  const model = lib.model(id);
  if (model.type === 'pec') return PEC_CTX;
  return { gamma: (theta, perp) => lib.gammaN(id, fHz, theta, perp), anisotropic: lib.isAnisotropic(id), fibre };
}

const plateSigma = (a: number, b: number, s: Vec3, k: number, lambda: number): number => {
  const ab = (a * b) / lambda;
  const g1 = sinc(k * a * s[0]),
    g2 = sinc(k * b * s[1]);
  return 4 * Math.PI * ab * ab * s[2] * s[2] * g1 * g1 * g2 * g2;
};

const wireSigma = (L: number, rw: number, s1: number, k: number, lambda: number): number => {
  const ln = Math.log(lambda / (1.78 * Math.PI * rw));
  const g = sinc(k * L * s1);
  return ((Math.PI * L * L) / ((Math.PI / 2) ** 2 + ln * ln)) * g * g;
};

/** Angle between unit vectors (atan2 form, accurate near 0 and π). */
const angleBetween = (u: Vec3, v: Vec3): number => Math.atan2(norm(cross(u, v)), dot(u, v));

/**
 * Evaluate a primitive for the local direction-to-radar ŝ at frequency fHz with local
 * polarization unit vectors et, er (they are projected onto the wavefront plane here).
 */
export function evalPrimitive(p0: PrimitiveSpec, s: Vec3, fHz: number, et: Vec3, er: Vec3, lib: MaterialLibrary | null): PrimitiveResponse {
  const p = p0.radius !== undefined || p0.length !== undefined || p0.semiAxes || p0.chord !== undefined || p0.edgeRadius !== undefined ? normalizeSpec(p0) : p0;
  const lambda = C0 / fHz;
  const k = (2 * Math.PI) / lambda;
  const [s1, s2, s3] = s;
  const ctx = () => materialCtx(lib, p.material, fHz, p.fibreAxis ?? [1, 0, 0]);
  switch (p.kind) {
    case 'iso':
      return { sigma: need(p.rcs, p.kind, 'rcs'), m: ONE, q: Z3, visible: true };
    case 'line': {
      const sg = p.seg ?? Z3;
      const g = sinc(k * dot(sg, s));
      return { sigma: need(p.rcs, p.kind, 'rcs') * g * g, m: ONE, q: Z3, visible: true, sgn: sgnOf(g) };
    }
    case 'sphere':
    case 'ellipsoid': {
      const a1 = p.kind === 'sphere' ? need(p.r, p.kind, 'r') : need(p.a1, p.kind, 'a1');
      const a2 = p.kind === 'sphere' ? a1 : need(p.a2, p.kind, 'a2');
      const a3 = p.kind === 'sphere' ? a1 : need(p.a3, p.kind, 'a3');
      const d1 = a1 * a1,
        d2 = a2 * a2,
        d3 = a3 * a3;
      const den = d1 * s1 * s1 + d2 * s2 * s2 + d3 * s3 * s3;
      const sigma = (Math.PI * d1 * d2 * d3) / (den * den);
      const rt = Math.sqrt(den);
      const q: Vec3 = [(d1 * s1) / rt, (d2 * s2) / rt, (d3 * s3) / rt];
      // normal incidence at the specular point: n̂ = ŝ, θ_loc = 0
      return { sigma, m: singleBounce(ctx(), s, s, 0, et, er), q, visible: true };
    }
    case 'plate': {
      const a = need(p.a, p.kind, 'a'),
        b = need(p.b, p.kind, 'b');
      const visible = p.twoSided ? s3 !== 0 : s3 > 0;
      if (!visible) return { sigma: 0, m: ZERO, q: Z3, visible: false };
      const n: Vec3 = [0, 0, s3 > 0 ? 1 : -1];
      const theta = Math.acos(Math.min(1, Math.abs(s3)));
      return { sigma: plateSigma(a, b, s, k, lambda), m: singleBounce(ctx(), s, n, theta, et, er), q: Z3, visible: true, sgn: sgnOf(sinc(k * a * s1) * sinc(k * b * s2)) };
    }
    case 'curvedPanel': {
      const a = need(p.a, p.kind, 'a'),
        b = need(p.b, p.kind, 'b'),
        r1 = need(p.rho1, p.kind, 'rho1'),
        r2 = need(p.rho2, p.kind, 'rho2');
      if (!(s3 > 0)) return { sigma: 0, m: ZERO, q: Z3, visible: false };
      const g1 = Math.atan2(s1, s3),
        g2 = Math.atan2(s2, s3);
      const al1 = Math.asin(Math.min(1, a / (2 * r1))),
        al2 = Math.asin(Math.min(1, b / (2 * r2)));
      const de1 = Math.sqrt(lambda / r1),
        de2 = Math.sqrt(lambda / r2);
      const T = (g: number, al: number, de: number): number => {
        const ag = Math.abs(g);
        if (ag <= al) return 1;
        const x = (ag - al) / de;
        const t = 1 + x * x;
        return 1 / (t * t);
      };
      const sigma = Math.PI * r1 * r2 * T(g1, al1, de1) * T(g2, al2, de2);
      const gb1 = Math.max(-al1, Math.min(al1, g1)),
        gb2 = Math.max(-al2, Math.min(al2, g2));
      const q: Vec3 = [r1 * Math.sin(gb1), r2 * Math.sin(gb2), -r1 * (1 - Math.cos(gb1)) - r2 * (1 - Math.cos(gb2))];
      const ns = normalize([Math.sin(gb1), Math.sin(gb2), Math.cos(gb1) * Math.cos(gb2)]);
      const theta = angleBetween(s, ns);
      return { sigma, m: singleBounce(ctx(), s, ns, theta, et, er), q, visible: true };
    }
    case 'cylinder': {
      const ra = need(p.ra, p.kind, 'ra'),
        L = need(p.L, p.kind, 'L');
      if (!(Math.abs(s1) < 1)) return { sigma: 0, m: ZERO, q: Z3, visible: false };
      const g = sinc(k * L * s1);
      const sigma = k * ra * L * L * Math.sqrt(1 - s1 * s1) * g * g;
      const nc = normalize([0, s2, s3]);
      const theta = Math.asin(Math.abs(s1));
      return { sigma, m: singleBounce(ctx(), s, nc, theta, et, er), q: [0, ra * nc[1], ra * nc[2]], visible: true, sgn: sgnOf(g) };
    }
    case 'wire': {
      const L = need(p.L, p.kind, 'L'),
        rw = need(p.rw, p.kind, 'rw');
      return { sigma: wireSigma(L, rw, s1, k, lambda), m: wireFactor(ctx(), s, et, er), q: Z3, visible: true, sgn: sgnOf(sinc(k * L * s1)) };
    }
    case 'blade': {
      const l = need(p.l, p.kind, 'l'),
        w = need(p.w, p.kind, 'w'),
        re = need(p.re, p.kind, 're');
      const c = ctx();
      // plate(ℓ, w) two-sided
      let plate: PrimitiveResponse = { sigma: 0, m: ZERO, q: Z3, visible: true, term: 'plate' };
      if (s3 !== 0) {
        const n: Vec3 = [0, 0, s3 > 0 ? 1 : -1];
        const theta = Math.acos(Math.min(1, Math.abs(s3)));
        plate = { sigma: plateSigma(l, w, s, k, lambda), m: singleBounce(c, s, n, theta, et, er), q: Z3, visible: true, term: 'plate' };
      }
      const wire: PrimitiveResponse = { sigma: wireSigma(l, re, s1, k, lambda), m: wireFactor(c, s, et, er), q: Z3, visible: true, term: 'wire' };
      if (plate.sigma > 0) plate.sgn = sgnOf(sinc(k * l * s1) * sinc(k * w * s2));
      wire.sgn = sgnOf(sinc(k * l * s1));
      return Math.sqrt(plate.sigma) * abs(plate.m) >= Math.sqrt(wire.sigma) * abs(wire.m) ? plate : wire;
    }
    case 'dihedral': {
      const a = need(p.a, p.kind, 'a'),
        b = need(p.b, p.kind, 'b');
      const gamma = Math.atan2(s2, s3);
      if (!(s3 > 0 && Math.abs(gamma) < Math.PI / 4)) return { sigma: 0, m: ZERO, q: Z3, visible: false };
      const g = sinc(k * a * s1);
      const amp = 2 * a * b * Math.cos(Math.PI / 4 + Math.abs(gamma)) * Math.sqrt(1 - s1 * s1);
      const sigma = ((4 * Math.PI) / (lambda * lambda)) * amp * amp * g * g;
      return { sigma, m: dihedralFactor(ctx(), s, gamma, et, er), q: Z3, visible: true, sgn: sgnOf(g) };
    }
    case 'trihedral': {
      const a = need(p.a, p.kind, 'a');
      const chi = Math.acos(Math.max(-1, Math.min(1, s3)));
      if (!(chi < TRIHEDRAL_CHI_MAX)) return { sigma: 0, m: ZERO, q: Z3, visible: false };
      const sigma = ((4 * Math.PI * a ** 4) / (3 * lambda * lambda)) * Math.pow(Math.cos(chi), TRIHEDRAL_Q);
      return { sigma, m: trihedralFactor(ctx(), s, et, er), q: Z3, visible: true };
    }
    default:
      throw new Error(`unknown primitive kind '${(p as PrimitiveSpec).kind}'`);
  }
}

/**
 * Evaluate a primitive given vectors in its parent frame (ŝ and the polarization vectors);
 * returns the response with q in local axes.
 */
export function evalPrimitiveParent(p: PrimitiveSpec, sParent: Vec3, fHz: number, pol: Polarization, lib: MaterialLibrary | null): PrimitiveResponse {
  const ax = p.axes ?? IDENTITY_AXES;
  return evalPrimitive(p, toLocal(ax, sParent), fHz, toLocal(ax, pol.tx), toLocal(ax, pol.rx), lib);
}

/** Complex sample amplitude a = √(σ·10^(rcsScaleDb/10))·m·V (§2.6, before the range law and Swerling). */
export function primitiveAmplitude(r: PrimitiveResponse, rcsScaleDb = 0): Complex {
  if (!r.visible || r.sigma <= 0) return ZERO;
  return scale(r.m, (PO_OPTIONS.signedLobes ? (r.sgn ?? 1) : 1) * Math.sqrt(r.sigma * Math.pow(10, rcsScaleDb / 10)));
}

/** Effective RCS |a|² of a response [m²]. */
export function effectiveRcs(r: PrimitiveResponse, rcsScaleDb = 0): number {
  const a = primitiveAmplitude(r, rcsScaleDb);
  return a.re * a.re + a.im * a.im;
}
