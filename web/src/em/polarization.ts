// Polarization / material factor m (docs/design/3d.md §2.5). All vectors in one frame (primitive-local).
// m is normalized so that a PEC reflector at co-pol gives m = 1 (single bounce).

import { type Complex, ONE, add, mul, neg, powi, scale } from './complex';
import type { Reflection } from './fresnel';
import { type Vec3, cross, dot, norm, normalize, vscale, vsub } from './vec';

/** Normalized reflection coefficients Γ̃(θ) of the primitive's material; perp → σ⊥ (anisotropic). */
export type GammaFn = (theta: number, perp: boolean) => Reflection;

/** Material-reflection context of one primitive. */
export interface MaterialCtx {
  /** null → PEC (Γ̃ ≡ 1). */
  gamma: GammaFn | null;
  anisotropic: boolean;
  /** Fibre axis (local), default ê1. */
  fibre: Vec3;
}

export const PEC_CTX: MaterialCtx = { gamma: null, anisotropic: false, fibre: [1, 0, 0] };

export const TRIHEDRAL_THETA = (54.7356 * Math.PI) / 180;

/** Wavefront-plane projection ê' = normalize(ê − (ê·ŝ)ŝ). */
export function project(e: Vec3, s: Vec3): Vec3 {
  return normalize(vsub(e, vscale(s, dot(e, s))));
}

/** Γ̃_P for polarization direction eP (anisotropic weighting with the fibre axis). */
function gammaP(ctx: MaterialCtx, theta: number, eP: Vec3, which: 'te' | 'tm'): Complex {
  if (!ctx.gamma) return ONE;
  const gPar = ctx.gamma(theta, false)[which];
  if (!ctx.anisotropic) return gPar;
  const c = dot(eP, ctx.fibre);
  const w = c * c;
  const gPerp = ctx.gamma(theta, true)[which];
  return add(scale(gPar, w), scale(gPerp, 1 - w));
}

/**
 * Single bounce (ellipsoid, plate, curvedPanel, cylinder):
 *   ê_TE = normalize(ŝ × n̂) (|ŝ × n̂| > 1e-9, else ê'_t), ê_TM = ê_TE × ŝ,
 *   m = Γ̃_TE(θ)(ê'_r·ê_TE)(ê'_t·ê_TE) + Γ̃_TM(θ)(ê'_r·ê_TM)(ê'_t·ê_TM).
 */
export function singleBounce(ctx: MaterialCtx, s: Vec3, n: Vec3, theta: number, et: Vec3, er: Vec3): Complex {
  const etp = project(et, s),
    erp = project(er, s);
  const x = cross(s, n);
  const eTE = norm(x) > 1e-9 ? normalize(x) : etp;
  const eTM = cross(eTE, s);
  const gte = gammaP(ctx, theta, eTE, 'te'),
    gtm = gammaP(ctx, theta, eTM, 'tm');
  return add(scale(gte, dot(erp, eTE) * dot(etp, eTE)), scale(gtm, dot(erp, eTM) * dot(etp, eTM)));
}

/** Wire: m = Γ̃_TE(0)·(ê'_r·ê1)(ê'_t·ê1); σ∥ along the wire for anisotropic materials. */
export function wireFactor(ctx: MaterialCtx, s: Vec3, et: Vec3, er: Vec3): Complex {
  const etp = project(et, s),
    erp = project(er, s);
  const g = ctx.gamma ? ctx.gamma(0, false).te : ONE;
  return scale(g, erp[0] * etp[0]);
}

/**
 * Dihedral (fold ê1): f̂ = normalize(ê1 − (ê1·ŝ)ŝ), ĝ = ŝ × f̂, θa = π/4 − |γ|, θb = π/4 + |γ|,
 *   m = −Γ̃_TE(θa)Γ̃_TE(θb)(ê'_r·f̂)(ê'_t·f̂) + Γ̃_TM(θa)Γ̃_TM(θb)(ê'_r·ĝ)(ê'_t·ĝ).
 * (Anisotropic weighting uses ê_TE = f̂, ê_TM = ĝ.)
 */
export function dihedralFactor(ctx: MaterialCtx, s: Vec3, gamma: number, et: Vec3, er: Vec3): Complex {
  const etp = project(et, s),
    erp = project(er, s);
  const f = project([1, 0, 0], s);
  const g = cross(s, f);
  const ta = Math.PI / 4 - Math.abs(gamma),
    tb = Math.PI / 4 + Math.abs(gamma);
  const te = mul(gammaP(ctx, ta, f, 'te'), gammaP(ctx, tb, f, 'te'));
  const tm = mul(gammaP(ctx, ta, g, 'tm'), gammaP(ctx, tb, g, 'tm'));
  return add(scale(neg(te), dot(erp, f) * dot(etp, f)), scale(tm, dot(erp, g) * dot(etp, g)));
}

/** Trihedral: m = ½(Γ̃_TE(θt)³ + Γ̃_TM(θt)³)(ê'_r·ê'_t), θt = 54.7356° (roll-invariant). */
export function trihedralFactor(ctx: MaterialCtx, s: Vec3, et: Vec3, er: Vec3): Complex {
  const etp = project(et, s),
    erp = project(er, s);
  const c = dot(erp, etp);
  if (!ctx.gamma) return scale(ONE, c);
  // anisotropic materials: σ∥ (golden primitives.json rules)
  const g = ctx.gamma(TRIHEDRAL_THETA, false);
  const te = g.te,
    tm = g.tm;
  return scale(add(powi(te, 3), powi(tm, 3)), 0.5 * c);
}
