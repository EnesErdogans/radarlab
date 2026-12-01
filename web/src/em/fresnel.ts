// Fresnel and layered reflection (docs/design/3d.md §3.3). e^{+jωt}, ε = ε' − jε''.
//   kz_i = √(ε_i − sin²θ0) (principal branch)
//   r_TE = (kz_i − kz_j)/(kz_i + kz_j),  r_TM = (ε_j·kz_i − ε_i·kz_j)/(ε_j·kz_i + ε_i·kz_j);  PEC: r_TE = −1, r_TM = +1
//   layers 1..N over backing B: Γ_N = r_{N,B}; Γ_{i−1} = (r_{i−1,i} + Γ_i·P_i)/(1 + r_{i−1,i}·Γ_i·P_i), P_i = exp(−2j·k0·d_i·kz_i)
// Normalized coefficients (PEC → +1 for both): Γ̃_TE = −Γ_TE, Γ̃_TM = +Γ_TM.

import { type Complex, ONE, add, cx, div, exp, mul, neg, sqrt, sub } from './complex';

export const C0 = 299792458;

/** A medium: complex permittivity, or a perfect conductor. */
export type Medium = Complex | 'pec';

export interface Reflection {
  te: Complex;
  tm: Complex;
}

export function kz(eps: Complex, sin2: number): Complex {
  return sqrt({ re: eps.re - sin2, im: eps.im });
}

/** Interface coefficients from medium i (eps_i) into medium j. */
export function interfaceR(epsI: Complex, epsJ: Medium, sin2: number): Reflection {
  if (epsJ === 'pec') return { te: cx(-1), tm: cx(1) };
  const ki = kz(epsI, sin2),
    kj = kz(epsJ, sin2);
  const te = div(sub(ki, kj), add(ki, kj));
  const a = mul(epsJ, ki),
    b = mul(epsI, kj);
  const tm = div(sub(a, b), add(a, b));
  return { te, tm };
}

export interface Layer {
  eps: Complex;
  thickness: number;
}

/** Γ (raw, TE and TM) of layers over a backing, incidence from air at θ0 [rad], frequency f [Hz]. */
export function layeredGamma(layers: Layer[], backing: Medium, fHz: number, theta0: number): Reflection {
  const s = Math.sin(theta0);
  const sin2 = s * s;
  const AIR = ONE;
  if (layers.length === 0) return interfaceR(AIR, backing, sin2);
  const k0 = (2 * Math.PI * fHz) / C0;
  const N = layers.length;
  let g = interfaceR(layers[N - 1].eps, backing, sin2);
  for (let i = N; i >= 1; i--) {
    const above = i === 1 ? AIR : layers[i - 2].eps;
    const L = layers[i - 1];
    const r = interfaceR(above, L.eps, sin2);
    const kzi = kz(L.eps, sin2);
    // P = exp(−2j·k0·d·kz)
    const P = exp(mul(cx(0, -2 * k0 * L.thickness), kzi));
    const step = (rr: Complex, gg: Complex): Complex => {
      const gp = mul(gg, P);
      return div(add(rr, gp), add(ONE, mul(rr, gp)));
    };
    g = { te: step(r.te, g.te), tm: step(r.tm, g.tm) };
  }
  return g;
}

/** Γ̃ (normalized, PEC → +1): Γ̃_TE = −Γ_TE, Γ̃_TM = Γ_TM. */
export function normalizeGamma(g: Reflection): Reflection {
  return { te: neg(g.te), tm: g.tm };
}
