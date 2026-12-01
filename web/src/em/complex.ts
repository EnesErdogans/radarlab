// Minimal complex arithmetic for the EM layer (docs/design/3d.md §1.10, §3).
// Values are immutable {re, im} records; this code runs per primitive per chirp, not per sample.

export interface Complex {
  re: number;
  im: number;
}

export const cx = (re: number, im = 0): Complex => ({ re, im });
export const ONE: Complex = Object.freeze({ re: 1, im: 0 });
export const ZERO: Complex = Object.freeze({ re: 0, im: 0 });

export const add = (a: Complex, b: Complex): Complex => ({ re: a.re + b.re, im: a.im + b.im });
export const sub = (a: Complex, b: Complex): Complex => ({ re: a.re - b.re, im: a.im - b.im });
export const neg = (a: Complex): Complex => ({ re: -a.re, im: -a.im });
export const conj = (a: Complex): Complex => ({ re: a.re, im: -a.im });
export const scale = (a: Complex, s: number): Complex => ({ re: a.re * s, im: a.im * s });
export const mul = (a: Complex, b: Complex): Complex => ({ re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re });

/** a / b (Smith's algorithm, robust against overflow). */
export function div(a: Complex, b: Complex): Complex {
  if (Math.abs(b.re) >= Math.abs(b.im)) {
    const r = b.im / b.re,
      den = b.re + b.im * r;
    return { re: (a.re + a.im * r) / den, im: (a.im - a.re * r) / den };
  }
  const r = b.re / b.im,
    den = b.re * r + b.im;
  return { re: (a.re * r + a.im) / den, im: (a.im * r - a.re) / den };
}

export const abs = (a: Complex): number => Math.hypot(a.re, a.im);
export const abs2 = (a: Complex): number => a.re * a.re + a.im * a.im;
export const arg = (a: Complex): number => Math.atan2(a.im, a.re);

/** e^z. */
export function exp(z: Complex): Complex {
  const e = Math.exp(z.re);
  return { re: e * Math.cos(z.im), im: e * Math.sin(z.im) };
}

/**
 * Principal square root (§1.10): sqrt(x + jy) = (√((|z|+x)/2), sgn(y)·√((|z|−x)/2)), sgn(0) = +1.
 * sgn(−0) = +1 as well (golden materials.json `csqrt`: √(−1 − j0) = +j).
 */
export function sqrt(z: Complex): Complex {
  const m = abs(z);
  if (m === 0) return { re: 0, im: z.im };
  const neg = z.im < 0;
  // same values as the formula above, written without cancellation (C99 csqrt / numpy style)
  if (z.re >= 0) {
    const t = Math.sqrt((m + z.re) / 2);
    return { re: t, im: z.im / (2 * t) };
  }
  const t = Math.sqrt((m - z.re) / 2);
  return { re: Math.abs(z.im) / (2 * t), im: neg ? -t : t };
}

/** a^n for a small non-negative integer n. */
export function powi(a: Complex, n: number): Complex {
  let r: Complex = ONE;
  for (let i = 0; i < n; i++) r = mul(r, a);
  return r;
}
