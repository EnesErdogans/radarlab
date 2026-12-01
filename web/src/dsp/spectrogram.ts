// Micro-Doppler STFT spectrogram on a true time axis (S2-F6, S2-F7).
// - The window length is set in milliseconds (win = round(T_w/T_e) slow-time samples, Hann, hop = win/4);
//   velocity resolution Δv = λ/(2·T_w) (bin width; the Hann main lobe is 2 bins wide).
// - Every slow-time sample carries its true time t = t_frame + m·T_e. Consecutive frames whose chirps are
//   contiguous (frame period = M·T_e, "continuous chirping") form one segment, and windows may straddle frames.
//   Frames separated by a gap start a new segment: windows never straddle a gap, and the gap stays empty on the
//   time axis instead of being concatenated (the v2 behaviour).
// - Columns are kept with their centre times; image() resamples them onto a uniform time grid for display,
//   marking pixels without data with NO_DATA.

import { getFFT } from './fft';
import { makeWindow } from './window';

export const NO_DATA = -300;

export interface StftSettings {
  /** Window length [ms]. */
  winMs: number;
  /** Displayed history [s]. */
  historySec: number;
  /** Range gate half-width [bins] summed coherently around the target's range bin. */
  gate: number;
  /** Velocity zoom (power of 2): rows cover ±v_max/zoom. */
  zoom?: number;
}

export const STFT_PRESETS: { id: string; winMs: number }[] = [
  { id: 'blade', winMs: 0.5 },
  { id: 'rotor', winMs: 2.5 },
  { id: 'bird', winMs: 20 },
  { id: 'pedestrian', winMs: 150 },
];
/** Default zoom per window preset (pedestrian/bird signatures are a few m/s wide). */
export const STFT_ZOOM: Record<string, number> = { blade: 1, rotor: 1, bird: 4, pedestrian: 16 };

export function defaultStft(): StftSettings {
  return { winMs: 2.5, historySec: 2, gate: 1 };
}

const nextPow2 = (n: number) => 1 << Math.ceil(Math.log2(Math.max(1, n)));

export class Spectrogram {
  readonly te: number;
  readonly win: number;
  readonly hop: number;
  readonly nfft: number;
  /** Displayed Doppler rows (FFT bins max-pooled by nfft/rows). */
  readonly rows: number;
  /** Velocity zoom: rows cover FFT bins [nfft/2 − nfft/(2·zoom), nfft/2 + nfft/(2·zoom)). */
  readonly zoom: number;
  /** Max number of stored STFT columns. */
  readonly capacity: number;
  /** True if windows were limited to one frame (frames not contiguous). */
  readonly gapped: boolean;
  private colT: Float64Array;
  private colData: Float64Array; // capacity × rows power
  private head = 0;
  count = 0;
  private w: Float64Array;
  private re: Float64Array;
  private im: Float64Array;
  // current contiguous segment
  private bufRe: Float64Array;
  private bufIm: Float64Array;
  private bufN = 0;
  private bufT0 = 0; // time of bufRe[0]
  private segEnd = NaN; // expected start time of the next frame if contiguous
  lastT = 0;

  /**
   * @param te slow-time sample spacing (T_e) [s]
   * @param M samples per frame
   * @param framePeriod [s] (contiguous if framePeriod ≈ M·T_e)
   */
  constructor(te: number, M: number, framePeriod: number, st: StftSettings, rows = 256, capacity = 1024) {
    this.te = te;
    this.gapped = framePeriod > M * te * (1 + 1e-6);
    const want = Math.max(8, Math.round((st.winMs * 1e-3) / te));
    this.win = this.gapped ? Math.min(want, M) : Math.min(want, 1 << 16);
    this.hop = Math.max(1, this.win >> 2);
    this.nfft = Math.max(64, nextPow2(this.win));
    this.zoom = Math.min(this.nfft / 16, nextPow2(Math.max(1, st.zoom ?? 1)));
    this.rows = Math.min(rows, this.nfft / this.zoom);
    this.capacity = capacity;
    this.colT = new Float64Array(capacity);
    this.colData = new Float64Array(capacity * this.rows);
    this.w = makeWindow('hann', this.win);
    this.re = new Float64Array(this.nfft);
    this.im = new Float64Array(this.nfft);
    this.bufRe = new Float64Array(this.win + M);
    this.bufIm = new Float64Array(this.win + M);
  }

  /** Window length [s] and velocity bin width λ/(2·T_w) [m/s]. */
  windowSec(): number {
    return this.win * this.te;
  }
  velocityRes(lambda: number): number {
    return lambda / (2 * this.win * this.te);
  }
  /** Displayed half-span [m/s] = v_max/zoom. */
  velocitySpan(lambda: number): number {
    return lambda / (4 * this.te * this.zoom);
  }

  reset(): void {
    this.head = this.count = this.bufN = 0;
    this.segEnd = NaN;
  }

  /** Append one frame of slow time (M samples starting at time tStart). */
  push(sRe: Float64Array, sIm: Float64Array, M: number, tStart: number): void {
    const te = this.te;
    const contiguous = Number.isFinite(this.segEnd) && Math.abs(tStart - this.segEnd) < 0.5 * te;
    if (!contiguous) {
      this.bufN = 0;
      this.bufT0 = tStart;
    }
    if (this.bufN + M > this.bufRe.length) {
      const nr = new Float64Array(this.bufN + M),
        ni = new Float64Array(this.bufN + M);
      nr.set(this.bufRe.subarray(0, this.bufN));
      ni.set(this.bufIm.subarray(0, this.bufN));
      this.bufRe = nr;
      this.bufIm = ni;
    }
    this.bufRe.set(sRe.subarray(0, M), this.bufN);
    this.bufIm.set(sIm.subarray(0, M), this.bufN);
    this.bufN += M;
    this.segEnd = tStart + M * te;
    this.lastT = this.segEnd;
    const W = this.win,
      nf = this.nfft,
      R = this.rows,
      pool = nf / this.zoom / R,
      b0 = nf / 2 - nf / (2 * this.zoom);
    const fft = getFFT(nf);
    let st = 0;
    for (; st + W <= this.bufN; st += this.hop) {
      this.re.fill(0);
      this.im.fill(0);
      for (let i = 0; i < W; i++) {
        this.re[i] = this.bufRe[st + i] * this.w[i];
        this.im[i] = this.bufIm[st + i] * this.w[i];
      }
      fft.forward(this.re, this.im);
      const base = this.head * R;
      for (let r = 0; r < R; r++) {
        let mx = 0;
        for (let j = 0; j < pool; j++) {
          const b = (b0 + r * pool + j + nf / 2) % nf; // fftshift: row 0 = −v_max/zoom
          const p = this.re[b] * this.re[b] + this.im[b] * this.im[b];
          if (p > mx) mx = p;
        }
        this.colData[base + r] = mx;
      }
      this.colT[this.head] = this.bufT0 + (st + (W - 1) / 2) * te;
      this.head = (this.head + 1) % this.capacity;
      this.count = Math.min(this.capacity, this.count + 1);
    }
    // keep the samples needed by the next window
    if (st > 0) {
      const keep = this.bufN - st;
      this.bufRe.copyWithin(0, st, this.bufN);
      this.bufIm.copyWithin(0, st, this.bufN);
      this.bufN = Math.max(0, keep);
      this.bufT0 += st * te;
    }
  }

  /**
   * Resample the stored columns onto `cols` uniform pixel columns covering [tEnd − span, tEnd] (dB, NO_DATA where
   * no STFT column lies within half a hop / half a pixel). Returns the number of pixel columns with data.
   */
  image(out: Float32Array, cols: number, tEnd: number, span: number): number {
    const R = this.rows;
    out.fill(NO_DATA);
    if (!this.count) return 0;
    const dtp = span / cols;
    const tol = 0.5 * Math.max(this.hop * this.te, dtp) * (1 + 1e-9);
    const oldest = (this.head - this.count + this.capacity) % this.capacity;
    let j = 0; // index into the time-ordered column list
    let filled = 0;
    for (let c = 0; c < cols; c++) {
      const tp = tEnd - span + (c + 0.5) * dtp;
      while (j < this.count - 1 && this.colT[(oldest + j + 1) % this.capacity] <= tp) j++;
      let best = -1,
        bd = Infinity;
      for (const k of [j, j + 1]) {
        if (k >= this.count) continue;
        const idx = (oldest + k) % this.capacity;
        const dd = Math.abs(this.colT[idx] - tp);
        if (dd < bd) {
          bd = dd;
          best = idx;
        }
      }
      if (best < 0 || bd > tol) continue;
      filled++;
      const src = best * R;
      for (let r = 0; r < R; r++) {
        const v = this.colData[src + r];
        out[c * R + r] = v > 0 ? 10 * Math.log10(v) : NO_DATA;
      }
    }
    return filled;
  }

  /** Doppler spread metric: rows within `db` dB of the column peak, averaged over the stored columns. */
  spreadBins(db = 20): number {
    const R = this.rows;
    let tot = 0,
      n = 0;
    for (let k = 0; k < this.count; k++) {
      const col = ((this.head - 1 - k + this.capacity) % this.capacity) * R;
      let mx = 0;
      for (let b = 0; b < R; b++) mx = Math.max(mx, this.colData[col + b]);
      if (mx <= 0) continue;
      const lim = mx * Math.pow(10, -db / 10);
      let lo = R,
        hi = -1;
      for (let b = 0; b < R; b++)
        if (this.colData[col + b] >= lim) {
          lo = Math.min(lo, b);
          hi = Math.max(hi, b);
        }
      tot += hi - lo + 1;
      n++;
    }
    return n ? tot / n : 0;
  }

  /** Stored column (power per row) k steps back from the newest, with its time. */
  column(k = 0): { t: number; p: Float64Array } | null {
    if (k >= this.count) return null;
    const idx = (this.head - 1 - k + this.capacity) % this.capacity;
    return { t: this.colT[idx], p: this.colData.subarray(idx * this.rows, (idx + 1) * this.rows) };
  }
}
