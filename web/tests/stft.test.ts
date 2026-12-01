// Micro-Doppler STFT (S2-F6, S2-F7, S7-F7) and the 3-D rotor spectrogram (S2-F1 β sweep, S7-F2 warnings, S7-F8 scene).
import { describe, expect, it } from 'vitest';
import { NO_DATA, Spectrogram } from '../src/dsp/spectrogram';
import { PRESETS, checkWarnings, defaultSettings, derive, type RadarConfig } from '../src/config/radar';
import { Engine } from '../src/engine/engine';
import { Target3D } from '../src/sim/targets3d/assemble';
import { DEG } from '../src/geom/frames';
import { defaultTarget } from '../src/sim/targets';
import { PO_OPTIONS } from '../src/em/primitives';

const tone = (n: number, f: number, t0: number, te: number, amp = 1): [Float64Array, Float64Array] => {
  const re = new Float64Array(n),
    im = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const ph = 2 * Math.PI * f * (t0 + i * te);
    re[i] = amp * Math.cos(ph);
    im[i] = amp * Math.sin(ph);
  }
  return [re, im];
};

describe('STFT settings and time axis', () => {
  it('window in ms → samples, velocity bin width λ/(2·T_w); pedestrian window resolves tones 1 m/s apart', () => {
    const te = 20e-6,
      M = 256,
      lambda = 0.0125;
    const sp = new Spectrogram(te, M, M * te, { winMs: 150, historySec: 2, gate: 1, zoom: 16 });
    expect(sp.win).toBe(7500);
    expect(sp.velocityRes(lambda)).toBeCloseTo(lambda / (2 * 0.15), 12);
    // tones at v = 2 and 3 m/s (f = 2v/λ) in a contiguous stream of frames
    for (let fr = 0; fr < 40; fr++) {
      const t0 = fr * M * te;
      const [a, b] = tone(M, (2 * 2) / lambda, t0, te),
        [c, d] = tone(M, (2 * 3) / lambda, t0, te);
      for (let i = 0; i < M; i++) {
        a[i] += c[i];
        b[i] += d[i];
      }
      sp.push(a, b, M, t0);
    }
    const col = sp.column(0)!.p;
    const R = sp.rows,
      vMax = sp.velocitySpan(lambda);
    const row = (v: number) => Math.round(((v + vMax) / (2 * vMax)) * R);
    const r2 = row(2),
      r3 = row(3);
    let mid = Infinity;
    for (let r = r2 + 1; r < r3; r++) mid = Math.min(mid, col[r]);
    expect(mid).toBeLessThan(0.5 * Math.min(col[r2], col[r3])); // a dip between the two peaks
  });

  it('gaps stay gaps: 1 Hz modulation with frame period = 10·M·T_e reads 1.0 s ± 5 % (true time axis)', () => {
    const te = 20e-6,
      M = 256,
      Tf = 10 * M * te;
    const sp = new Spectrogram(te, M, Tf, { winMs: 2.5, historySec: 4, gate: 1 }, 256, 4096);
    expect(sp.gapped).toBe(true);
    expect(sp.win).toBeLessThanOrEqual(M);
    const switches: number[] = [];
    let prev = 0;
    for (let fr = 0; fr < 160; fr++) {
      const t0 = fr * Tf;
      const f = Math.sin(2 * Math.PI * 1.0 * t0) >= 0 ? 4000 : -4000;
      const [a, b] = tone(M, f, t0, te);
      sp.push(a, b, M, t0);
      const c = sp.column(0)!;
      let best = 0;
      for (let r = 1; r < sp.rows; r++) if (c.p[r] > c.p[best]) best = r;
      const sgn = best > sp.rows / 2 ? 1 : -1;
      if (prev && sgn !== prev) switches.push(c.t);
      prev = sgn;
    }
    const periods = switches.slice(1).map((t, i) => 2 * (t - switches[i]));
    const mean = periods.reduce((a, b) => a + b) / periods.length;
    expect(Math.abs(mean - 1.0)).toBeLessThan(0.05);
    // the displayed image keeps the gaps empty
    const img = new Float32Array(256 * sp.rows);
    const filled = sp.image(img, 256, sp.lastT, 0.5);
    expect(filled).toBeGreaterThan(0);
    expect(filled).toBeLessThan(256 * 0.5);
  });

  it('no data yet: empty spectrogram image is all NO_DATA (S7-F7)', () => {
    const sp = new Spectrogram(20e-6, 256, 0.05, { winMs: 2.5, historySec: 2, gate: 1 });
    const img = new Float32Array(256 * sp.rows);
    expect(sp.image(img, 256, 0, 2)).toBe(0);
    expect(img.every((v) => v === NO_DATA)).toBe(true);
  });
});

/** Doppler extent [m/s] of the time-max spectrum at `db` below its peak, for a hovering drone with rotor tilt β. */
function rotorExtent(beta: number, rpm = 6000, db = 30): { ext: number; dv: number } {
  const p = PRESETS.micro;
  const cfg: RadarConfig = { ...p.cfg, framePeriod: p.cfg.nChirps * p.cfg.chirpPeriod };
  const e = new Engine(cfg, { ...defaultSettings(), ...p.settings, noise: false, mti: false, snrRefDb: 40, stft: { winMs: 20, historySec: 1, gate: 1 } }, []);
  const m = e.scene.env.mount;
  const z = m.position[2];
  e.scene.entries = [
    {
      target: new Target3D({ class: 'drone', seed: 3, trajectory: { type: 'cv', p0: [0, 15, z] }, attitude: { mode: 'fixed', pitch0: beta * DEG }, params: { bladeMaterial: 'cfrp', rpmHover: rpm } }, m),
      t0: 0,
    },
  ];
  e.targets = [{ ...defaultTarget('drone', 1), x: 0, y: 15, z, vx: 0, vy: 0 }];
  e.selectedId = 1;
  for (let i = 0; i < 24; i++) {
    e.runFrame(undefined, false, true);
    e.time += cfg.framePeriod;
  }
  const sp = e.spec,
    R = sp.rows;
  const acc = new Float64Array(R);
  for (let k = 0; k < sp.count; k++) {
    const c = sp.column(k)!;
    for (let r = 0; r < R; r++) acc[r] = Math.max(acc[r], c.p[r]);
  }
  const mx = Math.max(...acc);
  const vRow = (2 * e.d.vMax) / R;
  let ext = 0;
  for (let r = 0; r < R; r++) if (acc[r] >= mx * 10 ** (-db / 10)) ext = Math.max(ext, Math.abs((r - R / 2) * vRow));
  return { ext, dv: Math.max(vRow, sp.velocityRes(e.d.lambda)) };
}

describe('3-D rotor micro-Doppler through the engine (S2-F1, S7-F2)', () => {
  it('rotor-disc tilt β: Doppler extent follows Ω·L·cos β (β = 30/60/90°, ±2.5 bins; signed PO amplitude)', () => {
    // Signed PO amplitudes (G1 convention): the blade return equals the uniform-line integral, so the spectrum
    // ends at the tip speed. With unsigned |sinc| amplitudes it overshoots (94 m/s instead of 65 m/s at β = 30°).
    const vt = 2 * Math.PI * 100 * 0.12;
    for (const beta of [30, 60, 90]) {
      const { ext, dv } = rotorExtent(beta);
      process.stdout.write(`β=${beta}°: extent ${ext.toFixed(2)} m/s vs Ω·L·cos β ${(vt * Math.cos(beta * DEG)).toFixed(2)} (bin ${dv.toFixed(2)})\n`);
      // −30 dB edge of the time-max spectrum; ±2.5 bins (the extent edge sits between Bessel/HERM lines)
      expect(Math.abs(ext - vt * Math.cos(beta * DEG)), `β=${beta}`).toBeLessThanOrEqual(2.5 * dv);
    }
    PO_OPTIONS.signedLobes = false;
    try {
      expect(rotorExtent(30).ext).toBeGreaterThan(1.2 * vt * Math.cos(30 * DEG));
    } finally {
      PO_OPTIONS.signedLobes = true;
    }
  });
  it('S7-F2: a 3000 rpm drone in the drone preset raises warnMicro (tip speed with the 3-D LOS)', () => {
    const p = PRESETS.drone;
    const e = new Engine(p.cfg, { ...defaultSettings(), ...p.settings }, [{ ...defaultTarget('drone', 1), x: 0, y: 40, z: 1.5, vx: 0, vy: 0, rpm: 3000 }]);
    const tr = e.truth()[0];
    expect(tr.tipSpeed).toBeCloseTo(2 * Math.PI * 50 * 0.12, 6);
    const w = checkWarnings(p.cfg, derive(p.cfg), [{ name: 'drone', range: tr.range, vr: tr.vr, maxMicroSpeed: tr.maxMicro, azDeg: tr.azDeg }]);
    expect(tr.maxMicro).toBeGreaterThan(e.d.vMax);
    expect(w.some((x) => x.key === 'warnMicro')).toBe(true);
  });
});
