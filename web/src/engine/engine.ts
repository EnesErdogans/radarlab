// Full per-frame processing chain on preallocated typed arrays.

import { derive, type Derived, type RadarConfig, type SimSettings } from '../config/radar';
import { getFFT, type FFT } from '../dsp/fft';
import { makeNormWindow, makeWindow } from '../dsp/window';
import { Cfar2D } from '../dsp/cfar';
import { Detector, type Detection } from '../dsp/detect';
import { Spectrogram, defaultStft } from '../dsp/spectrogram';
import { Synthesizer, configPolarization, swerlingLabelIndex, type PointScatterer } from '../sim/synth';
import { Scene3D, type Scene3DFrame } from '../sim/scene3d';
import { legacyToSpec } from '../sim/targets3d/spec';
import { Target3D } from '../sim/targets3d/assemble';
import { parseMount } from '../geom/frames';
import { MATERIALS } from '../em/library';
import { Gaussian, hashSeed, mulberry32 } from '../sim/rng';
import { PhaseNoiseGenerator, adcQuantize, butter, iqImbalance, lfilterRows, swerlingGains } from '../sim/impairments';
import type { Target } from '../sim/targets';
import { Tracker, mergeDetections } from '../track/tracker';

export const STAGES = ['synth', 'noise', 'impair', 'rangeFft', 'mti', 'dopplerFft', 'cfar', 'cluster', 'track', 'raMap', 'microDoppler', 'pack'] as const;
export type Stage = (typeof STAGES)[number];

/** Transferable output buffers (Float32) for the UI. */
export interface OutBuffers {
  rdDb: Float32Array; // nR × M
  rangeDb: Float32Array; // nR
  raDb: Float32Array; // nR × A
  cutDb: Float32Array; // nR (P along selected Doppler column)
  cutThrDb: Float32Array; // 4 × nR (CA, GO, SO, OS)
  ifRe: Float32Array; // N (channel 0, chirp 0)
  ifIm: Float32Array;
  specDb: Float32Array; // cols × rows (time image, NO_DATA where empty)
}

export function allocOut(cfg: RadarConfig, d: Derived, A: number, specCols: number, specNfft: number): OutBuffers {
  const nR = d.nRangeBins,
    M = cfg.nChirps;
  return {
    rdDb: new Float32Array(nR * M),
    rangeDb: new Float32Array(nR),
    raDb: new Float32Array(nR * A),
    cutDb: new Float32Array(nR),
    cutThrDb: new Float32Array(4 * nR),
    ifRe: new Float32Array(cfg.nSamples),
    ifIm: new Float32Array(cfg.nSamples),
    specDb: new Float32Array(specCols * specNfft),
  };
}

export interface TruthInfo {
  id: number;
  type: string;
  x: number; // world (ENU) position of the target centre
  y: number;
  z: number;
  vx: number;
  vy: number;
  range: number; // slant range in the radar frame M
  vr: number;
  azDeg: number; // θ = atan2(p_x, p_y) in M
  elDeg: number; // φ in M
  uX: number;
  uZ: number;
  groundRange: number;
  heightW: number;
  rBin: number;
  dBin: number; // aliased Doppler bin (fftshifted)
  maxMicro: number; // max |v_r| of any part, blade/wing tip or foot (3-D LOS), over one micro period (S7-F2)
  tipSpeed: number; // rotor blade tip speed Ω·L (drones), else 0
}

export interface TrackInfo {
  id: number;
  x: number;
  y: number;
  vx: number;
  vy: number;
  confirmed: boolean;
  hist: number[];
}

export interface FrameMeta {
  frame: number;
  time: number;
  nR: number;
  M: number;
  A: number;
  N: number;
  specCols: number; // pixel columns of the time image
  specNfft: number; // Doppler rows of the image
  specWin: number; // STFT window [slow-time samples]
  specWinSec: number;
  specDv: number; // velocity bin width λ/(2·T_w)
  specVSpan: number; // displayed velocity half-span v_max/zoom [m/s]
  specSpan: number; // displayed time span [s]
  specTEnd: number; // time of the right image edge [s]
  specFilled: number; // pixel columns with data (0 → "no data yet")
  specGapped: boolean; // frames are not contiguous (gaps on the time axis)
  cutBin: number;
  selRangeBin: number;
  detections: Detection[];
  tracks: TrackInfo[];
  truth: TruthInfo[];
  timings: Record<Stage, number>;
  cfarCount: number;
  noiseFloorDb: number;
  adcClipped: number; // rail samples clipped by the ADC model this frame
  /** §5.5 scene description (world frame), drawn by G5 views. */
  scene3d?: Scene3DFrame;
}

export const SPEC_COLS = 256;

const now = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());

export class Engine {
  cfg: RadarConfig;
  d: Derived;
  s: SimSettings;
  targets: Target[];
  initial: Target[];
  frame = 0;
  time = 0;
  selectedId = -1;
  cutOverride = -1; // user-chosen Doppler bin for the CFAR cut
  /** If set, synthesize these explicit point scatterers (state at frame start) instead of `targets`. */
  points: PointScatterer[] | null = null;
  /** v2 compatibility (golden microdoppler_drone v2): synthesize the flat targets with the legacy 2-D models. */
  legacyTargets = false;
  readonly A: number;
  readonly synth: Synthesizer;
  readonly cubeRe: Float64Array; // K×M×N (range FFT in place)
  readonly cubeIm: Float64Array;
  readonly rdRe: Float64Array; // K×nR×M
  readonly rdIm: Float64Array;
  readonly P: Float64Array; // nR×M
  readonly rangeP: Float64Array;
  readonly raP: Float64Array;
  private raW: Float64Array;
  readonly cfar: Cfar2D;
  readonly det: Detector;
  readonly tracker: Tracker;
  readonly spec: Spectrogram;
  /** 3-D scene (Rev 2): one Target3D per UI target, built with legacyToSpec(). */
  scene: Scene3D;
  private wR: Float64Array;
  private wD: Float64Array;
  private fftN: FFT;
  private fftM: FFT;
  private seqRe: Float64Array;
  private seqIm: Float64Array;
  private cutThr: Float64Array;
  timings: Record<Stage, number>;
  private pnGen = new PhaseNoiseGenerator();
  private swBuf: Float64Array | null = null;
  private leakPh: Float64Array | null = null;
  private leakSeed = -1;
  /** Rail samples clipped by the ADC in the last frame (0 if the ADC model is off). */
  adcClipped = 0;

  constructor(cfg: RadarConfig, s: SimSettings, targets: Target[]) {
    this.cfg = cfg;
    this.d = derive(cfg);
    this.s = s;
    this.targets = targets.map((t) => ({ ...t }));
    this.initial = targets.map((t) => ({ ...t }));
    const d = this.d,
      K = d.nVirt,
      M = cfg.nChirps,
      N = cfg.nSamples,
      nR = d.nRangeBins;
    this.A = s.angleFft;
    this.synth = new Synthesizer(cfg, d);
    this.cubeRe = new Float64Array(K * M * N);
    this.cubeIm = new Float64Array(K * M * N);
    this.rdRe = new Float64Array(K * nR * M);
    this.rdIm = new Float64Array(K * nR * M);
    this.P = new Float64Array(nR * M);
    this.rangeP = new Float64Array(nR);
    this.raP = new Float64Array(nR * this.A);
    this.raW = makeWindow(s.raWindow ?? 'rect', d.arrayLen);
    // brief rev. 1: α is Gamma(K)-exact (all four CFAR types) for K non-coherently summed channels
    this.cfar = new Cfar2D(nR, M, s.cfar, d.nVirt);
    this.det = new Detector(cfg, d, this.A, s.maxDetections);
    this.tracker = new Tracker({
      vMax: d.vMax,
      sigmaR: Math.max(0.15, d.rangeRes),
      sigmaV: Math.max(0.1, d.dv),
      sigmaAz: Math.max(1, d.angleResDeg / 3) * (Math.PI / 180),
    });
    this.spec = new Spectrogram(d.te, M, cfg.framePeriod, s.stft ?? defaultStft());
    this.scene = new Scene3D(parseMount(cfg.mount), cfg.fc, configPolarization(cfg), MATERIALS);
    this.scene.sceneOcclusion = !!s.sceneOcclusion;
    this.buildScene();
    this.wR = makeNormWindow(s.rangeWindow, N);
    this.wD = makeNormWindow(s.dopplerWindow, M);
    this.fftN = getFFT(N);
    this.fftM = getFFT(M);
    this.seqRe = new Float64Array(M);
    this.seqIm = new Float64Array(M);
    this.cutThr = new Float64Array(4 * nR);
    this.timings = Object.fromEntries(STAGES.map((k) => [k, 0])) as Record<Stage, number>;
  }

  setTargets(t: Target[], resetInitial = true): void {
    this.targets = t.map((x) => ({ ...x }));
    if (resetInitial) this.initial = t.map((x) => ({ ...x }));
    this.buildScene();
  }

  /** (Re)build the 3-D scene from the UI targets; trajectories start at the current scene time. */
  buildScene(): void {
    const m = this.scene.env.mount;
    this.scene.entries = this.targets.map((t) => ({ target: new Target3D(legacyToSpec(t), m), t0: this.time }));
  }

  truth(): TruthInfo[] {
    const d = this.d,
      M = this.cfg.nChirps,
      env = this.scene.env;
    return this.scene.entries.map((e, i) => {
      const t = this.targets[i];
      const tt = this.time - e.t0;
      const tg = e.target;
      const k = tg.truthM(tt, env);
      const { tr, att } = tg.body(tt);
      const c = tg.model.centre;
      const R = att.R;
      const cx = tr.p[0] + R[0] * c[0] + R[1] * c[1] + R[2] * c[2],
        cy = tr.p[1] + R[3] * c[0] + R[4] * c[1] + R[5] * c[2];
      let db = Math.round(k.vr / d.dv) + M / 2;
      db = ((db % M) + M) % M;
      return {
        id: t.id,
        type: t.type,
        x: cx,
        y: cy,
        z: k.heightW,
        vx: tr.v[0],
        vy: tr.v[1],
        range: k.R,
        vr: k.vr,
        azDeg: (k.theta * 180) / Math.PI,
        elDeg: (k.phi * 180) / Math.PI,
        uX: k.uX,
        uZ: k.uZ,
        groundRange: k.groundRange,
        heightW: k.heightW,
        rBin: Math.round(k.R / d.rangeRes),
        dBin: db,
        maxMicro: tg.maxRadialSpeed(tt, env),
        tipSpeed: tg.tipSpeed(tt),
      };
    });
  }

  /** Steps 1–6: synthesis → range FFT → MTI → Doppler FFT → power map. */
  synthesizeAndTransform(exactSynth = false, out?: OutBuffers): void {
    const cfg = this.cfg,
      d = this.d,
      s = this.s;
    const K = d.nVirt,
      M = cfg.nChirps,
      N = cfg.nSamples,
      nR = d.nRangeBins;
    const re = this.cubeRe,
      im = this.cubeIm;
    let t0 = now();
    const imp = s.imp;
    this.prepareFrameImpairments();
    if (this.points) this.synth.synthPoints(re, im, this.points, s, exactSynth);
    else if (this.legacyTargets) this.synth.synthTargets(re, im, this.targets, this.time, s, exactSynth);
    else {
      this.scene.beginFrame(this.time + 0.5 * d.frameActive);
      this.synth.synthScene(re, im, this.scene, this.time, s, exactSynth);
    }
    if (s.clutter && s.nClutter > 0) this.synth.addClutter(re, im, s);
    if (imp?.leakage) {
      if (!this.leakPh || this.leakSeed !== s.seed) {
        // fixed random phase per virtual channel, identical every frame (as Python `Leakage`)
        const r = mulberry32(hashSeed(s.seed, 0x1ea4));
        this.leakPh = Float64Array.from({ length: K }, () => 2 * Math.PI * r());
        this.leakSeed = s.seed;
      }
      this.synth.addLeakage(re, im, imp.leakDistance, imp.leakPowerDb, this.leakPh);
    }
    let t1 = now();
    this.timings.synth = t1 - t0;
    if (s.noise) this.synth.addNoise(re, im, s, this.frame);
    t0 = now();
    this.timings.noise = t0 - t1;
    this.adcClipped = 0;
    if (imp) this.applyReceiverImpairments(re, im);
    t1 = now();
    this.timings.impair = t1 - t0;
    t0 = t1;
    if (out) {
      // raw IF snapshot: virtual channel 0, chirp 0
      for (let n = 0; n < N; n++) {
        out.ifRe[n] = re[n];
        out.ifIm[n] = im[n];
      }
    }

    // range FFT (window normalised by Σw), in place, per (k, m)
    const w = this.wR;
    const rp = this.rangeP;
    rp.fill(0);
    for (let row = 0; row < K * M; row++) {
      const off = row * N;
      for (let n = 0; n < N; n++) {
        re[off + n] *= w[n];
        im[off + n] *= w[n];
      }
      this.fftN.forward(re, im, off);
      for (let r = 0; r < nR; r++) rp[r] += re[off + r] * re[off + r] + im[off + r] * im[off + r];
    }
    const inv = 1 / (K * M);
    for (let r = 0; r < nR; r++) rp[r] *= inv;
    t1 = now();
    this.timings.rangeFft = t1 - t0;

    // MTI: remove the slow-time mean (static clutter / zero-Doppler)
    if (s.mti) {
      for (let k = 0; k < K; k++)
        for (let r = 0; r < nR; r++) {
          let sr = 0,
            si = 0;
          for (let m = 0; m < M; m++) {
            const j = (k * M + m) * N + r;
            sr += re[j];
            si += im[j];
          }
          sr /= M;
          si /= M;
          for (let m = 0; m < M; m++) {
            const j = (k * M + m) * N + r;
            re[j] -= sr;
            im[j] -= si;
          }
        }
    }
    t0 = now();
    this.timings.mti = t0 - t1;

    // Doppler FFT + fftshift → rd[(k·nR + r)·M + d]; P = Σ_k |X|²
    const P = this.P;
    P.fill(0);
    const wd = this.wD,
      h = M >> 1;
    const rdRe = this.rdRe,
      rdIm = this.rdIm;
    // corner-turn: sequential read of the range cube, write rows of the RD layout
    for (let k = 0; k < K; k++)
      for (let m = 0; m < M; m++) {
        const src = (k * M + m) * N;
        const wm = wd[m];
        let dst = k * nR * M + m;
        for (let r = 0; r < nR; r++, dst += M) {
          rdRe[dst] = re[src + r] * wm;
          rdIm[dst] = im[src + r] * wm;
        }
      }
    for (let k = 0; k < K; k++)
      for (let r = 0; r < nR; r++) {
        const ob = (k * nR + r) * M;
        this.fftM.forward(rdRe, rdIm, ob);
        const pb = r * M;
        for (let dd = 0; dd < h; dd++) {
          const a0 = rdRe[ob + dd],
            b0 = rdIm[ob + dd];
          const a1 = rdRe[ob + dd + h],
            b1 = rdIm[ob + dd + h];
          rdRe[ob + dd] = a1;
          rdIm[ob + dd] = b1;
          rdRe[ob + dd + h] = a0;
          rdIm[ob + dd + h] = b0;
          P[pb + dd] += a1 * a1 + b1 * b1;
          P[pb + dd + h] += a0 * a0 + b0 * b0;
        }
      }
    t1 = now();
    this.timings.dopplerFft = t1 - t0;
  }

  /** Per-frame random impairment state: phase-noise realisation and Swerling gains. */
  prepareFrameImpairments(): void {
    const imp = this.s.imp,
      cfg = this.cfg,
      d = this.d,
      seed = this.s.seed;
    if (imp?.phaseNoise) {
      const starts: number[] = [];
      for (let m = 0; m < cfg.nChirps; m++) for (let tx = 0; tx < d.nTx; tx++) starts.push(m * d.te + tx * cfg.chirpPeriod);
      let rMaxScene = 2 * d.rMax;
      for (const t of this.targets) rMaxScene = Math.max(rMaxScene, Math.hypot(t.x, t.y, t.z) + 10);
      if (this.points) for (const p of this.points) rMaxScene = Math.max(rMaxScene, Math.hypot(p.x, p.y, p.z) + Math.hypot(p.vx, p.vy, p.vz) * d.frameActive + 1);
      if (imp.leakage) rMaxScene = Math.max(rMaxScene, imp.leakDistance);
      const tauMax = (2 * rMaxScene) / 299792458;
      const g = new Gaussian(hashSeed(seed ^ 0x9a5e, this.frame));
      this.synth.pn = this.pnGen.generate(imp.pn, starts, cfg.adcStartTime - tauMax, cfg.adcStartTime + (cfg.nSamples - 1) / cfg.fs, g);
    } else this.synth.pn = null;
    if (imp && imp.swerling !== 0) {
      // 3d.md §4: one gain per target label per frame (labels ascending); SW2/SW4 do not exist
      if ((imp.swerling as number) === 2 || (imp.swerling as number) === 4) throw new Error('Swerling 2/4 are removed from synthesis (docs/design/3d.md §4)');
      const n = this.points ? swerlingLabelIndex(this.points).nLabels : this.targets.length;
      const g = new Gaussian(hashSeed(seed ^ 0x5e71, this.frame));
      this.swBuf = swerlingGains(imp.swerling, n, g, this.swBuf ?? undefined);
      this.synth.setSwerlingGains(this.swBuf, n);
    } else this.synth.setSwerlingGains(null);
  }

  /** Receiver chain after the antenna/noise: IQ imbalance → IF filter → ADC (Python order). */
  applyReceiverImpairments(re: Float64Array, im: Float64Array): void {
    const imp = this.s.imp,
      cfg = this.cfg;
    const len = re.length,
      N = cfg.nSamples,
      rows = len / N;
    const real = cfg.iqMode === 'real';
    if (imp.iq && !real) iqImbalance(re, im, len, imp.iqGainDb, imp.iqPhaseDeg);
    if (imp.ifFilter) {
      const nyq = cfg.fs / 2;
      const order = Math.max(1, Math.min(6, Math.round(imp.filterOrder)));
      if (imp.hpfHz > 0 && imp.hpfHz < nyq) {
        const { b, a } = butter(order, imp.hpfHz / nyq, 'highpass');
        lfilterRows(re, rows, N, b, a);
        if (!real) lfilterRows(im, rows, N, b, a);
      }
      if (imp.lpfHz > 0 && imp.lpfHz < nyq) {
        const { b, a } = butter(order, imp.lpfHz / nyq, 'lowpass');
        lfilterRows(re, rows, N, b, a);
        if (!real) lfilterRows(im, rows, N, b, a);
      }
    }
    if (imp.adc) this.adcClipped = adcQuantize(re, real ? null : im, len, Math.round(imp.adcBits), Math.pow(10, imp.adcFullScaleDb / 20));
  }

  /** Run one complete frame; fills `out` (if given) and returns metadata. Advances the scene. */
  runFrame(out?: OutBuffers, advance = true, updateState = advance): FrameMeta {
    const cfg = this.cfg,
      d = this.d,
      s = this.s;
    const M = cfg.nChirps,
      N = cfg.nSamples,
      nR = d.nRangeBins,
      A = this.A;
    const truth = this.truth();
    this.synthesizeAndTransform(false, out);

    let t0 = now();
    const cf = this.cfar.run(this.P, s.cfar.type, s.cfarExact);
    let t1 = now();
    this.timings.cfar = t1 - t0;

    this.det.cluster(this.P, cf.mask, cf.noise);
    this.det.estimateAngles(this.rdRe, this.rdIm);
    t0 = now();
    this.timings.cluster = t0 - t1;

    const meas = mergeDetections(this.det.dets, this.det.count, Math.max(2.5, 2.5 * d.rangeRes), Math.max(8, 4 * d.dv), 3 * d.rangeRes, d.angleResDeg);
    if (updateState) this.tracker.step(meas, cfg.framePeriod);
    t1 = now();
    this.timings.track = t1 - t0;

    this.det.rangeAngle(this.rdRe, this.rdIm, this.raP, this.raW);
    t0 = now();
    this.timings.raMap = t0 - t1;

    // micro-Doppler: slow time of the selected target, range gate rBin ± gate summed coherently (no per-frame
    // strongest-bin switching, T1-M8), TX0 channels beamformed with the 3-D direction cosines u_x = sinθ·cosφ and
    // u_z = sinφ including the z term (S2-F11).
    let sel = truth.find((t) => t.id === this.selectedId);
    if (!sel && truth.length) sel = truth[0];
    let selR = -1;
    if (sel) {
      selR = Math.min(nR - 1, Math.max(0, sel.rBin));
      const gate = Math.max(0, Math.round(s.stft?.gate ?? 1));
      this.seqRe.fill(0);
      this.seqIm.fill(0);
      for (let rx = 0; rx < d.nRx; rx++) {
        const ph = 2 * Math.PI * (d.virtPos[rx] * sel.uX + d.virtPosZ[rx] * sel.uZ); // undo the (negative) spatial phase
        const c = Math.cos(ph),
          sn = Math.sin(ph);
        for (let r = Math.max(0, selR - gate); r <= Math.min(nR - 1, selR + gate); r++)
          for (let m = 0; m < M; m++) {
            const j = (rx * M + m) * N + r;
            const a = this.cubeRe[j],
              b = this.cubeIm[j];
            this.seqRe[m] += a * c - b * sn;
            this.seqIm[m] += a * sn + b * c;
          }
      }
      if (updateState) this.spec.push(this.seqRe, this.seqIm, M, this.time);
    }
    t1 = now();
    this.timings.microDoppler = t1 - t0;

    // CFAR cut column
    let cutBin = this.cutOverride >= 0 && this.cutOverride < M ? this.cutOverride : sel ? sel.dBin : M / 2;
    this.cfar.cut(this.P, cutBin, this.cutThr);

    let floorDb = 0,
      specFilled = 0;
    if (out) {
      const L10 = 10 / Math.LN10;
      const P = this.P;
      let acc = 0;
      for (let i = 0; i < P.length; i++) {
        const v = L10 * Math.log(P[i] + 1e-30);
        out.rdDb[i] = v;
        acc += v;
      }
      floorDb = acc / P.length;
      for (let r = 0; r < nR; r++) {
        out.rangeDb[r] = L10 * Math.log(this.rangeP[r] + 1e-30);
        out.cutDb[r] = L10 * Math.log(P[r * M + cutBin] + 1e-30);
      }
      for (let i = 0; i < 4 * nR; i++) out.cutThrDb[i] = L10 * Math.log(this.cutThr[i] + 1e-30);
      const ra = this.raP;
      for (let i = 0; i < nR * A; i++) out.raDb[i] = L10 * Math.log(ra[i] + 1e-30);
      specFilled = this.spec.image(out.specDb, SPEC_COLS, this.spec.lastT, s.stft?.historySec ?? 2);
    }
    t0 = now();
    this.timings.pack = t0 - t1;

    const meta: FrameMeta = {
      frame: this.frame,
      time: this.time,
      nR,
      M,
      A,
      N,
      specCols: SPEC_COLS,
      specNfft: this.spec.rows,
      specWin: this.spec.win,
      specWinSec: this.spec.windowSec(),
      specDv: this.spec.velocityRes(d.lambda),
      specVSpan: this.spec.velocitySpan(d.lambda),
      specSpan: s.stft?.historySec ?? 2,
      specTEnd: this.spec.lastT,
      specFilled,
      specGapped: this.spec.gapped,
      cutBin,
      selRangeBin: selR,
      detections: this.det.dets.slice(0, this.det.count).map((x) => ({ ...x })),
      tracks: this.tracker.tracks.map((t) => ({ id: t.id, x: t.s[0], y: t.s[1], vx: t.s[2], vy: t.s[3], confirmed: t.confirmed, hist: t.hist.slice() })),
      truth,
      timings: { ...this.timings },
      cfarCount: cf.count,
      noiseFloorDb: floorDb,
      adcClipped: this.adcClipped,
      scene3d: s.emitScene3d === false ? undefined : this.scene.describe(this.time, d.fovDeg),
    };
    if (advance) this.advance();
    return meta;
  }

  /** Advance the scene time by one frame period; targets leaving the coverage restart from their initial state. */
  advance(): void {
    const dt = this.cfg.framePeriod;
    this.frame++;
    this.time += dt;
    const rMax = this.d.rMax,
      env = this.scene.env;
    for (let i = 0; i < this.targets.length; i++) {
      const t = this.targets[i];
      const e = this.scene.entries[i];
      const tt = this.time - e.t0;
      const st = e.target.traj.state(tt);
      t.x = st.p[0];
      t.y = st.p[1];
      if (st.p[2] !== 0 || t.type === 'drone' || t.type === 'bird' || t.type === 'point') t.z = st.p[2];
      const k = e.target.truthM(tt, env);
      const yM = k.R * Math.cos(k.phi) * Math.cos(k.theta);
      if (k.R > rMax * 1.02 || k.groundRange < 1 || yM < 0.5 || Math.abs(k.theta) * (180 / Math.PI) > 75 || (t.loopSec !== undefined && tt >= t.loopSec)) {
        const init = this.initial.find((q) => q.id === t.id);
        if (init) {
          Object.assign(t, init);
          this.scene.entries[i] = { target: new Target3D(legacyToSpec(t), env.mount), t0: this.time };
        }
      }
    }
  }
}
