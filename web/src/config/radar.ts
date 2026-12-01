// Radar configuration, derived parameters and presets.
// Field names follow docs/PROJECT_BRIEF.md (camelCase). SI units internally.

import { defaultImpairments, type ImpairmentSettings } from '../sim/impairments';
import { defaultStft, type StftSettings } from '../dsp/spectrogram';
import presetsJson from '../../../shared/presets.json';
export const C0 = 299792458;

export type IqMode = 'complex' | 'real';

export interface RadarConfig {
  fc: number; // carrier start frequency [Hz]
  slope: number; // chirp slope [Hz/s]
  fs: number; // ADC sample rate [Hz]
  nSamples: number; // N, ADC samples per chirp (power of 2)
  adcStartTime: number; // [s]
  chirpPeriod: number; // Tc, ramp + idle, per TX [s]
  nChirps: number; // M, chirps per TX per frame (power of 2)
  txPos: number[]; // element x-positions [wavelengths]
  rxPos: number[];
  txPosZ?: number[];
  rxPosZ?: number[];
  framePeriod: number; // [s]
  iqMode: IqMode;
  /** Rev 2 (3d.md §2.5): tx/rx polarization unit vectors in the radar frame M; default [1,0,0] (horizontal). */
  polarization?: { tx: number[]; rx: number[] };
  /** Rev 2 (3d.md §1.3): radar mount pose {position, yaw, pitch, roll} (rad, or …Deg); missing ⇒ identity. */
  mount?: { position: number[]; yaw?: number; pitch?: number; roll?: number; yawDeg?: number; pitchDeg?: number; rollDeg?: number };
  /** TS-only extra: ramp duration [s] (for "ADC window > ramp" checks). Defaults to chirpPeriod. */
  rampTime?: number;
}

export interface Derived {
  lambda: number;
  nTx: number;
  nRx: number;
  nVirt: number; // K
  te: number; // effective chirp repetition per TX (nTx·Tc)
  adcTime: number; // N/fs
  bEff: number; // slope·N/fs
  bRamp: number; // slope·rampTime (swept bandwidth)
  rangeRes: number;
  rMax: number;
  nRangeBins: number; // N (complex) or N/2 (real)
  dv: number;
  vMax: number;
  frameActive: number; // M·Te
  virtPos: Float64Array; // K virtual positions (x, wavelengths)
  virtPosZ: Float64Array;
  arraySpacing: number; // minimum spacing of the virtual ULA [wavelengths]
  angleIdx: Int32Array; // ULA slot of each virtual channel (−1 = not used for azimuth)
  arrayLen: number; // max index + 1
  angleResDeg: number; // Δθ ≈ 1/(L·d) rad at boresight (Rayleigh, uniform array; same as README Table 2)
  dataRate: number; // bytes/s for 16-bit I/Q samples
  fovDeg: number; // unambiguous FOV half-angle (|sinθ| ≤ 1/(2d))
}

export function derive(cfg: RadarConfig): Derived {
  const lambda = C0 / cfg.fc;
  const nTx = cfg.txPos.length;
  const nRx = cfg.rxPos.length;
  const nVirt = nTx * nRx;
  const te = nTx * cfg.chirpPeriod;
  const adcTime = cfg.nSamples / cfg.fs;
  const bEff = cfg.slope * adcTime;
  const rampTime = cfg.rampTime ?? cfg.chirpPeriod;
  const complex = cfg.iqMode === 'complex';
  const rMaxComplex = (cfg.fs * C0) / (2 * cfg.slope);
  const virtPos = new Float64Array(nVirt);
  const virtPosZ = new Float64Array(nVirt);
  for (let t = 0; t < nTx; t++)
    for (let r = 0; r < nRx; r++) {
      const k = t * nRx + r;
      virtPos[k] = cfg.txPos[t] + cfg.rxPos[r];
      virtPosZ[k] = (cfg.txPosZ?.[t] ?? 0) + (cfg.rxPosZ?.[r] ?? 0);
    }
  // Azimuth ULA (same rule as the Python reference): channels in the lowest z-plane,
  // unique x positions (first channel in x-sorted stable order wins), spacing = min Δx.
  let zmin = Infinity;
  for (let k = 0; k < nVirt; k++) zmin = Math.min(zmin, virtPosZ[k]);
  const cand: number[] = [];
  for (let k = 0; k < nVirt; k++) if (Math.abs(virtPosZ[k] - zmin) < 1e-9) cand.push(k);
  cand.sort((a, b) => virtPos[a] - virtPos[b] || a - b);
  const sel: number[] = [];
  for (const k of cand) if (!sel.some((j) => Math.abs(virtPos[j] - virtPos[k]) < 1e-9)) sel.push(k);
  let dmin = Infinity;
  for (let i = 1; i < sel.length; i++) {
    const dd = virtPos[sel[i]] - virtPos[sel[i - 1]];
    if (dd > 1e-9 && dd < dmin) dmin = dd;
  }
  if (!isFinite(dmin)) dmin = 0.5;
  const pmin = sel.length ? virtPos[sel[0]] : 0;
  const angleIdx = new Int32Array(nVirt).fill(-1);
  let arrayLen = 1;
  for (const k of sel) {
    angleIdx[k] = Math.round((virtPos[k] - pmin) / dmin);
    arrayLen = Math.max(arrayLen, angleIdx[k] + 1);
  }
  const aperture = arrayLen * dmin;
  const angleResDeg = (Math.min(Math.PI / 2, 1 / aperture) * 180) / Math.PI;
  return {
    lambda,
    nTx,
    nRx,
    nVirt,
    te,
    adcTime,
    bEff,
    bRamp: cfg.slope * rampTime,
    rangeRes: C0 / (2 * bEff),
    rMax: complex ? rMaxComplex : rMaxComplex / 2,
    nRangeBins: complex ? cfg.nSamples : cfg.nSamples / 2,
    dv: lambda / (2 * cfg.nChirps * te),
    vMax: lambda / (4 * te),
    frameActive: cfg.nChirps * te,
    virtPos,
    virtPosZ,
    arraySpacing: dmin,
    angleIdx,
    arrayLen,
    angleResDeg,
    dataRate: (nVirt * cfg.nSamples * cfg.nChirps * (complex ? 4 : 2)) / cfg.framePeriod,
    fovDeg: (Math.asin(Math.min(1, 1 / (2 * dmin))) * 180) / Math.PI,
  };
}

/** Standard filled ULA: RX at 0.5λ spacing, TX at nRx·0.5λ spacing → K-element 0.5λ virtual ULA. */
export function ulaLayout(nTx: number, nRx: number): { txPos: number[]; rxPos: number[] } {
  return {
    txPos: Array.from({ length: nTx }, (_, t) => t * nRx * 0.5),
    rxPos: Array.from({ length: nRx }, (_, r) => r * 0.5),
  };
}

export type WindowType = 'hann' | 'hamming' | 'blackman' | 'rect';
export type CfarType = 'CA' | 'GO' | 'SO' | 'OS';
export type AmplitudeMode = 'snr' | 'physical';

export interface CfarParams {
  type: CfarType;
  pfa: number;
  guardR: number;
  guardD: number;
  trainR: number;
  trainD: number;
  osRank: number; // fraction, k = round(rank·N)
}

export interface PhysicalParams {
  ptDbm: number;
  gtDbi: number;
  grDbi: number;
  nfDb: number;
  lossDb: number;
  t0: number;
}

export interface SimSettings {
  amplitudeMode: AmplitudeMode;
  snrRefDb: number;
  refRange: number;
  physical: PhysicalParams;
  noise: boolean;
  seed: number;
  exactNoise: boolean; // exact sequential Box–Muller (tests) vs Gaussian pool (UI)
  mti: boolean;
  clutter: boolean;
  nClutter: number;
  rangeWindow: WindowType;
  dopplerWindow: WindowType;
  cfar: CfarParams;
  cfarExact: boolean; // OS-CFAR without the block prefilter (identical result, slower; tests)
  raWindow: WindowType; // angle window of the range–angle map (Python reference default: Hann)
  angleFft: number;
  maxDetections: number;
  /** Hardware impairments (roadmap A4); all off by default. */
  imp: ImpairmentSettings;
  /** Micro-Doppler STFT (window in ms, history, range gate; S2-F6/F7). */
  stft: StftSettings;
  /** Cross-target box occlusion (3d.md §2.7; default: own occluders only). */
  sceneOcclusion: boolean;
  /** Emit the §5.5 scene3d description with every frame. */
  emitScene3d: boolean;
}

/** Shared processing defaults (shared/presets.json › processingDefaults; 3d.md §6.3: MTI off, rect angle window, snrRef 20). */
interface SharedProcessing {
  mti?: boolean;
  rangeWindow?: WindowType;
  dopplerWindow?: WindowType;
  angleWindow?: WindowType;
  snrRefDb?: number;
  refRange?: number;
  amplitudeMode?: AmplitudeMode;
  cfar?: CfarParams;
}
interface SharedPreset {
  name: string;
  description: string;
  config: Record<string, any>;
  mount?: { position: number[]; yawDeg?: number; pitchDeg?: number; rollDeg?: number };
  processing?: SharedProcessing;
}
interface SharedPresetsFile {
  processingDefaults: SharedProcessing;
  presets: SharedPreset[];
}

const SHARED_PRESETS = presetsJson as unknown as SharedPresetsFile;

/** Map shared processing fields onto SimSettings fields. */
export function processingToSettings(p: SharedProcessing): Partial<SimSettings> {
  const o: Partial<SimSettings> = {};
  if (p.mti !== undefined) o.mti = p.mti;
  if (p.rangeWindow) o.rangeWindow = p.rangeWindow;
  if (p.dopplerWindow) o.dopplerWindow = p.dopplerWindow;
  if (p.angleWindow) o.raWindow = p.angleWindow;
  if (p.snrRefDb !== undefined) o.snrRefDb = p.snrRefDb;
  if (p.refRange !== undefined) o.refRange = p.refRange;
  if (p.amplitudeMode) o.amplitudeMode = p.amplitudeMode;
  if (p.cfar) o.cfar = { ...p.cfar };
  return o;
}

export function defaultSettings(): SimSettings {
  return {
    amplitudeMode: 'snr',
    snrRefDb: 20,
    refRange: 10,
    physical: { ptDbm: 12, gtDbi: 10, grDbi: 10, nfDb: 12, lossDb: 3, t0: 290 },
    noise: true,
    seed: 1,
    exactNoise: false,
    mti: false,
    clutter: false,
    nClutter: 24,
    rangeWindow: 'hann',
    dopplerWindow: 'hann',
    cfar: { type: 'CA', pfa: 1e-5, guardR: 2, guardD: 2, trainR: 8, trainD: 4, osRank: 0.75 },
    cfarExact: false,
    raWindow: 'rect',
    angleFft: 64,
    maxDetections: 256,
    imp: defaultImpairments(),
    stft: defaultStft(),
    sceneOcclusion: false,
    emitScene3d: true,
    ...processingToSettings(SHARED_PRESETS.processingDefaults),
  };
}

/** Preset names = shared/presets.json names (single source of truth, S7-F3). */
export type PresetId = 'automotive_77ghz' | 'awr1843_like' | 'drone_24ghz' | 'micro_doppler_24ghz' | 'web_automotive_short' | 'web_drone_1tx' | 'web_micro_doppler_duty';
/** Short aliases kept for URLs (?preset=micro) and old code; the Python values win for these names. */
export const PRESET_ALIASES = { automotive: 'automotive_77ghz', drone: 'drone_24ghz', micro: 'micro_doppler_24ghz' } as const;
export type PresetAlias = keyof typeof PRESET_ALIASES;

export function resolvePresetId(id: string | null | undefined): PresetId | null {
  if (!id) return null;
  if (id in PRESET_ALIASES) return PRESET_ALIASES[id as PresetAlias];
  return SHARED_PRESETS.presets.some((p) => p.name === id) ? (id as PresetId) : null;
}

/** Scene family of a preset (default target scene). */
export type SceneFamily = 'automotive' | 'drone' | 'micro';
export const PRESET_FAMILY: Record<PresetId, SceneFamily> = {
  automotive_77ghz: 'automotive',
  awr1843_like: 'automotive',
  web_automotive_short: 'automotive',
  drone_24ghz: 'drone',
  web_drone_1tx: 'drone',
  micro_doppler_24ghz: 'micro',
  web_micro_doppler_duty: 'micro',
};

export interface Preset {
  id: PresetId;
  name: { en: string; tr: string };
  description: string;
  cfg: RadarConfig;
  settings: Partial<SimSettings>;
  /** The shared JSON entry the preset was built from. */
  shared: SharedPreset;
}

const PRESET_NAMES: Record<PresetId, { en: string; tr: string }> = {
  automotive_77ghz: { en: 'Automotive 77 GHz (2TX×4RX)', tr: 'Otomotiv 77 GHz (2TX×4RX)' },
  awr1843_like: { en: 'AWR1843-like 77 GHz (3TX×4RX, elevation)', tr: 'AWR1843 benzeri 77 GHz (3TX×4RX, yükseklik)' },
  drone_24ghz: { en: 'Drone surveillance 24 GHz (2TX×4RX)', tr: 'Drone gözetleme 24 GHz (2TX×4RX)' },
  micro_doppler_24ghz: { en: 'Micro-Doppler 24 GHz (continuous chirps)', tr: 'Mikro-Doppler 24 GHz (sürekli chirp)' },
  web_automotive_short: { en: 'Automotive 77 GHz short range (old web)', tr: 'Otomotiv 77 GHz kısa menzil (eski web)' },
  web_drone_1tx: { en: 'Drone 24 GHz 1TX×4RX (old web)', tr: 'Drone 24 GHz 1TX×4RX (eski web)' },
  web_micro_doppler_duty: { en: 'Micro-Doppler 24 GHz, 10 % duty (gaps)', tr: 'Mikro-Doppler 24 GHz, %10 doluluk (boşluklu)' },
};

/** shared preset config (camelCase RadarConfig fields + physical budget) → TS RadarConfig + settings. */
export function presetFromShared(p: SharedPreset, defaults: SharedProcessing): Preset {
  const c = p.config;
  const cfg: RadarConfig = {
    fc: c.fc,
    slope: c.slope,
    fs: c.fs,
    nSamples: c.nSamples,
    adcStartTime: c.adcStartTime ?? 0,
    chirpPeriod: c.chirpPeriod,
    nChirps: c.nChirps,
    txPos: c.txPos.slice(),
    rxPos: c.rxPos.slice(),
    framePeriod: c.framePeriod,
    iqMode: c.iqMode ?? 'complex',
    rampTime: c.chirpPeriod - (c.idleTime ?? 0),
  };
  if (c.txPosZ) cfg.txPosZ = c.txPosZ.slice();
  if (c.rxPosZ) cfg.rxPosZ = c.rxPosZ.slice();
  if (c.polarization) cfg.polarization = c.polarization;
  if (p.mount) cfg.mount = { position: p.mount.position.slice(), yawDeg: p.mount.yawDeg ?? 0, pitchDeg: p.mount.pitchDeg ?? 0, rollDeg: p.mount.rollDeg ?? 0 };
  const settings: Partial<SimSettings> = processingToSettings({ ...defaults, ...(p.processing ?? {}) });
  settings.physical = {
    ptDbm: c.txPowerDbm ?? 12,
    gtDbi: c.txGainDbi ?? 10,
    grDbi: c.rxGainDbi ?? 10,
    nfDb: c.noiseFigureDb ?? 12,
    lossDb: c.systemLossDb ?? 3,
    t0: 290,
  };
  const id = p.name as PresetId;
  return { id, name: PRESET_NAMES[id] ?? { en: p.name, tr: p.name }, description: p.description, cfg, settings, shared: p };
}

export const PRESETS = Object.fromEntries(SHARED_PRESETS.presets.map((p) => [p.name, presetFromShared(p, SHARED_PRESETS.processingDefaults)])) as Record<PresetId, Preset> &
  Record<PresetAlias, Preset>;
for (const [a, id] of Object.entries(PRESET_ALIASES)) Object.defineProperty(PRESETS, a, { value: PRESETS[id], enumerable: false });
/** Preset ids in file order (UI list). */
export const PRESET_IDS = Object.keys(PRESETS) as PresetId[];

export function cloneConfig(c: RadarConfig): RadarConfig {
  return JSON.parse(JSON.stringify(c));
}

export function isPow2(n: number): boolean {
  return n > 0 && (n & (n - 1)) === 0;
}

export interface Warning {
  key: string; // i18n key
  args?: Record<string, string>;
  level: 'warn' | 'error';
}

export interface TargetSummary {
  name: string;
  range: number;
  vr: number;
  maxMicroSpeed: number; // max |radial| speed of any scatterer (micro-Doppler)
  azDeg: number;
}

export function checkWarnings(cfg: RadarConfig, d: Derived, targets: TargetSummary[]): Warning[] {
  const w: Warning[] = [];
  const ramp = cfg.rampTime ?? cfg.chirpPeriod;
  if (cfg.adcStartTime + d.adcTime > ramp * (1 + 1e-9))
    w.push({ key: 'warnAdcRamp', level: 'error', args: { adc: ((cfg.adcStartTime + d.adcTime) * 1e6).toFixed(1), ramp: (ramp * 1e6).toFixed(1) } });
  if (ramp > cfg.chirpPeriod * (1 + 1e-9)) w.push({ key: 'warnRampTc', level: 'error' });
  if (d.frameActive > cfg.framePeriod) w.push({ key: 'warnFrame', level: 'error', args: { act: (d.frameActive * 1e3).toFixed(2) } });
  if (!isPow2(cfg.nSamples) || !isPow2(cfg.nChirps)) w.push({ key: 'warnPow2', level: 'error' });
  for (const t of targets) {
    if (t.range > d.rMax) w.push({ key: 'warnRmax', level: 'warn', args: { name: t.name, r: t.range.toFixed(1) } });
    if (Math.abs(t.vr) > d.vMax) w.push({ key: 'warnVel', level: 'warn', args: { name: t.name, v: t.vr.toFixed(1) } });
    else if (t.maxMicroSpeed > d.vMax) w.push({ key: 'warnMicro', level: 'warn', args: { name: t.name, v: t.maxMicroSpeed.toFixed(1) } });
    if (Math.abs(t.azDeg) > d.fovDeg) w.push({ key: 'warnFov', level: 'warn', args: { name: t.name } });
  }
  return w;
}
