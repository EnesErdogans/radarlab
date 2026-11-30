// T1 web-engine harness: drives the TypeScript Engine (web/src) headlessly on the
// benchmark scenes and writes docs/audit/T1/out/web_results.json (+ slow-time
// sequences for the micro-Doppler analysis done by scripts/web_analyze.py).
import { test } from 'vitest';
import { writeFileSync } from 'fs';
import { Engine } from '../../../../web/src/engine/engine';
import { PRESETS, defaultSettings, cloneConfig, type RadarConfig, type SimSettings } from '../../../../web/src/config/radar';
import { defaultTarget, type Target } from '../../../../web/src/sim/targets';
import { defaultScene } from '../../../../web/src/sim/scenes';

const OUT = new URL('../out/', import.meta.url).pathname;
const H = 1.0; // radar height (modelled by shifting targets, the engine has no mount height)
const deg = Math.PI / 180;

function settings(preset: keyof typeof PRESETS, over: Partial<SimSettings> = {}): SimSettings {
  const s = { ...defaultSettings(), ...PRESETS[preset].settings, exactNoise: true, cfarExact: true, ...over } as SimSettings;
  s.cfar = { ...defaultSettings().cfar, ...(PRESETS[preset].settings.cfar ?? {}) };
  return s;
}
// AWR1843-like 3TX (TX1 elevated by λ/2) × 4RX on the automotive preset timing
function awrCfg(): RadarConfig {
  const c = cloneConfig(PRESETS.automotive.cfg);
  c.txPos = [0, 1, 2];
  c.txPosZ = [0, 0.5, 0];
  c.rxPos = [0, 0.5, 1, 1.5];
  c.chirpPeriod = 40e-6;
  c.nChirps = 64;
  return c;
}
function truth(t: Target) {
  const R = Math.hypot(t.x, t.y, t.z);
  return { x: t.x, y: t.y, z: t.z, R, az: Math.atan2(t.x, t.y) / deg, el: Math.atan2(t.z, Math.hypot(t.x, t.y)) / deg, vr: (t.x * t.vx + t.y * t.vy + t.z * t.vz) / R };
}
const res: Record<string, unknown> = {};

function frameCase(name: string, cfg: RadarConfig, s: SimSettings, targets: Target[], nFrames = 1) {
  const e = new Engine(cfg, s, targets);
  e.selectedId = targets[0].id;
  let meta = e.runFrame(undefined, false, true);
  for (let i = 1; i < nFrames; i++) meta = e.runFrame(undefined, true, true);
  const rows = targets.map((t) => {
    const tr = truth(t);
    let best: any = null,
      bd = 1e9;
    for (const d of meta.detections) {
      const dd = Math.abs(d.range - tr.R) + 0.2 * Math.abs(d.velocity - tr.vr);
      if (dd < bd) {
        bd = dd;
        best = d;
      }
    }
    if (!best) return { truth: tr, det: null };
    return {
      truth: tr,
      det: { R: best.range, vr: best.velocity, az: best.azimuthDeg, angleDeg: best.angleDeg, el: best.elevDeg, x: best.x, y: best.y, z: best.z, snr: best.snrDb },
      err: { R: best.range - tr.R, vr: best.velocity - tr.vr, az: best.azimuthDeg - tr.az, el: best.elevDeg - tr.el, xyz: Math.hypot(best.x - tr.x, best.y - tr.y, best.z - tr.z), ground: Math.hypot(best.x, best.y) - Math.hypot(tr.x, tr.y), z: best.z - tr.z },
    };
  });
  res[name] = {
    nDet: meta.detections.length,
    rows,
    dets: meta.detections.map((d) => [d.range, d.velocity, d.azimuthDeg, d.elevDeg]),
    tracks: meta.tracks.filter((t) => t.confirmed).map((t) => ({ x: t.x, y: t.y, vx: t.vx, vy: t.vy })),
    truthNow: e.targets.map((t) => ({ x: t.x, y: t.y, z: t.z })),
  };
}

function microCase(name: string, targets: Target[], nFrames: number, over: Partial<SimSettings> = {}) {
  const cfg = cloneConfig(PRESETS.micro.cfg);
  cfg.framePeriod = cfg.nChirps * cfg.chirpPeriod; // gap-free slow time
  const e = new Engine(cfg, settings('micro', { snrRefDb: 25, mti: false, ...over }), targets);
  e.selectedId = targets[0].id;
  const re: number[] = [],
    im: number[] = [];
  const t0 = truth(targets[0]);
  for (let f = 0; f < nFrames; f++) {
    e.runFrame(undefined, true, true);
    const sr = (e as any).seqRe as Float64Array,
      si = (e as any).seqIm as Float64Array;
    for (let m = 0; m < cfg.nChirps; m++) {
      re.push(sr[m]);
      im.push(si[m]);
    }
  }
  // the engine's own spectrogram ring (what the UI shows)
  const sp = (e as any).spec;
  res[name] = { truth: t0, prf: 1 / cfg.chirpPeriod, lambda: 299792458 / cfg.fc, re, im, specNfft: sp.nfft, specWin: sp.win, specCols: sp.cols, specFilled: sp.filled, specHead: sp.head, spec: Array.from(sp.data as Float64Array) };
}

test('T1 web benchmark', () => {
  const auto = cloneConfig(PRESETS.automotive.cfg);
  const pt = (id: number, R: number, th: number, ph: number, vr = 0, rcs = 10): Target => {
    const u = [Math.sin(th * deg) * Math.cos(ph * deg), Math.cos(th * deg) * Math.cos(ph * deg), Math.sin(ph * deg)];
    return { ...defaultTarget('point', id), x: R * u[0], y: R * u[1], z: R * u[2], vx: vr * u[0], vy: vr * u[1], vz: vr * u[2], rcs };
  };
  // S1 corner reflector, static: UI default (MTI on) and MTI off
  for (const [cfg, tag] of [[awrCfg(), 'awr1843'], [auto, 'auto77']] as const) {
    frameCase(`S1_corner_${tag}_mtiOn`, cfg, settings('automotive', { snrRefDb: 25 }), [pt(1, 25, 20, 10)]);
    frameCase(`S1_corner_${tag}_mtiOff`, cfg, settings('automotive', { snrRefDb: 25, mti: false }), [pt(1, 25, 20, 10)]);
    frameCase(`S2_elev_offbore_${tag}`, cfg, settings('automotive', { snrRefDb: 25 }), [pt(1, 30, 35, 25, -3, 5)]);
  }
  // S3 drone hovering at 30 m altitude, ground 40 m, boresight and 30°
  for (const az of [0, 30]) {
    const d: Target = { ...defaultTarget('drone', 1), x: 40 * Math.sin(az * deg), y: 40 * Math.cos(az * deg), z: 30 - H, vx: 0, vy: 0, vz: 0 };
    frameCase(`S3_drone_hover30m_${az ? 'off30' : 'bore'}_drone24_mtiOn`, cloneConfig(PRESETS.drone.cfg), settings('drone', { snrRefDb: 20 }), [d]);
    frameCase(`S3_drone_hover30m_${az ? 'off30' : 'bore'}_drone24_mtiOff`, cloneConfig(PRESETS.drone.cfg), settings('drone', { snrRefDb: 20, mti: false }), [d]);
    frameCase(`S3_drone_hover30m_${az ? 'off30' : 'bore'}_awr1843`, awrCfg(), settings('automotive', { snrRefDb: 30, mti: false }), [d]);
  }
  // S4 climbing drone, 20 frames, tracker output vs truth
  frameCase('S4_drone_climb_awr1843', awrCfg(), settings('automotive', { snrRefDb: 30 }), [{ ...defaultTarget('drone', 1), x: 0, y: 20, z: 10 - H, vx: 0, vy: 0, vz: 3 }], 20);
  // S5 forward flight
  frameCase('S5_drone_forward_auto77', auto, settings('automotive', { snrRefDb: 30 }), [{ ...defaultTarget('drone', 1), x: 3, y: 40, z: 5 - H, vx: 0, vy: -10, vz: 0 }]);
  // S7 clutter + MTI
  for (const mti of [false, true]) frameCase(`S7_clutter_mti_${mti ? 'on' : 'off'}`, auto, settings('automotive', { snrRefDb: 25, mti, clutter: true }), [pt(1, 22, 15, 0, -1, 1), pt(2, 30, -10, 0, 0, 10)]);
  // P presets: default scenes, 10 frames
  for (const p of ['automotive', 'drone', 'micro'] as const) frameCase(`P_${p}`, cloneConfig(PRESETS[p].cfg), settings(p), defaultScene(p), 10);
  // micro-Doppler
  for (const [g, h, tag] of [[20, 0, 'level'], [15, 15, 'el45'], [8, 28, 'alt30m']] as const)
    microCase(`M1_drone_hover_${tag}`, [{ ...defaultTarget('drone', 1), x: 0, y: g, z: h, vx: 0, vy: 0, vz: 0, rpm: 5400, bladeLength: 0.12, rcs: 0.1 }], 40);
  microCase('M2_drone_climb', [{ ...defaultTarget('drone', 1), x: 0, y: 20, z: 5, vx: 0, vy: 0, vz: 3, rpm: 5400, rcs: 0.1 }], 40);
  microCase('M2_drone_forward', [{ ...defaultTarget('drone', 1), x: 0, y: 20, z: 5, vx: 0, vy: -8, vz: 0, rpm: 5400, rcs: 0.1 }], 10);
  for (const [vx, vy, x, tag] of [[0, -1.4, 0, 'towards'], [0, 1.4, 0, 'away'], [1.4, 0, -0.5, 'across90']] as const)
    microCase(`M3_ped_${tag}`, [{ ...defaultTarget('pedestrian', 1), x, y: 12, z: -H, vx, vy, vz: 0, rcs: 0.6 }], 300);
  for (const [y, z, vx, vy, tag] of [[15, 0, 0, -6, 'flap_level_headon'], [13, 7.5, 0, -6, 'flap_el30'], [15, 0, 6, 0, 'flap_level_side']] as const)
    microCase(`M5_bird_${tag}`, [{ ...defaultTarget('bird', 1), x: 0, y, z, vx, vy, vz: 0, flapHz: 6, rcs: 0.05 }], 160);
  writeFileSync(OUT + 'web_results.json', JSON.stringify(res));
});
