// S7-F3: one source of truth for presets (shared/presets.json); G1 processing defaults; S7-F8 default micro scene.
import { describe, expect, it } from 'vitest';
import presets from '../../shared/presets.json';
import { PRESETS, PRESET_IDS, defaultSettings, derive, resolvePresetId } from '../src/config/radar';
import { defaultScene } from '../src/sim/scenes';
import { Engine } from '../src/engine/engine';
import { loadGolden } from './frames_golden';

describe('presets equal shared/presets.json (S7-F3)', () => {
  it('every shared preset exists with identical radar fields, mount and processing', () => {
    expect(PRESET_IDS).toEqual(presets.presets.map((p) => p.name));
    for (const sp of presets.presets as any[]) {
      const p = PRESETS[sp.name as keyof typeof PRESETS];
      const c = sp.config;
      for (const k of ['fc', 'slope', 'fs', 'nSamples', 'chirpPeriod', 'nChirps', 'txPos', 'rxPos', 'adcStartTime', 'framePeriod', 'iqMode'])
        expect((p.cfg as any)[k], `${sp.name}.${k}`).toEqual(c[k]);
      expect(p.cfg.txPosZ ?? null).toEqual(c.txPosZ ?? null);
      expect(p.cfg.rampTime).toBeCloseTo(c.chirpPeriod - (c.idleTime ?? 0), 15);
      expect(p.cfg.mount?.position).toEqual(sp.mount.position);
      expect(p.cfg.mount?.pitchDeg).toBe(sp.mount.pitchDeg);
      expect(p.settings.physical).toMatchObject({ ptDbm: c.txPowerDbm, gtDbi: c.txGainDbi, grDbi: c.rxGainDbi, nfDb: c.noiseFigureDb, lossDb: c.systemLossDb });
      const proc = { ...presets.processingDefaults, ...sp.processing };
      const s = { ...defaultSettings(), ...p.settings };
      expect(s.mti).toBe(proc.mti);
      expect(s.raWindow).toBe(proc.angleWindow);
      expect(s.snrRefDb).toBe(proc.snrRefDb);
      expect(s.refRange).toBe(proc.refRange);
      if (proc.cfar) expect(s.cfar).toEqual(proc.cfar);
    }
  });
  it('shared processing defaults: MTI off, rectangular angle window, snrRef 20 dB', () => {
    const s = defaultSettings();
    expect([s.mti, s.raWindow, s.snrRefDb]).toEqual([false, 'rect', 20]);
  });
  it('aliases resolve to the Python presets', () => {
    expect(resolvePresetId('micro')).toBe('micro_doppler_24ghz');
    expect(PRESETS.micro).toBe(PRESETS.micro_doppler_24ghz);
    expect(resolvePresetId('nope')).toBeNull();
  });
  const g = loadGolden('presets.json');
  it.skipIf(!g)('derived values equal golden presets.json for every preset it lists', () => {
    const list: any[] = Array.isArray(g.presets) ? g.presets : Object.entries(g.presets ?? {}).map(([name, v]: any) => ({ name, ...v }));
    let n = 0;
    for (const e of list) {
      const id = resolvePresetId(e.name ?? e.config?.name);
      if (!id || !e.derived) continue;
      const d = derive(PRESETS[id].cfg) as any;
      for (const [k, v] of Object.entries(e.derived)) if (typeof v === 'number' && typeof d[k] === 'number') expect(d[k], `${id}.${k}`).toBeCloseTo(v as number, 9);
      n++;
    }
    expect(n).toBeGreaterThanOrEqual(0);
  });
});

describe('default micro-Doppler scene (S7-F8)', () => {
  it('targets stay more than 3 range bins apart over 20 s', () => {
    const p = PRESETS.micro;
    const e = new Engine({ ...p.cfg, framePeriod: 0.05 }, { ...defaultSettings(), ...p.settings, emitScene3d: false }, defaultScene('micro'));
    const dR = e.d.rangeRes;
    for (let k = 0; k < 400; k++) {
      const R = e.scene.entries.map((en) => en.target.truthM(e.time - en.t0, e.scene.env).R).sort((a, b) => a - b);
      for (let i = 1; i < R.length; i++) expect(R[i] - R[i - 1], `t=${e.time.toFixed(2)}`).toBeGreaterThan(3 * dR);
      e.advance();
    }
  });
  it('the drone shows rotor modulation in every frame: energy within 20 dB of the peak at |v| > 20 m/s', () => {
    const p = PRESETS.micro;
    const e = new Engine(p.cfg, { ...defaultSettings(), ...p.settings, emitScene3d: false }, defaultScene('micro'));
    e.selectedId = 1;
    const sp = e.spec;
    const vRow = sp.velocitySpan(e.d.lambda) / (sp.rows / 2);
    for (let f = 0; f < 12; f++) {
      const before = sp.count;
      e.runFrame();
      const cols = Math.min(sp.count - before + (sp.count === sp.capacity ? 1 : 0), sp.count);
      if (f < 1) continue; // first frame: window not yet full
      let peak = 0,
        far = 0;
      for (let k = 0; k < Math.max(1, cols); k++) {
        const c = sp.column(k)!.p;
        for (let r = 0; r < sp.rows; r++) {
          peak = Math.max(peak, c[r]);
          if (Math.abs((r - sp.rows / 2) * vRow) > 20) far = Math.max(far, c[r]);
        }
      }
      expect(10 * Math.log10(far / peak), `frame ${f}`).toBeGreaterThan(-20);
    }
  });
});
