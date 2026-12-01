// Material library (docs/design/3d.md §3.1–3.2): ε(f) for every model type and the (normalized)
// reflection coefficients used by the polarization/material factor m (§2.5).
// The data lives in shared/materials.json (single source of truth, read by both engines).

import { type Complex, cx } from './complex';
import { type Layer, type Medium, type Reflection, layeredGamma, normalizeGamma } from './fresnel';

export const EPS0 = 8.8541878128e-12;
export const AIR_EPS: Complex = Object.freeze({ re: 1, im: 0 });

export type MaterialModel =
  | { type: 'pec' }
  | { type: 'constant'; eps: [number, number] }
  | { type: 'conductor'; sigma: number; sigmaPerp?: number; epsInf?: number }
  | { type: 'debye'; epsInf: number; epsS: number; fRelaxGHz: number; sigma?: number }
  | { type: 'itu'; a: number; b: number; c: number; d: number; validGHz?: [number, number] }
  | { type: 'table'; fGHz: number[]; eps: [number, number][] }
  | { type: 'layered'; layers: ({ eps: [number, number]; thickness: number } | { material: string; thickness: number })[]; backing: string }
  | { type: 'alias'; base: string };

export interface MaterialEntry {
  id: string;
  name?: string;
  model: MaterialModel;
  source?: string;
  quality?: string;
}

export interface MaterialsFile {
  schemaVersion?: number;
  conventionVersion?: number;
  materials: MaterialEntry[];
}

const condEps = (sigma: number, epsInf: number, fHz: number): Complex => cx(epsInf, -sigma / (2 * Math.PI * fHz * EPS0));

export class MaterialLibrary {
  private byId = new Map<string, MaterialEntry>();
  /** Warnings collected while evaluating (e.g. ITU model outside its valid range). */
  readonly warnings: string[] = [];

  constructor(file: MaterialsFile) {
    for (const m of file.materials) this.byId.set(m.id, m);
  }

  ids(): string[] {
    return [...this.byId.keys()];
  }

  has(id: string): boolean {
    return this.byId.has(id);
  }

  /** Model after resolving aliases. */
  model(id: string): MaterialModel {
    const seen = new Set<string>();
    let e = this.byId.get(id);
    while (e && e.model.type === 'alias') {
      if (seen.has(e.id)) throw new Error(`material alias loop at '${id}'`);
      seen.add(e.id);
      e = this.byId.get(e.model.base);
    }
    if (!e) throw new Error(`unknown material '${id}'`);
    return e.model;
  }

  /** Anisotropic (σ∥ ≠ σ⊥) conductor, e.g. CFRP. */
  isAnisotropic(id: string): boolean {
    const m = this.model(id);
    return m.type === 'conductor' && m.sigmaPerp !== undefined && m.sigmaPerp !== m.sigma;
  }

  /** Complex permittivity at f [Hz] ('pec' for a perfect conductor). perp → σ⊥ of an anisotropic conductor. */
  eps(id: string, fHz: number, perp = false): Medium {
    const m = this.model(id);
    const fG = fHz / 1e9;
    switch (m.type) {
      case 'pec':
        return 'pec';
      case 'constant':
        return cx(m.eps[0], m.eps[1]);
      case 'conductor':
        return condEps(perp && m.sigmaPerp !== undefined ? m.sigmaPerp : m.sigma, m.epsInf ?? 1, fHz);
      case 'debye': {
        // ε∞ + (εs − ε∞)/(1 + j f/f_r) − jσ/(2πfε0)
        const x = fG / m.fRelaxGHz,
          den = 1 + x * x,
          de = m.epsS - m.epsInf;
        return cx(m.epsInf + de / den, (-de * x) / den - (m.sigma ?? 0) / (2 * Math.PI * fHz * EPS0));
      }
      case 'itu': {
        if (m.validGHz && (fG < m.validGHz[0] || fG > m.validGHz[1])) {
          const w = `material '${id}': ITU model evaluated at ${fG} GHz outside its valid range [${m.validGHz[0]}, ${m.validGHz[1]}] GHz`;
          if (!this.warnings.includes(w)) this.warnings.push(w);
        }
        return cx(m.a * Math.pow(fG, m.b), (-17.98 * m.c * Math.pow(fG, m.d)) / fG);
      }
      case 'table': {
        const f = m.fGHz,
          e = m.eps,
          n = f.length;
        if (fG <= f[0]) return cx(e[0][0], e[0][1]);
        if (fG >= f[n - 1]) return cx(e[n - 1][0], e[n - 1][1]);
        let i = 0;
        while (fG > f[i + 1]) i++;
        const w = (fG - f[i]) / (f[i + 1] - f[i]);
        return cx(e[i][0] + w * (e[i + 1][0] - e[i][0]), e[i][1] + w * (e[i + 1][1] - e[i][1]));
      }
      case 'layered':
        throw new Error(`material '${id}' is layered: it has no single ε (use gamma())`);
      default:
        throw new Error(`material '${id}': unknown model type`);
    }
  }

  private layerStack(id: string, fHz: number, perp: boolean): { layers: Layer[]; backing: Medium } {
    const m = this.model(id);
    if (m.type !== 'layered') {
      const e = this.eps(id, fHz, perp);
      return { layers: [], backing: e };
    }
    const layers: Layer[] = m.layers.map((L) => {
      let e: Medium;
      if ('eps' in L) e = cx(L.eps[0], L.eps[1]);
      else e = this.eps(L.material, fHz, perp);
      if (e === 'pec') throw new Error(`material '${id}': a PEC layer is not allowed (use backing: "pec")`);
      return { eps: e, thickness: L.thickness };
    });
    let backing: Medium;
    if (m.backing === 'air') backing = AIR_EPS;
    else if (m.backing === 'pec') backing = 'pec';
    else backing = this.eps(m.backing, fHz, perp);
    return { layers, backing };
  }

  /** Raw Fresnel/layered Γ_TE, Γ_TM at incidence θ0 [rad] from air. */
  gamma(id: string, fHz: number, theta0: number, perp = false): Reflection {
    const { layers, backing } = this.layerStack(id, fHz, perp);
    return layeredGamma(layers, backing, fHz, theta0);
  }

  /** Normalized Γ̃_TE = −Γ_TE, Γ̃_TM = Γ_TM (PEC → 1, 1). */
  gammaN(id: string, fHz: number, theta0: number, perp = false): Reflection {
    return normalizeGamma(this.gamma(id, fHz, theta0, perp));
  }
}
