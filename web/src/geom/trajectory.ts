// Closed-form trajectories (docs/design/3d.md §2.2): cv / ca / ct / waypoints → p, v, a, s(t).

import type { Vec3 } from '../em/vec';

export interface TrajState {
  p: Vec3;
  v: Vec3;
  a: Vec3;
  /** Travelled distance s(t) = ∫|v|dt (null if undefined, e.g. ca with a ∦ v0). */
  s: number | null;
}

export interface Trajectory {
  readonly type: string;
  state(t: number): TrajState;
  /** Piecewise-constant horizontal speed segments [t_start, t_end, V_h] (null if not piecewise constant). */
  speedProfile(): [number, number, number][] | null;
}

export type TrajectorySpec =
  | { type: 'cv'; p0: number[]; v0?: number[] }
  | { type: 'ca'; p0: number[]; v0?: number[]; a?: number[] }
  | { type: 'ct'; p0: number[]; speed: number; heading0?: number; heading0Deg?: number; turnRate?: number; turnRateDeg?: number; climbRate?: number }
  | { type: 'waypoints'; points: number[][]; speeds: number[]; turnRadius?: number };

const v3 = (a: number[] | undefined): Vec3 => (a ? [a[0] ?? 0, a[1] ?? 0, a[2] ?? 0] : [0, 0, 0]);

class CaTrajectory implements Trajectory {
  readonly type: string;
  private p0: Vec3;
  private v0: Vec3;
  private a: Vec3;
  private dir: Vec3 | null; // unit direction when a ∥ v0 or v0 = 0
  constructor(type: string, p0: Vec3, v0: Vec3, a: Vec3) {
    this.type = type;
    this.p0 = p0;
    this.v0 = v0;
    this.a = a;
    const nv = Math.hypot(...v0),
      na = Math.hypot(...a);
    if (na === 0 || nv === 0) {
      const ref = nv > 0 ? v0 : na > 0 ? a : ([0, 1, 0] as Vec3);
      const n = Math.hypot(...ref);
      this.dir = [ref[0] / n, ref[1] / n, ref[2] / n];
    } else {
      const cx = v0[1] * a[2] - v0[2] * a[1],
        cy = v0[2] * a[0] - v0[0] * a[2],
        cz = v0[0] * a[1] - v0[1] * a[0];
      this.dir = Math.hypot(cx, cy, cz) <= 1e-12 * nv * na ? [v0[0] / nv, v0[1] / nv, v0[2] / nv] : null;
    }
  }
  state(t: number): TrajState {
    const { p0, v0, a } = this;
    const p: Vec3 = [p0[0] + v0[0] * t + 0.5 * a[0] * t * t, p0[1] + v0[1] * t + 0.5 * a[1] * t * t, p0[2] + v0[2] * t + 0.5 * a[2] * t * t];
    const v: Vec3 = [v0[0] + a[0] * t, v0[1] + a[1] * t, v0[2] + a[2] * t];
    let s: number | null = null;
    if (this.dir) {
      const d = this.dir;
      // same convention as the Python reference: signed distance along the line (no reversal handling)
      s = (v0[0] * d[0] + v0[1] * d[1] + v0[2] * d[2]) * t + 0.5 * (a[0] * d[0] + a[1] * d[1] + a[2] * d[2]) * t * t;
    }
    return { p, v, a: [a[0], a[1], a[2]], s };
  }
  speedProfile(): [number, number, number][] | null {
    if (this.a[0] !== 0 || this.a[1] !== 0) return null;
    return [[-Infinity, Infinity, Math.hypot(this.v0[0], this.v0[1])]];
  }
}

class CtTrajectory implements Trajectory {
  readonly type = 'ct';
  constructor(
    private p0: Vec3,
    private V: number,
    private psi0: number,
    private w: number,
    private climb: number,
  ) {}
  state(t: number): TrajState {
    const { p0, V, psi0, w, climb } = this;
    const psi = psi0 + w * t;
    const sp = Math.sin(psi),
      cp = Math.cos(psi);
    let x: number, y: number;
    if (Math.abs(w) < 1e-9) {
      x = p0[0] + V * t * Math.sin(psi0);
      y = p0[1] + V * t * Math.cos(psi0);
    } else {
      x = p0[0] + (V / w) * (Math.cos(psi0) - cp);
      y = p0[1] + (V / w) * (sp - Math.sin(psi0));
    }
    return {
      p: [x, y, p0[2] + climb * t],
      v: [V * sp, V * cp, climb],
      a: [V * w * cp, -V * w * sp, 0],
      s: Math.sqrt(V * V + climb * climb) * t,
    };
  }
  speedProfile(): [number, number, number][] {
    return [[-Infinity, Infinity, Math.abs(this.V)]];
  }
}

interface WpSeg {
  kind: 'line' | 'arc';
  s0: number; // horizontal arc-length start
  len: number;
  // line: start point + unit dir
  x0: number;
  y0: number;
  dx: number;
  dy: number;
  // arc: centre, radius, entry heading, turn sign
  cx: number;
  cy: number;
  r: number;
  psiIn: number;
  sg: number;
}

class WaypointTrajectory implements Trajectory {
  readonly type = 'waypoints';
  private segs: WpSeg[] = [];
  private st: number[] = []; // stations s_i
  private z: number[];
  private V: number[];
  private tSt: number[] = []; // time at each station
  private sEnd: number;
  constructor(points: number[][], speeds: number[], turnRadius: number) {
    const n = points.length;
    if (n < 2) throw new Error('waypoints: need at least 2 points');
    if (speeds.length !== n - 1) throw new Error('waypoints: speeds must have n−1 entries');
    this.z = points.map((p) => p[2] ?? 0);
    this.V = speeds.slice();
    const dirs: [number, number][] = [],
      lens: number[] = [];
    for (let i = 0; i < n - 1; i++) {
      const dx = points[i + 1][0] - points[i][0],
        dy = points[i + 1][1] - points[i][1];
      const L = Math.hypot(dx, dy);
      if (L === 0) throw new Error('waypoints: leg with zero horizontal length');
      dirs.push([dx / L, dy / L]);
      lens.push(L);
    }
    // fillets at interior points
    const T = new Array<number>(n).fill(0),
      R = new Array<number>(n).fill(0),
      D = new Array<number>(n).fill(0);
    for (let i = 1; i < n - 1; i++) {
      const [ax, ay] = dirs[i - 1],
        [bx, by] = dirs[i];
      const delta = Math.atan2(ax * by - ay * bx, ax * bx + ay * by);
      D[i] = delta;
      if (Math.abs(delta) < 1e-12) continue;
      const th = Math.tan(Math.abs(delta) / 2);
      R[i] = Math.min(turnRadius, (0.5 * Math.min(lens[i - 1], lens[i])) / th);
      T[i] = R[i] * th;
    }
    let s = 0;
    this.st.push(0);
    for (let i = 0; i < n - 1; i++) {
      const [dx, dy] = dirs[i];
      const sx = points[i][0] + T[i] * dx,
        sy = points[i][1] + T[i] * dy;
      const lineLen = lens[i] - T[i] - T[i + 1];
      this.segs.push({ kind: 'line', s0: s, len: lineLen, x0: sx, y0: sy, dx, dy, cx: 0, cy: 0, r: 0, psiIn: 0, sg: 0 });
      s += lineLen;
      if (i + 1 < n - 1) {
        const j = i + 1;
        if (R[j] > 0) {
          const sg = Math.sign(D[j]);
          const ax = points[j][0] - T[j] * dx,
            ay = points[j][1] - T[j] * dy;
          // n_left(d) = (−d_y, d_x); centre = A + sg·r·n_left(d_in)
          const cx = ax + sg * R[j] * -dy,
            cy = ay + sg * R[j] * dx;
          const arcLen = R[j] * Math.abs(D[j]);
          this.segs.push({ kind: 'arc', s0: s, len: arcLen, x0: ax, y0: ay, dx, dy, cx, cy, r: R[j], psiIn: Math.atan2(dx, dy), sg });
          this.st.push(s + arcLen / 2);
          s += arcLen;
        } else this.st.push(s);
      }
    }
    this.st.push(s);
    this.sEnd = s;
    this.tSt.push(0);
    for (let i = 0; i < n - 1; i++) this.tSt.push(this.tSt[i] + (this.st[i + 1] - this.st[i]) / this.V[i]);
  }
  speedProfile(): [number, number, number][] {
    const n = this.z.length;
    const segs: [number, number, number][] = [[-Infinity, 0, 0]];
    for (let i = 0; i < n - 1; i++) segs.push([this.tSt[i], this.tSt[i + 1], this.V[i]]);
    segs.push([this.tSt[n - 1], Infinity, 0]);
    return segs;
  }
  private horiz(s: number): { x: number; y: number; psi: number; arc: WpSeg | null } {
    const segs = this.segs;
    let k = 0;
    while (k < segs.length - 1 && s >= segs[k].s0 + segs[k].len) k++;
    const g = segs[k];
    const u = s - g.s0;
    if (g.kind === 'line') return { x: g.x0 + u * g.dx, y: g.y0 + u * g.dy, psi: Math.atan2(g.dx, g.dy), arc: null };
    const psi = g.psiIn - (g.sg * u) / g.r;
    const dx = Math.sin(psi),
      dy = Math.cos(psi);
    return { x: g.cx - g.sg * g.r * -dy, y: g.cy - g.sg * g.r * dx, psi, arc: g };
  }
  state(t: number): TrajState {
    const n = this.z.length;
    const tEnd = this.tSt[n - 1];
    let i: number, s: number;
    let hold = false;
    if (t >= tEnd) {
      i = n - 2;
      s = this.sEnd;
      hold = true;
    } else if (t < 0) {
      // before the start the state holds at the first point (v = 0), as the Python reference
      i = 0;
      s = 0;
      hold = true;
    } else {
      i = 0;
      while (i < n - 2 && t >= this.tSt[i + 1]) i++;
      s = this.st[i] + this.V[i] * (t - this.tSt[i]);
    }
    const ds = this.st[i + 1] - this.st[i];
    const slope = (this.z[i + 1] - this.z[i]) / ds;
    const z = this.z[i] + slope * (s - this.st[i]);
    const h = this.horiz(s);
    // travelled distance: Σ horizontal length·√(1 + slope²) over completed legs + the partial leg
    let dist = 0;
    for (let j = 0; j < i; j++) {
      const sl = (this.z[j + 1] - this.z[j]) / (this.st[j + 1] - this.st[j]);
      dist += (this.st[j + 1] - this.st[j]) * Math.sqrt(1 + sl * sl);
    }
    dist += (s - this.st[i]) * Math.sqrt(1 + slope * slope);
    if (hold) return { p: [h.x, h.y, z], v: [0, 0, 0], a: [0, 0, 0], s: dist };
    const V = this.V[i];
    const v: Vec3 = [V * Math.sin(h.psi), V * Math.cos(h.psi), V * slope];
    let a: Vec3 = [0, 0, 0];
    if (h.arc) {
      const g = h.arc,
        ac = (V * V) / g.r;
      const rx = g.cx - h.x,
        ry = g.cy - h.y,
        rn = Math.hypot(rx, ry);
      a = [(ac * rx) / rn, (ac * ry) / rn, 0];
    }
    return { p: [h.x, h.y, z], v, a, s: dist };
  }
}

export function makeTrajectory(spec: TrajectorySpec): Trajectory {
  switch (spec.type) {
    case 'cv':
      return new CaTrajectory('cv', v3(spec.p0), v3(spec.v0), [0, 0, 0]);
    case 'ca':
      return new CaTrajectory('ca', v3(spec.p0), v3(spec.v0), v3(spec.a));
    case 'ct': {
      const psi0 = spec.heading0 ?? (spec.heading0Deg ?? 0) * (Math.PI / 180);
      const w = spec.turnRate ?? (spec.turnRateDeg ?? 0) * (Math.PI / 180);
      return new CtTrajectory(v3(spec.p0), spec.speed, psi0, w, spec.climbRate ?? 0);
    }
    case 'waypoints':
      return new WaypointTrajectory(spec.points, spec.speeds, spec.turnRadius ?? 2.0);
    default:
      throw new Error(`unknown trajectory type '${(spec as { type: string }).type}'`);
  }
}
