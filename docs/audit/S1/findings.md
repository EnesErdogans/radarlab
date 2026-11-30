# S1 findings: 3-D geometry and signal model

Auditor S1, 2026-11-30. Brief: `docs/audit/S1/expert_brief.md`. Scripts are in `/tmp/audit/S1/` (`beat_exact.py`, `drone_alt.py`, `cone.py`, `track_alt.py`) and are not in the repository. `docs/audit/professor_notes.md` did not exist at the start of the audit or when these findings were written.

Counts: **1 critical, 3 major, 5 minor.** Positive verifications are listed at the end.

---

## S1-F1 (critical, 2-D/geometry): both trackers treat slant range as ground range and discard elevation and v_z

**Evidence.**
- `python/src/radarlab/track/ekf.py:9-11` uses state [px, py, vx, vy] and h = (√(px²+py²), atan2, (px·vx+py·vy)/R).
- `pipeline.py:104-106` (`measurements_from_points`) feeds the point-cloud **slant** `range` and drops `z` and `elevation`.
- `web/src/track/tracker.ts:159-172` is the same 2-D model. But `tracker.ts:411` (`mergeDetections`) sets `range = hypot(x, y)` of the projected detections. This is a **py/ts inconsistency**: Python feeds slant R, the web feeds the ground projection (when elevation is known) together with a slant v_r.

`/tmp/audit/S1/track_alt.py` runs the AWR1843-like config, which **does** measure elevation. The drone is at 30 m altitude (29 m above the radar) and flies at the radar at 5 m/s from 40 m ground range. After 30 frames:

```
truth: ground range 32.75 m, slant 43.74 m, |v_h| = 5 m/s
track [px,py,vx,vy] = [0, 43.70, 0, -3.77]  -> ground-range error +10.95 m (+33 %), speed 3.77 m/s (-25 %)
point-cloud z of the detection (discarded by the tracker): 28.99 m
```

**Physics.** R = √(ρ² + Δz²). The radial velocity is v_r = v_h·cosφ + v_z·sinφ. A 2-D model maps R onto ρ and v_r onto the horizontal velocity, so the track is placed too far and moves too slowly, and a climb appears as a phantom horizontal speed change. This is the project's headline counter-UAS case.

**Fix.** Use a 3-D CV state with h = (R, θ, φ, v_r) after the mount-pose transform (brief R4). When the array has no elevation, use a 3-D state with a z prior or altitude constraint, and never project slant R onto the ground.

**Tests that would have caught it:**
- the drone at 30 m altitude seen from 1 m: track ρ within 1 % and z within 0.5 m;
- a climbing drone: v_z is estimated;
- a parity test: py and ts are fed the same point cloud and give the same track.

## S1-F2 (major, 2-D/geometry): azimuth-only arrays silently assume φ = 0, which gives grossly wrong x/y/θ for elevated targets, and every drone preset is azimuth-only

**Evidence.**
- `python/src/radarlab/dsp/pointcloud.py:74-79` and `web/src/dsp/detect.ts:251-270` set `el = 0` when there is no z-diverse pair.
- The Python `drone_24ghz`, `micro_doppler_24ghz` and `automotive_77ghz` presets, and the web `drone`/`micro`/`automotive` presets (`ulaLayout(1,4)`, `web/src/config/radar.ts:227-260`), all have no elevation.

`/tmp/audit/S1/drone_alt.py`, drone_24ghz, drone at 30 m altitude seen from a 1 m radar:

| truth (ground range, az) | slant R / φ | point cloud | error |
|---|---|---|---|
| 20 m, 30° | 35.23 m / 55.4° | az 16.49°, xyz (10.0, 33.8, 0) vs (10.0, 17.3, 29) | ground range +15.2 m, az −13.5° |
| 40 m, 0° | 49.41 m / 35.9° | xyz (0, 49.4, 0) | +9.4 m |
| 25 m, 45° | 38.29 m / 49.2° | az 27.5° | +13.3 m, az −17.5° |

The same scenes with `awr1843_like` (it has an elevated TX) are correct to 0.01 m. The estimator is fine; the geometry assumption is the problem. Nothing flags the point as "elevation unknown". The web bird's-eye view and the tracker take it as truth.

**Physics.** A horizontal ULA measures the cone angle u_x = sinθ·cosφ. With φ unknown, R·√(1−u_x²) is a slant distance, not the ground distance.

**Fix.**
- Mark points with `elevationKnown=false`.
- Show the uncertainty as a cone or ring in the UI, not a point.
- Allow a user or scene altitude prior (ρ = √(R² − Δz²)).
- Add an AWR1843/IWR6843AOP-type 2-D array preset for drone scenarios (G3).

**Test that would have caught it:** the canonical elevated drone run on each preset. It should assert either correct ρ/z or an explicit "unknown elevation" flag.

## S1-F3 (major, 2-D/geometry): no radar mount pose, and the ground reference is inconsistent across models and between py and ts

**Evidence.** The brief fixes the radar at the origin with no height, tilt or yaw (`docs/PROJECT_BRIEF.md`, "Coordinates"). Each model then assumes its own ground:

| Model | Ground assumption |
|---|---|
| web clutter (`web/src/sim/synth.ts:329,331`) | patches at z = −0.5 m, so the ground is 0.5 m below the radar |
| web pedestrian (`targets.ts:173-187`, feet at z) and web car (wheel hubs at z − 0.15, rim radius 0.32, default z = 0.5) | ground at z ≈ 0, the radar's own height |
| Python `static_clutter` (`scene.py:522`) | z = 0 default, the radar height |
| Python `two_ray` (`impairments.py:158-160`) | ground at z = −radar_height, while a default `Pedestrian((x, y, 0))` stands with its feet at radar height, floating `radar_height` above that ground |
| Python `Car` | origin on the ground (wheel centres at z = r_wheel, `scene.py:235`) |
| web `Car` | origin ≈ 0.5 m above the ground |

So "car z" means different things in py and ts. The real-data example handles height by hand (`examples/real_data/simbuild.py:34,48,195`: p0 z = −H_RADAR, clutter at −H_RADAR + 0.5). In the UI, a "drone at 30 m altitude" can only be entered as z relative to an undefined radar height.

**Physics.** Elevation, two-ray nulls, grazing angle and clutter all depend on h_R and on a common ground.

**Fix.** Use the world ENU frame with ground z = 0 and `radarPose {height, yaw, tilt, roll}` in the config (brief R1). All target origins sit on the ground or at a documented body reference, identical in py and ts. Clutter and two-ray use the same ground.

**Tests:**
- a pedestrian at ground z = 0 with h_R = 1 m gives the head at φ = atan(0.65/R);
- the two-ray null positions are computed from h_R and the target height together;
- py/ts golden for the car origin.

## S1-F4 (major, 2-D/geometry; overlaps S2): target attitude is yaw-only, frozen at t = 0, with no pitch or roll, so rotor discs never tilt and turning targets keep their initial heading

**Evidence.**
- `scene.py:128-180` (`BodyTarget`) computes `heading = atan2(v0x, v0y)` once (`:141-143`). `_rot()` is a pure Rz. There is no ω×r term.
- `/tmp/audit/S1/cone.py`: `Drone(v0=(0,10,0), accel=(5,0,0))` keeps heading 0°, while the velocity heading at t = 2 s is 45°.
- The z-component of every blade segment is 0.0, so the rotor disc is always horizontal. A vertical climb gives heading 0.
- Web `evalTarget` (`targets.ts:97-108`) derives f/r from (v_x, v_y) only, with no pitch or roll. Hover gives f = (0, 1).

**Physics.** In forward flight a multirotor pitches nose-down, typically 5–25°. This tilts the rotor plane and changes the blade-flash aspect β, the sinc pattern and the micro-Doppler extent (2Ω·L·cosβ/λ). Banking or turning cars and birds change aspect-dependent returns. A body-frame velocity needs ω×r when the attitude rotates.

**Fix.** Use a 6-DoF pose (yaw/pitch/roll plus rates, brief R2). Heading follows the velocity tangent each epoch when the horizontal speed is above a threshold. Drone pitch and roll come from the acceleration and drag model or a user setting.

**Tests:**
- heading follows a circular path;
- a pitched drone: the flash timing and β change as predicted by Φ = kℓ(ê·û);
- the velocity of a rotating body point equals the finite difference of its position.

## S1-F5 (minor): the point-cloud docstring understates the cone-angle bias

`pointcloud.py:13-15` says "a bias of up to 0.3° at φ = 10°, 2° at φ = 30°". These numbers hold only near θ = 15°. The actual values (`cone.py`) are:

| θ | φ | bias |
|---|---|---|
| 60° | 10° | −1.47° |
| 30° | 30° | −4.34° |
| 60° | 30° | −11.4° |
| 45° | 55° | −21.1° |

`tests/test_doa.py:28-50` covers only θ = 15°, φ ≤ 12° and so cannot expose this. **Fix:** give the formula asin(sinθ·cosφ) − θ and the table. Add a parametrised test over θ ∈ {5, 30, 60}° × φ ∈ {10, 30, 55}°.

## S1-F6 (minor, 2-D/geometry): web warnings and target recycling use 2-D quantities

- `web/src/config/radar.ts:299`: the FOV warning compares θ = atan2(x, y) with the grating-lobe limit. The limit applies to u_x = sinθ·cosφ, so the check is too strict for elevated targets.
- There is no elevation-beam warning. A drone at φ = 55° is synthesised at full gain with no warning; the missing element pattern is S3's issue.
- `web/src/engine/engine.ts:508-510`: targets are recycled using the ground range `hypot(x, y)` against Rmax, while synthesis and `warnRmax` use slant range.

**Fix:** use u_x for the FOV check, add an elevation-beam warning, and use slant R consistently. **Test:** an elevated target at θ = 40°, φ = 50° gives no FOV warning and does give an elevation warning.

## S1-F7 (minor): Doppler and angle scaling use the chirp start frequency

λ = c/f_c with f_c = startFreq (`config.py:18-24`, documented). The effective carrier over the ADC window is f_c + S·t′_mid. Velocity and angle scales are therefore biased by:

| Preset | Bias |
|---|---|
| automotive | 0.29 % |
| web drone | 0.31 % |
| micro | 0.52 % |

These are less than one bin, but they are systematic in RMSE-vs-CRLB claims at high SNR. Golden truth already distinguishes "velocityEffective", so the effect is known. **Fix (G0 conventions):** define λ_eff = c/(f_c + S·(adcStart + N/(2f_s))) for Doppler and angle conversion, and keep the start frequency in the synthesis phase.

## S1-F8 (minor): micro-motion is linearised per chirp

Positions, v_r, θ/φ and the blade sinc weight are evaluated once at t_{m,t} (`signal.py:144-172`, `synth.ts:296-311`), and R is linear within the chirp.

For drone-preset blades (5400 rpm, L = 0.12 m, 100 µs ADC window at 24 GHz), the neglected radial acceleration term ½·Ω²L·t′² reaches ≈ 0.2 rad of phase at the end of the window. The blade also turns 3.2° per chirp, so the flash (sinc) cannot occur within a chirp. This is acceptable for the current presets. It should be documented, and the 3-D redesign should optionally sub-sample long chirps (or add a quadratic term) when Ω·T_chirp > ~0.05 rad.

**Test:** compare against a sub-chirp-sampled reference for the drone preset; the phase error should be < 0.1 rad.

## S1-F9 (minor, test honesty): no test exercises radar height, large elevation, tilt or a 3-D tracker scene

- `tests/test_doa.py` covers φ ≤ 12° at θ = 15° only.
- `test_track.py` and `web/tests/track.test.ts` are planar only.
- The golden `awr1843_elevated` case covers one target.

Every finding above passed CI for this reason. **Fix:** add the canonical scenario set from brief §4 R7 to pytest, vitest and golden v3.

---

## Verified correct (no finding)

- **Beat model.** `/tmp/audit/S1/beat_exact.py` is an independent synthesiser: exact bistatic paths from real TX/RX element positions in metres, iterative retarded bounce time, true TDM chirp starts, and 3-D motion including v_z and tangential velocity. Against `synthesize_cube`, after removing one constant, the maximum phase error over all (k, m, n) is:

  | Config | Max phase error | Variation along n | Variation along m |
  |---|---|---|---|
  | automotive_77ghz | 0.014 rad | 0.0000 | ≤ 0.0001 |
  | awr1843_like (elevated TX, near-field) | 0.036 rad | 0.0000 | ≤ 0.0001 |

  So these are verified: the RVP term, intra-chirp Doppler, the TDM start times t_{m,t} = m·Te + t·Tc (both engines), the negative spatial term including z, and v_r = p·v/|p| with 3-D velocity. The web polynomial coefficients (`synth.ts:150-158`) match the expansion analytically.
- **Point cloud with an elevation array** (Python, the review M1 fix): the 30 m-altitude drone is recovered to 0.01 m in x/y/z.
- **Real IF** (Re{x}, half Rmax, N/2 bins) was already confirmed by review round 1 and is not repeated here.
