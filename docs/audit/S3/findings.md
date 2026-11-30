# S3 findings: antennas, virtual array and DoA

Auditor: S3, 2026-11-30. Background: `docs/audit/S3/expert_brief.md`. Check scripts: `/tmp/audit/S3/check{1,2,3}.py`.

**Totals:** 2 critical, 4 major, 4 minor.
**Flags:** 2-D/geometry on F1, F2, F3, F5 and F9; material/RCS on F2.

**Checked and correct**
- The sign of the steering vector (revision 1), the +j kernel and the bin mapping.
- The sign of the TDM compensation and the slot timing (`parse_ti_cfg` orders `tx_pos` by TDM slot).
- The AWR1843 point-cloud geometry after the M1 fix.
- FFT azimuth bias is at most 0.0036° over ±70°.

`web/src/dsp/detect.ts:195-271` is a direct port of the Python code, so every finding below applies to both engines.

## S3-F1 (critical, 2-D): azimuth-only arrays misplace elevated targets

**Problem.** For an elevated target, an azimuth-only array silently reports the wrong y and sets z to 0.

**Evidence (check1 A).**

| Truth (x, y, z) [m] | Estimate (x, y, z) [m] | Azimuth error |
|---|---|---|
| (0, 50, 30) | (0, 58.32, 0) | – |
| (10, 20, 15) | y = 25.0 | −4.8° |

`drone_24ghz` and `automotive_77ghz` give identical results.

**Code.** `pointcloud.py:78-82` and `detect.ts:252-270`. No web preset has `txPosZ`. The docstring in `pointcloud.py:12-15` and `python/STATUS.md` mention only the azimuth bias.

**Physics.** The array measures the cone angle u_x = sin θ cos φ. So x = R·u_x is correct, but R·√(1−u_x²) is the slant distance √(y²+z²), not y.

**Fix.** Add a `coneAmbiguous` flag and show it in the UI. Optionally use an altitude prior. The real fix is the 2-D arrays in G3.

**Test that would have caught it.** With a planar array and a target at (0, 50, 30), require that the flag is set or that |ŷ − 50| < 0.1.

## S3-F2 (critical, 2-D + material/RCS): no element pattern in azimuth or elevation

**Code.** `signal.py:64` uses a scalar gain. There is no antenna-pattern code anywhere.

**Evidence (check1 C/D).** Received power is 30.48 dB at (az, el) = (0, 0), (60, 0), (80, 0), (0, 60) and (0, 85). Elevation is still estimated at 75°. The real AWR1843BOOST field of view is ±60° in azimuth and ±15° in elevation (TI radar toolbox). The web `warnFov` (`radar.ts:299`) checks only the azimuth grating-lobe limit, never elevation.

**Effect.** Off boresight, Pd and detection range are too high. Clutter and the multipath image get full gain.

**Fix.** Add a per-TX/RX gain table G(θ, φ) with a cos^q fallback, applied as √(Gtx·Grx) per scatterer in `synthesize_cube` and `synth.ts`. Add tables for AWR1843BOOST and IWR6843AOP, a golden vector, and a field-of-view warning for both azimuth and elevation.

**Test.**
- AWR1843BOOST at φ = 30° is at least 10 dB below boresight.
- IWR6843AOP at ±45° is within 3 dB of boresight.

## S3-F3 (major, 2-D): Doppler aliasing corrupts the TDM compensation

**Evidence (check1 B).** Preset `awr1843_like` (vmax = 8.11 m/s), target at azimuth 20°, elevation 10°:

| Velocity | Estimated azimuth | Estimated elevation |
|---|---|---|
| ≤ 0.95·vmax | correct | correct |
| 1.3·vmax (10.5 m/s) | 55.5° | −55.8° |
| −1.5·vmax | 21.9° | −55.8° |

**Code.** `doa.py:31-38` and `detect.ts:213-218`. `STATUS.md` only calls this "biased".

**Physics.** The residual phase 2π·n·t/nTx is 120° on the elevated TX slot.

**Fix.** Test velocity hypotheses n = −2…2 and keep the one that maximises the azimuth peak (TI's "extended max velocity" method). At minimum, set an alias flag.

**Test.** Sweep v over ±2.5·vmax and require azimuth and elevation within 0.5°, or the flag set.

## S3-F4 (major): one point per range–Doppler cell; elevation sums all pairs

**Evidence (check3).** Two targets at the same range and velocity, one at (az −30°, el 20°) and one at (az 30°, el −5°):
- RadarLab pipeline: a single point at az −28.2°, el 11.9°.
- TI per-azimuth-beam method: elevations 19.96° and −3.73°.

**Code.** `pointcloud.py:73-77`, `doa.py:169-185`, `detect.ts:251-264`.

**Fix.** Find multiple azimuth peaks, then estimate elevation per beam from the beamformed row outputs at each azimuth.

**Test.** This exact case returns 2 points, each within 1°.

## S3-F5 (major, 2-D): no channel mismatch, coupling, calibration or IWR6843AOP geometry

**Evidence.**
- The UW data shows −4.3…+2.3 dB and −11…+13° channel mismatch (`docs/real_data/report.md:110`).
- `io/ti.py:40-45` has no `iwr6843aop` entry and no antGeometry/antPhaseRot (the AOP board has 180° phase flips).
- The ISK geometry has no source cited.

**Physics.** The measured snapshot is x = C·Γ·a·s. An uncalibrated ±12° phase error causes roughly 1–3° angle bias and higher sidelobes.

**Fix.** Model Γ and a Toeplitz C as impairments. Calibrate Γ with a corner reflector (B3) and estimate C from several angles. Take the AOP geometry from the SDK cfg.

**Test.** Inject Γ, calibrate, and require the RMSE to return to the CRLB. Parse an AOP cfg.

## S3-F6 (major): MVDR and MUSIC are not tested for the radar case

**Evidence.**
- `tests/test_doa.py:8-25` uses 200 independent, uncorrelated snapshots, which is not what a radar frame provides.
- Check2, sources at 0° and 9°:

| Case | MUSIC | MVDR |
|---|---|---|
| 1 snapshot | [−15.5, 4.4] | [−18.6, 4.5] |
| 1 snapshot + forward–backward averaging | [0.2, 9.0] | – |
| 200 coherent snapshots | [−46.7, 4.5] | [−48.3, 4.4] |

- There is no spatial smoothing.
- `doa_spectrum` fixes φ = 0 even when `pos_z` is given, so a target at (az 20°, el 25°) peaks at the cone angle 18.1°.
- Neither MVDR nor MUSIC is used in the pipeline or the web, although Phase 1 of the brief lists them.

**Fix.** Add spatial smoothing; turn on forward–backward averaging by default for a uniform linear array; search a joint (θ, φ) grid; add tests with coherent sources and single snapshots.

## S3-F7 (minor): grating lobes

- With d = λ, a target at 45° is reported at −17.03°, and Python gives no warning.
- The wrap code in `pointcloud.py:39-42` and `detect.ts:246-248` never runs for d ≥ λ/2. For d < λ/2 it turns s = 1.02 into −90°.
- **Fix.** Remove the wrap and keep the clip. Add a Python warning and an ambiguity flag.

## S3-F8 (minor): angle CRLB ignores elevation

The angle CRLB in `metrics.py:74-78` uses σu/cos θ. It should be σu/(cos θ·cos φ). When the elevated row is included, the 2×2 Fisher matrix with the x/z cross-term is needed.

## S3-F9 (minor, 2-D): two-ray multipath arrives from the direct direction

The two-ray "mixed" path is placed on the direct line of sight (`impairments.py:162-168`). The elevation estimate therefore never sees the multipath angle spread, so the low-angle problem cannot appear.

**Fix (G2).** Compute the spatial phase separately for the TX leg and the RX leg, with antenna pattern weights.

## S3-F10 (minor): elevation uses only the last element pair

`estimate_elevation` keeps the Δz of the last pair (`doa.py:176-185`, `detect.ts:81-86`). This is wrong for arrays with several z levels, and pairs with Δz = λ wrap for |sin φ| > 0.5.

**Fix.** Least squares over all pairs, or a 2-D FFT.
