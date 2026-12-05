# Python reference: STATUS

## Done
* Phase 1–3 as in README. Convention version 2 (brief REVISION 1): negative spatial phase, +j angle kernel. All golden files are regenerated with `conventionVersion: 2`.
* Exact Gamma(K) CFAR α for CA, OS, GO and SO. It is the pipeline default; the table for K = 1, 4, 8 is in `golden/cfar_alpha.json`.
* Leakage is synthesised inside the frame and shares the phase-noise realisation. Swerling 1/3 gains are shared across channels.
* Line-blade (sinc) rotor model, with the flash-rate law tested for N_b = 2, 3, 4, 5. 2-segment bird (fidelity §12.2).
* Closed-form Pd for SW1 (correlated over K), SW2 and SW3 (K = 1). CA-CFAR Pd for SW1.
* Validation matrix V1–V11 in `radarlab.validation`, tested in pytest (quick sizes plus slow paper-grade sizes). The report script writes `examples/out/validation_report.md`.
* Closed loop .cfg → simulate → int16 DCA1000 .bin → read → process gives identical codes and identical detections.
* **Golden set 2 is written** (`"goldenSet": 2` in every file and in `golden/index.json`; conventions unchanged, `conventionVersion` 2). New files: `cfar_maps` (CA/GO/SO/OS thresholds, α, masks on stored 20×16 maps, K = 1 and 8, incl. range edges and GO/SO fallback), `clustering`, `tracker`, `tiny_mti`, `tiny_real_iq`, `tiny_physical`. `tiny_cube` adds range–angle maps (rect and Hann), `awr1843_elevated` adds elevation, point-cloud azimuth and xyz. `microdoppler_drone` (roadmap A3) adds the first micro-Doppler cross-language vector: the line-blade (sinc) rotor beat cube plus the range-FFT slow-time at the target range bin, from a fully-specified RNG-free `Drone(blade_model='line')`. Truth tolerances are tightened to the maths (0.03 bin, 0.05°, plus the documented deterministic offsets). All inputs are stored in the files. Coverage and gaps: `golden/README.md`. The web suite passes against set 2.
* Review round 1 (Python side): M1 point-cloud geometry with elevation (x = R·u_x, z = R·sinφ, y = R·√(1−u_x²−sin²φ), θ = atan2(x, y)). M4 report tables use the union of row keys. M5/M6: V1 adds K = 4; each result has `kind` = theory | consistency; V8 flash rate is split out as consistency check V8f. m2: V5 uses λ at the ADC-window centre, a 0.1 % null criterion and an amplitude criterion. m3/m15: CA-CFAR SW1 Pd Monte-Carlo test. m4: crlb_angle documents the TDM v–θ coupling. m13: docstring. m14: `process_frame` chooses real IF from `cfg.iq_mode`. m16: parabolic offset is 0 for a non-concave fit, as in the web engine. V10 compares with a relative tolerance of 1e-9.

* **G1b (conventionVersion 3, docs/design/3d.md):** `shared/materials.json` (+ schema, README) with a cited source and quality per material, loaded by `radarlab.shared` (repo `shared/`, packaged fallback `radarlab/_shared/`, synced by `scripts/sync_shared.py`, byte-identity test). `radarlab.em`: `materials` (pec, constant, conductor ± σ⊥, debye, itu with validity warning, table, layered, alias), `fresnel` (cancellation-free principal sqrt with sgn(±0) = +1, interface/layered recursion, Γ̃), `primitives` (iso, line, sphere, ellipsoid, plate, curvedPanel, cylinder, wire, blade, dihedral, trihedral; σ_PEC, m, q, V; `coherent_rcs`), `polarization` (single bounce, wire, dihedral, trihedral, CFRP anisotropy). `RadarConfig.polarization` ({tx, rx}, serialised only when not default). Swerling 0/1/3 with one gain per target label per frame; SW2/SW4 raise `ValueError`; `pd_swerling(4)` closed form. Golden M1: `materials.json`, `primitives.json` (written by `golden_em.py` via `export_golden.py`); `impairments.json` gains `labels` (numbers unchanged); all v2 files unchanged. Tests: `test_shared`, `test_materials`, `test_primitives`, `test_polarization`, `test_swerling`.

* **G1 (3-D 6-DoF targets, conventionVersion 3):** `rng` (mulberry32 bit-exact), `geom` (rotZXY, MountPose, Euler-rate ω, cv/ca/ct/waypoint trajectories, fixed/ground/path/multirotor attitude), `shared/` presets (single source, mounts, web presets; `RadarConfig.from_preset`, `cfg.mount`), `targets.json`, `gait_boulic.json` (`scripts/fit_boulic.py`, Boulic-structured synthesis with rigid-foot contact model; provenance in file), `targets/` (point, sphere, corner, custom, car, drone with tilting discs/per-rotor rpm/seeded phases, bird with flap+sweep+twist+glide, Boulic pedestrian, cyclist), box occlusion, `Scene3D` → `synthesize_cube` (signed PO amplitude, patternGain = 1). Golden M2–M4: frames, targets3d, scene3d_cube, microdoppler_drone (v2 frozen in golden/legacy/), presets v3. Micro-Doppler: gap-aware `slow_time(return_times=True)` / `spectrogram(times=)` with coverage, `MicroDopplerWarning`, `blade_alias_check`. Tests for every G1 §7 row (+ HERM spacing, aliasing wrap, flash width vs β, bird aspect, gait, time axis), RCS class means (slow), examples smoke test (slow). Drone core/motor sizes tuned in targets.json for the S8 R7 mean (−14.1 dBsm).

## Next
* G2 ground/four-path, G3 patterns/arrays, G4 3-D tracker. Range-bin tracking in the slow-time helper (T1 M8 stripes in examples/micro_doppler.py).
* TI IF-filter model (two first-order HPF sections at TI corner indices, 4th-order LPF) and the tone-mode vs time-domain comparison (fidelity §0.2, §4).
* Chirp nonlinearity (§3), element patterns and channel calibration (§7), distributed clutter (§14), Fresnel Γ (§10).
* Full Boulic pedestrian model. Validation on public DCA1000 captures (V11, second half).

## Known issues / approximations
* Two-ray: the mixed path is an equivalent scatterer on the direct line of sight, so its elevation is approximate. Null positions agree within 0.1 % with λ at the ADC-window centre (V5).
* Without same-x/different-z virtual pairs φ = 0 is assumed, so targets with z ≠ 0 are reported at asin(sinθ·cosφ).
* The Python tracker has no extended-target merging, so one car can give several tracks.
* V11 is a consistency check only: it is not yet checked against TI's readDCA1000.m or a public capture.
* FMCW interference uses an ideal-LPF mask on the instantaneous difference frequency.
* GO/SO α at range edges uses n = min(halves).
* For |v| > vmax, TDM compensation uses the aliased velocity, so the angle is biased.
* SW2/SW4 are not synthesised (Rev 2). `pd_swerling(2|4)` remain theoretical per-channel references.
* Gait tables are a Boulic-structured synthesis, not a digitisation of Boulic 1990; stance slip is defined on the foot contact point (heel/sole/ball); the foot-centre ellipsoid moves during the rockers.
* test_exact_path_3d uses slope 15 MHz/µs: the element term uses λ_c (S1-F7, out of scope) and gives up to 0.08 rad on the AWR1843 slope.
* Drone rotor angle ψ_k = s_k·Ω_k(t)·t uses Ω at time t (exact only for constant |f|).
* 3d.md §2.4 quotes the 0.1 m plate first null as 1.1157°; asin(λ/2a) at 77 GHz is 1.11545°. Tests use the analytic value (and accept the quoted one within 5e-4°).
