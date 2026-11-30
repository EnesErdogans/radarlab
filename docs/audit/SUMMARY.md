# Audit round 2: summary (2026-11-30)

**Inputs:** eight specialist audits (S1–S8: `docs/audit/S*/expert_brief.md` and `findings.md`) and an independent benchmark (T1: `docs/audit/T1/report.md`, with 57 screenshots and figures). No `professor_notes.md` was available, so the professor's specific items still have to be cross-checked against this list once Enes provides them.

## Totals

| Auditor | Feature | Critical | Major | Minor |
|---|---|---|---|---|
| S1 | 3-D geometry & signal model | 1 | 3 | 5 |
| S2 | Micro-Doppler | 1 | 7 | 5 |
| S3 | Antennas, array, DoA | 2 | 4 | 4 |
| S4 | Detection & CFAR | 0 | 2 | 8 |
| S5 | Tracking & point cloud | 0 | 5 | 5 |
| S6 | Channel & impairments | 0 | 4 | 5 |
| S7 | Web UI & parity | 0 | 4 | 6 |
| S8 | Scattering, materials, RCS | 0 | 6 | 5 |
| **Σ** | | **4** | **35** | **43** |

The T1 benchmark gave 28 PASS and 31 FAIL (Python 16/10, web 12/21).

**Overlap.** The totals count each auditor's finding separately; about a quarter of them overlap. The de-duplicated issue list is in the table below.

### What is correct (verified independently)

- **Beat model.** The exact beat model (RVP, motion within a chirp, TDM timing, 3-D v_r, z spatial term) matches an independent exact-path synthesiser to within 0.036 rad (S1).
- **Sign conventions.** The steering and TDM signs are correct, and the FFT azimuth bias is below 0.004° (S3).
- **Published numbers.** Every number in README.md and the SIU draft was recomputed and confirmed (S4).
- **Micro-Doppler.** The line-blade sinc model, the cos β law, the HERM spacing and the Doppler sign are all correct (S2, T1 M1).
- **Elevation-capable array.** With the AWR1843 array (elevated TX), range, Doppler and 3-D position are correct to the centimetre (T1).

**Conclusion:** the radar physics core is sound. The errors are in the **2-D scene and processing assumptions**, the **target models**, **material- and aspect-free RCS**, missing **antenna patterns**, and **Python↔web divergence** outside what the golden vectors cover.

## De-duplicated issue list (ranked)

| # | Issue | Source IDs | Severity | Class | Fix in |
|---|---|---|---|---|---|
| 1 | Azimuth-only arrays silently assume φ = 0 (cone-angle error). Ground range is up to +15 m too long, z = 0, θ is off by up to 17.5°, and nothing flags it | S1-F2, S3-F1, T1 S1b/S2b/S3a, S7-F1 | critical | 2-D | G3 (+ flag now) |
| 2 | Trackers are 2-D and use slant range as ground range. A drone at 30 m altitude is tracked 11 m (+33 %) too far; a pure climb appears as receding at v_z·sinφ | S1-F1, S5-F1, S5-F5, T1 S4b | critical | 2-D | G4 |
| 3 | No antenna element pattern in azimuth or elevation. Power is the same out to 85°, while the real AWR1843BOOST field of view is ±15° in elevation | S3-F2 | critical | 2-D, RCS | G3 |
| 4 | Web bird wings move only vertically, so there is ≈0 micro-Doppler at radar height. The Python bird has no sweep or twist, so a head-on bird shows ≈0 (measured: 2–12 m/s) | S2-F2, S2-F3, T1 M5a | critical | 2-D | G1 |
| 5 | No target attitude (pitch/roll): rotor discs never tilt in forward flight (5–35° in reality), yaw is fixed at t = 0, and there is no per-rotor rpm differential | S1-F4, S2-F1, T1 S5b | major | 2-D | G1 |
| 6 | Pedestrian is a set of symmetric pendulums: the feet slide backwards at −1.0…−1.4 m/s, the swing does not grow with speed, and the web model is different and cruder. Against the real UW walker it is 2.7× too wide | S2-F4, S2-F5, T1 M3b/M4, real-data report | major | 2-D | G1 |
| 7 | RCS is a fixed scalar with no dependence on aspect, frequency, material or polarisation. Blade flash ignores material (carbon vs plastic is 8–26 dB); a corner reflector is not 10 dB larger at 77 GHz than at 24 GHz | S8-F1/F2/F3/F6, S2-F8 | major | RCS | G1b |
| 8 | Swerling 2/4 applies a random phase per chirp, which destroys Doppler (only 4–5 % of the energy stays in the peak bin), and it does not match the SW2 Pd formula | S8-F4, S4-F1 | major | stats | A-fix |
| 9 | Web micro-Doppler display: the STFT window is fixed at 64 chirps (4.9 m/s bins), frames are concatenated as if contiguous (time axis compressed 9.8×), the speed readout uses the blade centre (half the tip speed), and the aliasing warning is missed | S2-F6/F7, S7-F2, T1 M7/M8 | major | UI | G5 / A-fix |
| 10 | Presets with the same name are different radars in Python and web (slope, TX count, N, frame timing, MTI default). Paper and README figures do not match the live demo | S7-F3, T1 S8p | major | parity | A-fix |
| 11 | No anti-alias filter: a target beyond R_max folds in at nearly full power (97 m appears at 22.5 m). This explains the aliased far clutter seen in the real data | S6-F3 | major | channel | G2 |
| 12 | Ground and clutter: two-ray uses Γ = −1 with no polarisation or roughness and is not used by either engine; clutter falls as R⁻³ (Python) or R^−2.8 (web) instead of R⁻⁴ ground clutter, at the wrong height | S6-F1/F2, S1-F3, S3-F9 | major | 2-D, RCS | G2 |
| 13 | Missing DC offset, DC Doppler skirt, channel gain/phase mismatch, coupling and calibration (all seen in the UW data) | S6-F4, S3-F5 | major | impairments | E1 / G3 |
| 14 | Doppler aliasing breaks the TDM compensation: at 1.3·v_max, an azimuth of 20° is estimated as 55.5° and an elevation of 10° as −55.8°, with no flag. The automotive v_max is only 44–55 km/h, and above it Python never confirms a track while the web creates ghosts | S3-F3, S5-F2 | major | DoA/track | G3 / G4 |
| 15 | One point per range–Doppler cell: two targets in the same cell collapse into one with the wrong elevation | S3-F4 | major | DoA | G3 |
| 16 | Tracking: Python opens one track per scatterer (a car gives 3, a pedestrian 13); the web over-merges (two pedestrians 3 m apart give 1 track); merging is x/y only | S5-F3/F4/F5 | major | track | G4 |
| 17 | MTI breaks the CFAR noise assumption (2.5–3.6× Pfa near zero Doppler), and web MTI is on by default, which silently removes hovering drones and static reflectors | S4-F2, T1 S1c/S3c | major | CFAR/UI | A-fix |
| 18 | Learn-mode equations (EN and TR) teach the pre-revision sign, omit cos φ and cos β, and the bird's-eye view mixes ground truth with slant detections | S7-F1/F4/F5, T1 L1–L3 | major | UI | G5 / A-fix |
| 19 | MVDR/MUSIC are tested only with i.i.d. snapshots and fail with coherent or single snapshots; no spatial smoothing | S3-F6 | major | DoA | G3 |
| 20 | Weak or tautological tests (bird test at the zero-Doppler aspect, cos β tested only at β = 0, ±60 % tolerances, no HERM/aliasing/time-axis tests), and one example script that no longer runs | S2-F9/F12, S4-F8 | minor | tests | every phase |
| 21 | Paper (SIU draft): the "Hann > 2× Pfa" result holds only for N = 40 (1.09–1.18× with the defaults), and the advice to "widen the guard cells" is wrong (more training cells is what helps). The beamforming comparison uses a 1-D toy array | S4-F3, S4-F9 | minor | paper | C1 revision |

The remaining minor items are listed in each `findings.md`: CRLB without cos φ, grating-lobe warnings, last-pair elevation, GO/SO range edges, real-IF bin 0, OS SNR readout bias, phase-noise residual at short range, HPF start-up, rain/oxygen loss, no cyclist model, self-occlusion, colour scales and the "no data" state.

## 2-D limitations: root causes

1. **No world frame.** There is no radar mount pose (height, tilt, yaw) and no ground plane, and "ground" sits at a different z in each model.
2. **Targets have yaw only.** There is no pitch or roll, no attitude rates and no trajectories. As a result:
   - rotor discs always stay level;
   - birds flap in a fixed plane with no sweep;
   - limbs swing only in the sagittal plane.
3. **The arrays measure only the cone angle.** Every web preset and most Python presets are azimuth-only, the point cloud sets u_z = 0 and nothing flags the ambiguity.
4. **There are no antenna patterns,** so elevation never costs gain.
5. **Tracking and the UI are 2-D:** the state is (x, y, vx, vy), the display is bird's-eye only, and no altitude is shown.

Where the model already works in 3-D, it is right: micro-Doppler follows cos β, a pedestrian walking across shows near-zero radial micro-Doppler, and the AWR1843 array with its elevated TX gives 3-D positions to the centimetre. The 3-D migration therefore extends a correct core; the physics engine does not need to be rewritten.

## Fix plan

- **Phase G (approved by Enes, starts now):**
  - G0: design doc and brief Revision 2;
  - G1b: materials and RCS primitives (S8 brief R1–R10);
  - G1: 6-DoF 3-D targets (S2 brief R1–R7);
  - then G2 (pose, ground, anti-alias), G3 (patterns, 2-D arrays, multi-peak DoA, alias hypotheses), G4 (3-D tracker), G5 (UI: 3-D view, projected truth, Learn texts, STFT settings, single-source presets), G6 (golden v3, validation, README, paper).
  - Issues 1–7, 9, 11, 12, 14–16, 18 and 19 are fixed inside G0–G6.
- **"A-fix" items (independent of 3-D):**
  - Swerling 2/4 semantics (#8);
  - one source for presets (#10);
  - MTI default off or with a warning, plus CFAR on MTI-processed maps (#17);
  - the paper corrections (#21).
  - These wait for Enes's review of this summary.
- **Every finding is closed only by the test named in its `findings.md`** ("the test that would have caught it").
