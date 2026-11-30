# T1: independent benchmark and test report (audit round 2)

**Date:** 2026-11-30. **Spec:** `docs/audit/PLAN.md`, section T1. `professor_notes.md` was missing, so no professor cases are included. No code was changed.

## How to reproduce

Run from the repository root:

1. **Python benchmarks.** `python -I docs/audit/T1/scripts/py_bench.py .` writes `out/py_results.json` and `img/py_*.png`.
2. **Web engine.** `cd web && npx vitest run --config ../docs/audit/T1/harness/vitest.audit.config.mjs` runs the real `web/src` Engine and writes `out/web_results.json` (about 20 MB, not committed).
3. **Web analysis.** `python -I docs/audit/T1/scripts/web_analyze.py .` writes `out/web_summary.json` and `img/web_M*.png`.
4. **Screenshots.** Run `npm run build` and `npx vite preview --port 4173`, then `NODE_PATH=<playwright-core> node docs/audit/T1/scripts/web_shots.mjs <img>` and `web_ui_edit.mjs`.
5. **Real data.** `python -I docs/audit/T1/scripts/real_uw.py . /home/claude/data/uw_radar` writes `out/real_uw.json` and `img/real_*.png`.

## Assumptions and labels

- **Radar height.** Neither engine has a radar-height or pose parameter, so "radar at 1 m" is modelled by lowering the targets instead (z −= 1).
- **Array labels.** `awr1843` is 3TX×4RX with TX1 raised by λ/2; it is the only configuration that can estimate elevation. `auto77`, `drone24` and `micro24` are azimuth-only arrays.
- **Table codes.** P = pass, F = fail, n/r = not run, gap = feature missing in that engine.

## Summary: 28 PASS / 31 FAIL (Python 16/10, web 12/21)

| ID | Scenario | Py | Web | Numbers |
|---|---|---|---|---|
| S1a | Corner reflector at R 25 m, θ 20°, φ 10°; awr1843 | P | P | Py: ΔR 1 mm, Δθ −0.003°, Δφ −0.011°, 3-D error 5 mm. Web (MTI off): 1 cm |
| S1b | Same, auto77 (azimuth-only) | F | F | z −4.34 m, Δθ −0.32°, 3-D error 4.36 m; not flagged |
| S1c | Same, web UI with default MTI on | – | F | auto77: 0 detections. awr1843: 1 false detection at 4.9 m / 46.9° |
| S2a | θ 35°, φ 25°, v_r −3 m/s; awr1843 | P | P | 3-D error 2 cm |
| S2b | Same, auto77 | F | F | Δθ −3.67° (cone angle), z −12.7 m, ground range +2.8 m, 3-D error 13.1 m |
| S3a | Drone hovering at 30 m altitude, 40 m ground range, radar at 1 m; azimuth 0° and 30°; drone24 | F | F | ΔR 0.01 m, but z −29 m, ground range +9.4 m, Δθ −6.2° at 30° |
| S3b | Same, awr1843 | P | P | 3-D error 0.07 m (Py), 0.5 m (web) |
| S3c | Hovering drone, web with MTI on | – | F | Body removed; nearest detection is a blade sideband (Δv_r +0.66 m/s); 29–50 detections per drone |
| S4a | Drone climbing at 3 m/s; awr1843 | P | P | Δv_r 0.007 m/s; web ΔR −0.07 m at frame 19 |
| S4b | Climbing drone, tracked | n/r | F | Web track has v_y = +1.4 m/s and no z (truth: v_y 0, v_z 3 m/s). The Python EKF has the same 2-D state |
| S5a | Forward flight at −10 m/s | P | P | ΔR −0.09 m, Δv_r −0.03 m/s |
| S5b | Rotor tilt in forward flight | F | F | Blade z spread is 0; real multirotors pitch 10–20° |
| S6 | Two targets separated by 1 and 2 ΔR, Δv, Δθ | INFO | – | 1 ΔR not resolved (rect or Hann); 2 ΔR resolved with rect only. Hann resolution is about 2 bins, but the UI calls the bin spacing "resolution" |
| S7 | 60 clutter scatterers + reflector + moving target + hovering drone; MTI off/on | P | P | Detections 16 → 1 (Py), 15 → 1 (web). Moving target kept. Drone body masked even with MTI off |
| S8 | Web presets, 10 frames | – | P | Tracks within 0.6 m. Drone preset: ground range +2.5 m (height dropped) |
| S8p | Python vs web presets with the same name | F | F | Automotive slope 15 vs 30 MHz/µs; drone 2TX/128 chirps vs 1TX/256 chirps; micro N 64 vs 128, frame M·Tc vs 50 ms |
| M1 | Hovering drone at β = 0°, 45°, 74° | P | P | Expected ΩL·cosβ = 67.9/48.0/18.6 m/s; Py measured 65.9/46.4/19.5 (≤ 5 % off). Web flashes stay within ±cosβ·v_tip |
| M1b | Independent rotor phases | P | F | Web has no per-rotor phase or rpm spread, so all rotors flash together |
| M2 | Body line in climb and forward flight | P | P | 0.91 vs 0.73 m/s; −7.93 vs −7.76 m/s |
| M3a | Pedestrian: max limb v_r / walking speed | P | P | 2.75 (Py), ≈3.0 (web); literature gives 2–3 |
| M3b | Stance foot at ≈0 ground speed | F | F | Minimum foot ground speed −1.03 m/s (Py), −1.43 m/s (web) |
| M3c | Walking across (90° to the radar) | P | P | Small spread, −0.16 to +0.41 m/s |
| M3d | Gait 0.90 Hz at 1.4 m/s (Boulic) | P | F | Web uses f = v/1.4 = 1.0 Hz |
| M4 | Swing grows with speed / real slow walker | F | F | Swing is fixed; foot span 2.9 m/s at 0.5 m/s. UW real walker 0.76 m/s vs simulation 2.03 m/s |
| M5a | Bird head-on at radar height | F | F | Micro-Doppler span 0.025 m/s (no fore-aft wing motion) |
| M5b | Bird seen from 30° below / side-on | P | P | Span 10.7 / 6.8 m/s, 6 Hz |
| M5c | Flap → glide transition | F | F | Py wing angle jumps at the transitions; web has no glide |
| M6 | Cyclist | F | F | No cyclist model in either engine |
| M7 | UI spectrogram shows the gait | – | F | 64-chirp window = 1.28 ms, Δv 2.44 m/s |
| M8 | UI slow time without artefacts | – | F | Each frame takes the strongest of range bins ±1, so every bin switch makes a broadband stripe |
| R1–R3 | UW pms/bms/cms captures (R, v, az) | P | gap | 6.96 m / −0.31 m/s / −0.8°; 10.37 / −0.50 / −7.66°; 10.71 / – / −25.23°. All match `docs/real_data/report.md`. Without the 14.3 m usable-range cap, the car's top detection is an edge artefact at 28.3 m |
| R4 | UW pedestrian micro-Doppler | F | gap | See M4 |
| R5 | Web real-data loader | – | F | None in `web/src` |
| R6 | Other public dataset | n/r | n/r | DIAT-µSAT/µRadHAR, RRN-ATR-Net and rawradarfmcwdataset are all on IEEE DataPort/4TU, which the sandbox cannot reach |
| L1 | Learn step 5 | – | F | Phase written as "2π·p_k·sinθ": no cosφ, and the sign is positive (brief Rev. 1 says negative) |
| L2 | Learn step 6 | – | F | x = R·sinθ, y = R·cosθ puts the slant range into the ground plane |
| L3 | Learn step 7 | – | F | "Tips ±75 m/s" with no cosβ |

## Figures (in `img/`)

**Geometry scenarios**

| Section | Files |
|---|---|
| S1/S2 | `py_S1_corner_awr1843`, `py_S1_corner_auto77`, `py_S2_elev_offbore_auto77`, `web_ui_elevated_offbore_auto` |
| S3 | `py_S3_drone_hover30m_{bore,off30}_{drone24,awr1843}`, `web_ui_drone_hover30m` |
| S4/S5 | `py_S4_drone_climb_awr1843`, `py_S5_drone_forward_auto77` |
| S6 | `py_S6_two_targets_1dR` |
| S7 | `py_S7_clutter_mti_{off,mean}` |
| S8 | `web_{automotive,drone,micro}_{paused,running}` (all 8 panels) |

`web_ui_elevated_offbore_auto` shows a target edited in the UI to z = 12.68 m; its track T17 sits about 7 m further out than the truth.

**Micro-Doppler scenarios**

| Section | Files |
|---|---|
| M1/M2 | `py_M1_drone_hover_{level,el45,alt30m}`, `web_M1_*`, `py_M2_drone_{climb,forward}` |
| M3 | `py_M3_ped_{towards,away,across90}`, `web_M3_*` |
| M5 | `py_M5_bird_*`, `web_M5_*` |

**Other**

| Section | Files |
|---|---|
| Learn mode | `web_learn_0` … `web_learn_8`, `web_learn_0_tr` |
| Real data | `real_{pms,bms,cms}` |

No page load produced a console error.

## 2-D/geometry effects observed

1. **No radar height, mount pose or ground plane.** Two-ray multipath therefore has no real geometry.
2. **Azimuth-only arrays lose elevation without a warning.** They measure u_x = sinθ·cosφ, and the point cloud sets u_z = 0. Results:
   - θ biases of −0.32°, −3.7° and −6.2° in the scenarios above;
   - ground range up to +9.4 m too long;
   - z = 0 for every point.
3. **The tracker is 2-D in both engines.** Vertical motion leaks into horizontal velocity: a vertical climb at 3 m/s appears as +1.4 m/s.
4. **Target attitude is yaw only.**
   - Rotor discs are always level.
   - Birds always flap in the vertical plane, with no fore-aft sweep.
   - Limbs move only in the sagittal plane: rigid hip pendulums in Python, sliding points in the web engine.
5. **Where the model is truly 3-D, it is right.** Drone micro-Doppler extent follows cosβ (M1), and a pedestrian walking across shows near-zero radial micro-Doppler (M3c).
6. **The UI also assumes φ = 0.** The Learn texts (steps 5–7), the bird's-eye view and the range–angle map draw slant range as if it were ground range.
7. **Minor.** The UI micro-Doppler beamformer uses sin(az) instead of sinθ·cosφ.

## Material/RCS effects observed

- **No aspect, frequency or material dependence anywhere.**
  - The corner reflector is an isotropic point. A real trihedral has σ = 4πa⁴/(3λ²) and a beamwidth of about ±20°.
  - The drone body RCS is constant.
  - Blades have no material or polarisation effect. Only the geometric sinc flash is modelled, and that part varies correctly with aspect.
- **Pedestrian and bird** use fixed per-scatterer RCS fractions. The real pedestrian's peak IQR of 16.5 dB is not reproduced (3.4 dB in simulation). Swerling fluctuation is imposed rather than emerging from the model.
- **Web car:** 11 fixed-weight points, with no flat-plate or specular behaviour.
- **Clutter:** exponential RCS with no grazing-angle or material dependence. At zero Doppler it masks a hovering drone of 0.057 m² (S7).
- **Consequence.** Cases that depend on aspect cannot be tested yet: reflector beamwidth, blade material and the car's broadside flash. These belong to G1b.

## Validity notes

- Web numbers come from the real Engine class (vitest, exactNoise). The screenshots come from the built app.
- Extent metrics measured at −30 dB are inflated by the range-bin switch artefacts (M8). The M-row verdicts therefore rely on the figures and on the model's analytic scatterer velocities (`model_vr_*` and `micro_span_model` in `out/py_results.json`).
- S6 uses a single noise and phase realisation, so treat it as indicative only.

## Sources searched for public datasets

- [IEEE DataPort RRN-ATR-Net](https://ieee-dataport.org/node/12490)
- [DIAT-µSAT](https://ieee-dataport.org/node/9814)
- [DIAT-μRadHAR](https://ieee-dataport.org/node/9813)
- [UW repository](https://github.com/Xiangyu-Gao/mmWave-radar-signal-processing-and-microDoppler-classification)
- [4TU multipath dataset](https://data.4tu.nl/datasets/e1d6a078-9022-4f48-9aa6-e22389980fee)
- [rawradarfmcwdataset](https://ieee-dataport.org/documents/rawradarfmcwdataset-0)
