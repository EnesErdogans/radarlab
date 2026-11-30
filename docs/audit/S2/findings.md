# S2 findings: micro-Doppler

Auditor: S2, 2026-11-30. The literature background is in `expert_brief.md`.

Check scripts:
- `/tmp/audit/S2/check_py.py`: β sweep, body tilt, HERM, bird aspects, pedestrian.
- `/tmp/audit/S2/check_py2.py`: HERM comb, Doppler sign.
- `/tmp/audit/S2/check_web_formulas.py`: web pedestrian and bird formulas and web STFT resolution, ported by hand from the cited lines.

`professor_notes.md` did not exist at any point during the audit.

**Totals:** 1 critical, 7 major, 5 minor.

## Verified correct
- **Line-blade sinc.** Φ = 2πℓ(û_seg·û_LOS)/λ and np.sinc(Φ/π) = sinΦ/Φ (signal.py:171-172), which matches the closed-form integral. The web engine matches through the golden cube.
- **cos β law, from the 3-D line of sight.** A horizontal disc seen at four elevations:

  | Elevation | Simulated v_max | Theory | Within 1 bin (2.4 m/s)? |
  |---|---|---|---|
  | 0° | 75.6 m/s | 75.4 m/s | yes |
  | 30° | 63.4 m/s | 65.3 m/s | yes |
  | 60° | 36.6 m/s | 37.7 m/s | yes |
  | 80° | 12.2 m/s | 13.1 m/s | yes |

- **HERM comb** at N_b = 3, f_rot = 50 Hz: lines at 151, 298, 449, 601, 752 and 898 Hz. The line spacing is N_b·f_rot = 150 Hz, not the 300 Hz flash rate, which is the correct physics. The flash_rate law is also correct.
- **Doppler sign.** A target receding at +5 m/s produces a spectrogram peak at +4.88 m/s.
- **Boulic cycle time.** Python uses T_c = 1.346/√(V/H_t), which gives 1.11 s at 1.4 m/s.
- **Car wheel rim kinematics** are correct in both engines.

## Findings

### S2-F1 (major, 2-D/geometry): rotor discs never tilt
There is no body attitude, no pitch in forward flight and no difference in rotor speed between rotors.

**Evidence**
- scene.py:150-154 applies a yaw-only rotation `_rot`.
- scene.py:422-440 keeps `seg_z ≡ 0`.
- targets.ts:226-237 sets the segment z to 0.
- check_py §2: in forward flight at 15 m/s, max|seg_z| = 0.0.

**Physics.** A multirotor pitches about 5–15° at 5 m/s and 20–35° at 15–20 m/s. That changes the aspect angle β by the same amount. The Doppler spread (∝ cos β) and the flash duration (∝ 1/cos β) are then wrong by 10–40 %. Front and rear rotors also spin at different rates, which splits the HERM combs (Markow & Balleri 2020); the model cannot show this.

**Fix (G1).** Add 6-DoF attitude, with pitch θ_p as a function of speed V or set by the user. Rotate the hub offsets and the rotor discs with R_body, and give each rotor its own f_rot.

**Test.** At 15 m/s with θ_p = 20°, seen at 0° elevation: the spread equals v_tip·cos 20° within 1 bin, and seg_z ≠ 0.

### S2-F2 (critical, 2-D/geometry): web bird wings move only vertically

**Evidence**
- targets.ts:243-253 has two wing points at ±0.3 m that move only in z, with 0.12 m amplitude. Their radial velocity is therefore vzz·sin(elevation).
- At radar height this is exactly 0. In the micro preset (5.6° elevation) it is ±0.52 m/s, and in the drone preset (9°) ±0.71 m/s.
- Rahman & Robertson 2018 measured 2–12 m/s on head-on flights.
- The web bird has 3 scatterers; the Python Bird has 7. No golden vector or parity test covers the bird.

**Physics.** Wing micro-Doppler, 0–10 dB below the body return, is the main feature that tells a drone from a bird. This model removes it.

**Fix.** Port the corrected Python Bird to the web engine and add a golden vector `microdoppler_bird` with side-on, head-on and elevated cases.

**Test.** For a side-on bird at radar height, the spread matches the analytic value within 5 %, and the web output matches Python to 1e-9.

### S2-F3 (major, 2-D/geometry): Python bird wings have no sweep or twist

**Evidence.** The wing direction is (±cosψ, 0, sinψ) (scene.py:491-501), so the wing never moves forward or backward. Measured spreads (check_py §4):

| Case | Spread |
|---|---|
| Head-on, at radar height | 0.012 m/s |
| Head-on, 20° elevation | 4.9 m/s |
| Side-on, at radar height | 5.6 m/s |
| Hovering, 45° elevation | 9.5 m/s |

**Physics.** Rahman & Robertson observed 2–12 m/s on frontal flights, because real wings sweep fore and aft and twist (Chen 2011, ch. 5).

**Fix.** Add a sweep angle ζ(t) of about 10–20° and a twist, and scale the flap frequency with the bird's mass.

**Test.** For a head-on bird at radar height, the spread is at least 2(L1+L2)·ζ_A·ω.

### S2-F4 (major): Python pedestrian limbs are symmetric pendulums

**Evidence**
- In scene.py:286-333 the swing amplitudes are fixed at 0.5 and 0.45 rad. The legs are straight rods, with no knee and no stance phase.
- At V = 1.4 m/s the foot velocity ranges from −1.03 to 3.83 m/s. A real foot is about 0 during stance and never goes to −1 m/s.
- At V = 0.3 m/s the feet reach −0.82 to 1.42 m/s, which is 4.7× the torso speed.
- The torso bob is a fixed 0.02·H, whatever the speed.
- This explains the real-data mismatch in report.md:142 (limb extent 1.08 in simulation vs 0.63 in real data).

**Fix.** Use full Boulic/Chen kinematics: joint curves whose amplitude depends on the relative velocity RV, a duty factor of about 0.6, pelvis motion, and line scatterers for the body segments.

**Test**
- At RV = 1.5: foot velocity is ≥ −0.1 m/s, and the foot peak is 2.5–3.2·V.
- At RV = 0.33: the ratio of limb extent to torso speed lies on the Boulic curve within 15 %.
- Then re-run E2/E3.

### S2-F5 (major, 2-D/geometry): web pedestrian is a different, cruder model

**Evidence**
- targets.ts:165-189 uses 6 points with gait frequency f = max(0.6, V/1.4).
- The hands (±0.3 m) and feet (±0.45 m) move only horizontally along the heading, at a fixed height.
- Gait frequency: 1.0 Hz on the web vs 0.90 Hz from Boulic at 1.4 m/s, and 0.6 Hz vs 0.42 Hz at 0.3 m/s.
- Foot speed range, web vs Python:

  | Torso speed | Web | Python |
  |---|---|---|
  | 1.4 m/s | −1.43 to 4.23 m/s | −1.03 to 3.83 m/s |
  | 0.3 m/s | −1.40 to 2.00 m/s | −0.82 to 1.42 m/s |

- A pedestrian crossing in front of the radar has no limb micro-Doppler at all.
- There is no golden vector.

**Fix.** Port the corrected model from F4 and add a golden vector `microdoppler_pedestrian`.

**Test.** Scatterer positions and velocities agree with Python at 5 time instants, including the crossing case.

### S2-F6 (major): web STFT window is fixed at 64 chirps

**Evidence.** spectrogram.ts:20-24 sets win = min(64, M>>1). The resulting resolution per preset:

| Preset | Window | Bin width | Hann main lobe |
|---|---|---|---|
| micro | 1.28 ms | 4.88 m/s | 9.8 m/s |
| drone | 7.0 ms | 0.89 m/s | – |
| automotive | 5.1 ms | 0.38 m/s | – |

In the micro preset, the whole pedestrian or bird signature fits inside one bin. Python uses nperseg = 128, so the spectrograms of the two engines cannot be compared.

**Physics.** Velocity resolution is 1/T_w. A pedestrian needs a window of about 0.1–0.25 s. Blade flashes need a window shorter than 1/(N_b·f_rot), and HERM lines need one much longer than that.

**Fix.** Make the window a setting in milliseconds, with presets, and display the resulting velocity resolution. This needs contiguous slow time (see F7).

**Test.** Two tones 1 m/s apart are resolved with the pedestrian setting.

### S2-F7 (major): frames are joined as if back-to-back

**Web**
- In the micro preset, M·Te = 5.12 ms of chirps per 50 ms frame (radar.ts:254-257). The spectrogram gets 13 columns per frame and places them side by side.
- The time axis is in "frames" (panels.ts:840).
- As a result, blade flashes (5.6 ms period) are sampled stroboscopically, and gait and wing beats appear compressed by 9.8× relative to the columns.

**Python**
- microdoppler.py:25-47 joins frames without checking that frame_period == M·Te, and spectrogram() then reports wrong times.
- The micro preset avoids the problem because its frame_period equals M·Tc (config.py:361).
- The automotive, drone_24ghz and awr1843 presets use 50 ms frames, so their times are wrong, without any warning.

**Fix**
- slow_time returns the actual sample times, or warns.
- The STFT handles the gaps: zero-fill them, or compute per frame using the true times.
- Web: a true time axis in seconds with the gaps visible, plus a continuous-chirp mode.

**Test.** A 1 Hz gait with frame_period = 10·M·Te reads as 1.0 s ± 5 %.

### S2-F8 (major, material/RCS): blade and wing reflectivity is a fixed number

**Evidence**
- Python uses blade_rcs = 0.005 (scene.py:366). The web uses bladeRcs = 0.2·rcs/(nR·nB) (targets.ts:205).
- The value is the same at 24 and 77 GHz and the same for every material.
- There is no specular flash from the blade face, which happens when the blade's chord pitch (10–20°) matches the LOS elevation (a 3-D effect).

**Physics**
- Carbon fibre is close to a perfect conductor (|Γ| ≈ 1).
- ABS has εr ≈ 2.5–3, so |Γ|² is about −11 to −13 dB. A thin slab can reflect almost nothing when its thickness is about λ/(2√εr), which is about 3.5 mm at 24 GHz.
- A flat-plate flash scales as 4πA²/λ², which is about +10 dB from 24 to 77 GHz.
- Measured blade returns are 20–40 dB below the body return (Rahman & Robertson).

**Fix (G1b).** A blade primitive with ε(f), thickness, chord and pitch, using a sinc in both span and chord.

**Test**
- The carbon/plastic flash ratio is 10–20 dB at 24 GHz.
- A PEC blade scales as f².
- The face flash appears at β equal to the blade pitch.

### S2-F9 (minor): tests are weaker than they claim
- test_microdoppler.py:34-43 places the bird head-on at radar height. Its spread is then about 0 by construction, so the assertion `wd > 5·wb` passes trivially.
- The rotor-extent tests and V8 (validation.py:404-418) check only β = 0, although their docstrings state the cos β law. Their tolerance of ±1 bin (3 %) is reasonable.
- The web test track.test.ts:97-117 only requires an extent above 0.4·v_tip, so a 60 % error still passes.
- Nothing tests:
  - HERM spacing;
  - aliasing wrap-around;
  - flash duration vs β;
  - bird aspect;
  - pedestrian kinematics;
  - the spectrogram time axis.

**Fix.** Add the R7 tests listed in section 8 of expert_brief.md.

### S2-F10 (minor): no cyclist model in the library or the web
The only cyclist is in examples/real_data/targets.py:17. That model is reasonable: rolling rims, cadence = V/(2π·r_w·G), cranks and legs.

**Fix.** Move it into scene.py, add the spokes as line scatterers, port it to the web, and add a golden vector.

**Test**
- For a radial heading, the rim maximum is 2V within 1 %.
- For a crossing at radar height, the wheel spread is about 0.

### S2-F11 (minor, 2-D/geometry): web micro-Doppler beamformer ignores elevation
engine.ts:430-432 steers with u = sin θ instead of sin θ·cos φ. At θ = 40°, φ = 45° this gives a phase error of 1.76 rad on the element at 1.5λ. In the current presets (φ < 10°) the effect is small.

**Fix.** Steer with u_x = sin θ·cos φ and include the z term.

### S2-F12 (minor): a published figure cannot be regenerated
examples/micro_doppler.py:21 passes `wingspan=0.7` to Bird, which raises TypeError. The figure out/micro_doppler_drone_vs_bird.png is therefore stale.

**Fix.** Use inner_length/outer_length instead, and smoke-run every example in CI.

### S2-F13 (minor): no self-occlusion
The far leg, the far wing and rotor blades behind the fuselage are never shadowed. Only the web removes the far-side car wheels (targets.ts:149); Python does not.

**Fix.** A visibility test per segment (normal·LOS) in G1.

## Requirements for Phase G
R1–R7 are listed in section 8 of expert_brief.md. Each finding above names the test that must exist before the finding can be closed.
