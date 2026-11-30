# S7 findings: web parity and visualisation

Auditor S7, 2026-11-30. Audited against the repository state at the start of round 2. `docs/audit/professor_notes.md` did not exist at the start or when this was written.

**Summary:** 0 critical, 4 major, 6 minor.

## Method

1. Wrote `expert_brief.md` first.
2. Read `web/src/ui/*`, `web/src/main.ts`, `engine/engine.ts`, `config/radar.ts`, `dsp/spectrogram.ts` and `sim/targets.ts`, and compared them with the brief.
3. Built the app (`npm run build`, `vite preview`) and took headless-Chrome screenshots with playwright-core. They are in `docs/audit/S7/img/`.
4. Ran equivalent scenes in the TypeScript and Python engines.

Scripts, all outside the repository:
- `/tmp/audit/S7/h/s7.audit.ts`: TypeScript harness. Run it from `web/` with `npx vitest run --config /tmp/audit/S7/h/vitest.config.mjs`; output goes to `/tmp/audit/S7/h/out.txt`.
- `/tmp/audit/S7/py_elev.py`: the same scenes in Python.
- `/tmp/audit/S7/shots*.mjs`: screenshots.

## Not repeated here

These root causes are already reported by other auditors:
- cone-angle error and the φ = 0 point cloud (S1-F2, S3-F1);
- fixed 64-chirp STFT and the time axis built from concatenated frames (S2-F6, S2-F7);
- micro-Doppler beamformer ignoring φ (S2-F11);
- missing 2-D warnings (S1-F6);
- different Python and TypeScript target models (S2-F5, S8-F6, S8-F7).

The findings below cover how the UI presents these effects, the numbers it prints, the Learn texts, and Python↔TypeScript behaviour that the golden vectors do not test.

## S7-F1 (major, 2-D/geometry): bird's-eye and range–angle views mix ground truth with slant-range data and never show altitude

**Evidence**
- `panels.ts:724-725` draws the truth glyph at (tr.x, tr.y), the ground position.
- `panels.ts:686-690` draws detections at (R·u_x, R·√(1−u_x²)). For every azimuth-only preset this is slant geometry.
- The range–angle heatmap (`panels.ts:521-530`) treats the screen radius as slant range, but places the truth crosses at the ground (x, y) (`panels.ts:549-557`).
- The bird's-eye hover readout labels ground distance as "R" (`panels.ts:820`). Every other panel uses R for slant range (`tr.range`, `targets.ts:261`; `panels.ts:257, 328`).
- z and elevation are not shown anywhere.

Equivalent scene in both engines (drone preset, 1TX×4RX, point target, v_y = −3 m/s):

| Truth (x, y, z) [m] | Slant R [m] | TS detection (x, y) | Python detection (x, y) | Gap, truth to detection |
|---|---|---|---|---|
| (0, 20, 30) | 36.06 | (0.00, 36.01) | (0.00, 36.03) | 16.0 m |
| (10, 20, 30) | 37.42 | (10.00, 36.02) | (10.00, 36.04) | 16.0 m |
| (0, 100, 30) | 104.40 | (0.03, 104.33) | (−0.02, 104.37) | 4.4 m |
| (−16.4, 169.2, 30) | 172.62 | (−16.63, 171.72) | — | 2.5 m |

In `img/drone_elevated_y20_z30.png`, the range–angle blob lies on the 36 m arc while the truth cross is at y = 16.7 m. The bird's-eye view stays at the 500 m scale.

**Physics.** An azimuth-only array measures (R, sinθ·cosφ), so a detection lands at √(y²+z²) down-range, not at y. Drawing the truth on the ground next to it makes geometry that the radar cannot observe look like a detection error.

**Fix**
- Until G3/G5, draw the truth projected into measurement space, at (x, √(y²+z²)), and link it to the ground glyph.
- Label the rings "ground range" in the bird's-eye view and "slant range" in the range–angle map.
- Add z and φ to the truth labels and the hover readouts.
- Add a side view (y–z).
- For azimuth-only arrays, draw each detection as the arc of ground positions allowed by the elevation beamwidth.

**Test that would have caught it.** A pure helper `truthToDisplay()` returns (0, 36.06) for (0, 20, 30) with an azimuth-only array, plus a screenshot test of the elevated-drone scene.

## S7-F2 (major): micro-Doppler speed readout and aliasing warning use the blade-centre speed

**Evidence**
- `maxMicroRadialSpeed` (`targets.ts:266-281`) evaluates scatterer centres. For line blades the centre is at r0 + ℓ/2 (`targets.ts:207`).
- The result feeds the caption "max |v_r| of parts" (`panels.ts:854`) and `warnMicro` (`radar.ts:298`).

| rpm | Blade L [m] | Reported max speed [m/s] | True tip speed [m/s] |
|---|---|---|---|
| 6000 | 0.12 | 37.7 | 75.4 |
| 5400 | 0.12 | 33.9 | 67.9 |
| 3000 | 0.12 | 18.8 | 37.7 |

Consequences:
- At 3000 rpm in the drone preset (v_max = 28.4 m/s), the blade tips alias but no warning appears.
- `img/drone_elevated_y20_z30.png` shows "≈ 19.0 m/s" and "No warnings", while the true radial tip speed is about 42 m/s.
- In `img/learn7_micro_en.png` the lesson says "±75 m/s" but the caption next to it shows 35.2 m/s. The true value is 67.9 m/s.

**Physics.** The micro-Doppler spectrum of a uniform blade extends to the tip speed. The blade-centre speed is the mean, not the maximum.

**Fix.** Evaluate both segment ends (centre ± half the segment vector) and use the 3-D line of sight. Python already has `Drone.tip_speed` (`scene.py:405`).

**Test**
- `maxMicroRadialSpeed(6000 rpm, L = 0.12, line of sight in the rotor plane)` = 75.4 m/s ± 1 %.
- A 3000 rpm drone in the drone preset raises `warnMicro`.

## S7-F3 (major, Python↔TypeScript parity): presets with the same name are different radars

**Evidence.** Python presets are in `config.py:305-372` (and `golden/presets.json`); web presets are in `radar.ts:208-262`. `golden.test.ts:260ff` only checks `derive()` on the Python configs and never compares them with the web `PRESETS`.

| Preset | Python | Web |
|---|---|---|
| Automotive | S = 15 MHz/µs, T_c = 32 µs, ΔR 0.39 m, R_max 99.9 m, v_max 15.2 m/s | S = 30 MHz/µs, T_c = 40 µs, ΔR 0.195 m, R_max 50 m, v_max 12.2 m/s |
| Drone | 2TX×4RX (Δθ 14.3°), T_c 60 µs, M 128, f_s 10 MHz, v_max 26.0 m/s | 1TX×4RX (Δθ 28.6°), T_c 110 µs, M 256, f_s 5.12 MHz, v_max 28.4 m/s |
| Micro-Doppler | N 64, f_s 5 MHz, R_max 38.4 m, frame = M·T_c | N 128, f_s 8 MHz, R_max 76.7 m, 50 ms frame (10 % duty) |

The default processing also differs:

| Setting | Python (`pipeline.py:21-49`) | Web (`radar.ts:174-195`) |
|---|---|---|
| MTI | off | on |
| Angle window | rectangular | Hann (range–angle map) |
| SNR_ref | 20 dB | 10 dB |

The web micro preset also changes the CFAR guard and training cells.

As a result, the paper and README figures and the live demo use the same preset names for different radars.

**Fix.** Keep one source of truth (load the web presets and settings from the golden JSON), or rename the web presets and document every difference.

**Test.** In `golden.test.ts`, check every web preset config and default setting against the golden values, field by field.

## S7-F4 (major, 2-D/geometry): Learn-mode equations contradict the implemented model, in both English and Turkish

**Evidence**
- Step 1 (`i18n.ts:334` EN, `:341` TR) shows `… + j2π·p_k·sinθ`.
- Step 5 (`i18n.ts:387`, `:390`) shows `+2π·p_k·sinθ`, again with no elevation term.
- The code (`synth.ts:3, 160, 238`) and brief revision 1 (`PROJECT_BRIEF.md:40`) use −2π(p_x·sinθcosφ + p_z·sinφ).

**Why it matters.** The text teaches the convention from before revision 1, and it hides the cone-angle term that causes S7-F1, S1-F2 and S3-F1.

**Fix**
- Step 1 should read `−j2π(p_x·sinθcosφ + p_z·sinφ)`.
- Step 5 should say that an azimuth-only array measures sinθcosφ.
- Change both languages.

**Test.** An approved snapshot or string test of `LEARN` against a sign constant exported from `synth.ts`.

## S7-F5 (minor, 2-D/geometry): other Learn-text simplifications that are wrong for supported configurations

| Step | Text | Problem |
|---|---|---|
| 2 (`i18n.ts:350`) | "R_max = f_s c/(2S)" | True only for complex IF. Real IF gives half (`radar.ts:105`), and the budget panel already shows the halved value. |
| 5 (`i18n.ts:389`) | "≈2/K rad" | K counts all virtual channels. With an elevated TX (AWR1843, K = 12) the azimuth aperture is L = 8, so the text understates Δθ by 1.5×. |
| 7 (`i18n.ts:413`) | "tips at ±75 m/s" | This is the tangential speed. The radial excursion is v_tip·cosβ, which is 0 when the radar looks along the rotor axis. It should say "up to". |
| 8 (`i18n.ts:423`) | "more TX → better angle resolution" | False when the extra TX is offset in z. |

**Fix and test.** Same as S7-F4.

## S7-F6 (minor): budget angle-resolution label shows K, but the value uses the azimuth array length

**Evidence.** `panels.ts:883` prints "(K=nVirt)", but `radar.ts:92-94` computes the value from the azimuth array length `arrayLen`. For the AWR1843 layout it prints "14.3° (K=12)". The value is also the unwindowed Rayleigh limit, while the range–angle map uses a Hann window by default, which is about 1.6× wider at −3 dB.

**Fix.** Label it "azimuth L = 8 of K = 12", and optionally show the windowed beamwidth.

**Test.** A unit test of the budget row text for the AWR1843 layout.

## S7-F7 (minor): the spectrogram shows a saturated field when it has no data

**Evidence**
- `spectrogram.toDb` fills empty columns with −300 dB.
- `AutoRange.update` (`plot.ts:242-259`) excludes these from the percentile but not from the maximum. The scale becomes med = −345, hi = −300, and the whole panel takes the top colour.
- Seen in `img/learn7_micro_en.png` and `img/micro_paused_initial.png`: solid yellow, colorbar "−345…−300 dB", on the micro-Doppler lesson opened with `?paused`.
- T1's `?paused&learn=n` screenshots are affected too.

**Fix.** Use the `filled` count, ignore the placeholders, and show "no data yet — press Play".

**Test.** `AutoRange` on an all-placeholder array returns a sentinel, and the panel draws no heatmap.

## S7-F8 (minor): the micro-Doppler preset does not show what Learn step 7 promises

**Evidence**
- The drone starts at (−2, 25, 3) approaching at 1.5 m/s. The pedestrian starts at (3, 15, 0) receding at 1.4 m/s.
- At t ≈ 3.3 s they are in the same 0.6 m range bin, 14° apart in azimuth. That is inside the 28.6° beam that feeds the spectrogram (`engine.ts:425-440`).
- In `img/micro_running.png` (t = 3.25 s), the drone's spectrogram shows only a ±1 m/s body line and no visible rotor modulation.
- Each blade has an RCS of 0.0025 m² (`targets.ts:205`) at SNR_ref 5 dB.

**Fix.** Keep the targets separated in range (or static), use a realistic blade/body RCS ratio (see S8), and use contiguous chirps as Python does (S2-F7).

**Test.** In the default micro scene the targets stay more than 3 range bins apart, and in every frame the drone's spectrogram has energy above −20 dB relative to the peak at |v| > 20 m/s.

## S7-F9 (minor): dB axes have no reference, panels apply different gains, and colorbars autoscale every frame

**Evidence**
- The range profile is the mean of |X|² over K·M (`engine.ts:259-262`). The range–Doppler map sums over K with the Doppler coherent gain (`engine.ts:321-322`).
- In `img/drone_running.png` the drone reads about −22 dB in the range profile and about −18 dB in the CFAR cut. The noise floors are −25 and −41 dB.
- Every axis is labelled only "Power [dB]".
- `AutoRange` refits each frame to [median − 3 dB, max]. Half the noise gets the lowest colour, and frames and presets cannot be compared. There is no lock and no SNR mode.

**Physics.** The gain differences are correct, but nothing explains them, so users read them as differences in target strength.

**Fix.** Label the dB reference or show SNR relative to noise, add a colorbar lock, and add one sentence on integration gain to Learn step 3.

**Test.** RD SNR − range-profile SNR = 10·log10(K·M/ENBW) ± 0.5 dB.

## S7-F10 (minor): the bird's-eye view's fixed 0…R_max scale and φ = 0 grid hide near-range errors

**Evidence**
- `panels.ts:638-640` fixes the scale at 0…R_max, which is 512 m in the drone preset (about 1 m per pixel).
- The 16 m error from F1 at 36 m is barely visible.
- The 0–50 m region, where elevation matters most, takes about 10 % of the panel.
- The FOV wedge and ring labels assume φ = 0.

**Fix.** Zoom to fit the targets, add manual zoom, and draw the elevation-beam footprint on the ground. This is a G5 requirement; a screenshot review is enough as a test.

## Checked and correct

- **Range–Doppler axes.** Bins are centred, hover readouts match, truth velocity is wrapped, and the sign convention (positive = receding) matches Learn step 3.
- **Spectrogram.** The span is ±λ/(4T_e) with T_e = n_TX·T_c, and its orientation matches the sign of the range–Doppler map.
- **Chirp panel.** τ uses slant R, f_b = Sτ + 2v_r/λ is consistent with the brief, and the delay exaggeration is labelled.
- **Range–angle fan.** The mapping sinθ = (a − A/2)/(A·d) matches Learn step 5.
- **Colormaps.** viridis and inferno, both perceptually uniform.
- **Learn formulas that are correct:** CA and OS α (K = 1), Hann PSL −31 dB, 4πvT_e/λ, Δv, v_max, the TDM phase and the impairments text. The Turkish text matches the English physics.
- **Python vs TypeScript.** On elevated point targets the two engines agree within 0.05 m (table in F1).

## Recommendations for G5

In priority order (from §6 of `expert_brief.md`):
1. Project the truth into measurement space and show z and φ everywhere (F1).
2. Use a single source for presets (F3).
3. Fix the Learn equations (F4, F5).
4. Base the micro-Doppler warnings on tip speed (F2).
5. Lockable, SNR-referenced colour scales and a "no data" state (F7, F9).

## Screenshots (`docs/audit/S7/img/`)

`automotive_running.png`, `drone_running.png`, `micro_running.png`, `drone_elevated_y20_z30.png`, `micro_paused_initial.png`, `learn5_ra_en.png`, `learn6_bev_tr.png`, `learn7_micro_en.png`.

## Sources used in the brief

- [TI AWR2944 visualizer guide](https://ti.com/document-viewer/ja-jp/lit/html/SWRU587A/GUID-80896397-9880-42BB-A03E-CAAAC7CABD67)
- [Altair WinProp radar signal processing](https://help.altair.com/Winprop/topics/winprop/user_guide/proman/results/proman_results_signal_processing.htm)
- [FMCW radar principles review (arXiv 2410.08483)](https://arxiv.org/pdf/2410.08483)
- [MathWorks pedestrian/bicyclist classification](https://www.mathworks.com/help/radar/ug/pedestrian-and-bicyclist-classification-using-deep-learning.html)
