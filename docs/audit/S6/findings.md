# S6 findings: propagation channel and hardware impairments

Auditor S6. The basis is `docs/audit/S6/expert_brief.md`. Evidence comes from `/tmp/audit/S6/checks.py`, run against the repository state of 2026-11-30 (sections A–G of its output are quoted below).

**Overlaps, handled by cross-reference only:**
- S3-F2: no element pattern, so the ground bounce and clutter get full gain.
- S3-F9: the mixed path is placed on the direct line of sight.
- S1-F3: the ground reference is inconsistent between py and ts and between target models.
- S8-F8/F9: polarisation; clutter σ has no material.

**Counts:** 0 critical, 4 major, 5 minor.

**Checked and correct (no finding)**
- Phase-noise PSD convention: two-sided S_φ = ℒ. The FFT shaping variance in Python and the Ornstein–Uhlenbeck (OU) variance π·L0·f_bw in the web are both correct.
- Range correlation φ(t) − φ(t−τ), with one realisation shared by every path.
- Two-ray image geometry, image velocity and the amplitude bookkeeping for a single element.
- IQ imbalance μ/ν and IRR; the test is exact.
- Interference burst length: 2.00 µs simulated against 2·B_IF/|ΔS| = 2.00 µs, with the instantaneous frequency inside ±f_s/2.
- Swerling gains.
- ADC LSB and clipping.
- The web Butterworth is a faithful port of scipy.

---

## S6-F1 (major; 2-D/geometry + material/RCS): the two-ray model uses Γ = −1 at every angle, has no polarisation or roughness, and neither engine ever uses it

**Code.**
- `python/src/radarlab/impairments.py:158-198`: `reflection_coeff=-1.0` is a constant.
- The only callers are `validation.py:287` (V5) and `tests/test_impairments.py:73`. `pipeline.py`/`Simulator` and every scene ignore it.
- The web has no multipath code at all (`grep twoRay|multipath web/src` finds nothing).

**Evidence (checks B and C).**
- Fresnel at 77 GHz, asphalt ε_r = 3.2 − 0.1j:

| ψ | 1° | 5° | 10° | 20° |
|---|---|---|---|---|
| \|Γ_V\| | 0.93 | 0.68 | 0.46 | 0.16 |
| \|Γ_H\| | 0.98 | 0.89 | 0.79 | 0.63 |

- Roughness ρ_s: 5 mm rough asphalt gives 0.37 at 5°; grass with σ_h = 2 cm gives 0.08 at 2°.
- Γ = −1 predicts lobing between +12 dB and −∞. |Γ| = 0.5 gives +7.0/−12.0 dB.
- At h_r = 1 m, h_t = 0.5 m and d = 10 m: |F|⁴ = 11.9 dB with Γ = −1, 7.1 dB with asphalt V-pol and 10.3 dB with asphalt H-pol.
- V5 compares the code against the same Γ = −1, isotropic, single-element formula. It is circular and cannot catch either error. This is the "approximate" model noted in the task.

**Physics.** Specular reflection depends on grazing angle, polarisation, material and roughness. At mm-wave the specular term is often destroyed above a few degrees. With Γ = −1 everywhere, the model shows too-deep fades and +12 dB peaks for close or low targets such as pedestrian legs and car bumpers. The report §7 row 10 already lists multipath as "not tested".

**Fix (G2, brief §2 and R2–R3).**
- Add a `Ground(material, roughness)` object. It gives Γ_{H/V}(ψ, ε_r(f))·ρ_s, with polarisation taken from the radar config (S8).
- Use four paths with separate TX and RX legs (S3-F9) and pattern weights (S3-F2).
- Enable it automatically when a ground or radar height exists, in py and ts, with golden vectors.

**Tests.**
- Γ(ψ) against closed-form Fresnel within 1e-9.
- At ψ = 10° on asphalt V-pol, the null depth is −12 ± 1 dB.
- Python and web two-ray spectra agree.
- V5 gets a second variant with a Fresnel Γ.

## S6-F2 (major; 2-D/geometry, material/RCS; overlaps S8-F9): clutter is not ground clutter, follows the wrong range law, and differs between py and ts

**Code.**
- Python `scene.py:522-532`: z = 0 (radar height), uniform in area, Exp(mean = 1 m²) per point, independent of R, ψ and material.
- Web `synth.ts:327-333`: z = −0.5 m, r uniform (not area), σ = 10^{U(−5,20)/10}·(r/R_ref)^1.2 ("larger patches far away"), 24 points.

**Evidence (check G; power per 0.5 m bin, normalised to R_ref = 10 m).**

| R | Python static_clutter | constant-γ (γ = −15 dB, h_r = 1 m) |
|---|---|---|
| 5 m | 27.3 dB | −2.8 dB |
| 10 m | 17.8 dB | −14.8 dB |
| 20 m | 8.0 dB | −26.8 dB |
| 40 m | 0.0 dB | −38.9 dB |

- Python falls about 9 dB per octave (R⁻³). Physics gives 12 dB per octave (R⁻⁴, because σ_cell ≈ γ·h_r·Δθ·ΔR is constant at low grazing angles).
- The web model gives R^−2.8.
- The absolute level has no physical meaning in either engine.
- The two engines model different clutter, so py↔ts parity of any clutter scene is broken.

**Physics.** σ_c = σ⁰(ψ, material)·A_cell with σ⁰ = γ·sin ψ (Nathanson; Ulaby & Dobson). Clutter lies on the ground and is weighted by the element pattern at its depression angle and by F⁴.

**Fix (brief R4).**
- One clutter generator on z = 0, based on cell area, using σ⁰(ψ, material) from S8.
- Optional K-distributed amplitude and a wind Doppler spread (Billingsley).
- The same algorithm in py and ts, with golden vectors.

**Test.**
- Mean clutter power per range cell follows a slope of −40 ± 2 dB/decade (constant-γ, low ψ).
- The power scales linearly with ΔR and with γ.
- py and ts agree.

## S6-F3 (major): no anti-alias filter; out-of-band targets fold in at full power, and the "LPF" cannot fix it

**Code.**
- `signal.py:177-186` (and `synth.ts`) evaluate the beat directly at f_s, with no IF band limit.
- `impairments.if_filter` (`impairments.py:83-94`) and the web `applyReceiverImpairments` (`engine.ts:363-375`) filter **after** sampling.

**Evidence (check A; f_s = 10 MHz, S = 20 MHz/µs).**

| mode | R_max | true R | appears at | power vs true 20 dB |
|---|---|---|---|---|
| complex | 74.9 m | 97.4 m | 22.5 m | 19.4 dB |
| complex | 74.9 m | 164.9 m | 14.9 m | 19.4 dB |
| real | 37.5 m | 48.7 m | 26.4 m | 11.6 dB (expected real-mode level 14.0 dB) |

A 4th-order LPF at 0.45·f_s, applied with `if_filter`, still leaves the alias at 19.4 dB. The real-data report (§5, line 153-154; §7 row 6) attributes the false alarms in the real captures to aliased far clutter, and states that "the simulator has no anti-alias filter".

**Physics.** The AWR IF chain has an analog anti-alias LPF plus a steep digital decimation filter. Beat frequencies beyond the IF band are attenuated by tens of dB before they can alias. A digital filter on already-aliased samples cannot separate them.

**Fix (brief R6).**
- Apply an analytic per-scatterer weight H_LPF(f_b), with f_b = S·τ + f_D, in the synthesiser (cheap).
- Alternatively, synthesise on an oversampled grid, filter, then decimate.
- Rename the post-sampling LPF ("digital LPF"), or drop it.

**Test.** A target at 1.3·R_max is attenuated by at least |H_LPF(1.3·f_max)| ± 1 dB (for example ≥ 30 dB for a 6th-order filter) in both engines.

## S6-F4 (major): DC offset, the DC/1-over-f Doppler skirt and per-RX gain/phase mismatch are missing in both engines

**Code.**
- The `impairments.py` docstring has no DC model.
- `web/src/sim/impairments.ts:16-17` states it explicitly: "The Python reference has no DC-offset or per-channel gain/phase-mismatch model yet (roadmap E1)".
- Leakage (`signal.py:84-100, 187-198`) is static, so MTI removes it completely. Its only Doppler spread is the phase-noise residual: check E gives a skirt of −69 dBc at range bin 10 for the default ℒ.

**Evidence.** The UW AWR1843 captures (report §1, §7 rows 2–4) show:
- a per-channel DC offset with a Doppler skirt causing 7.3 near-DC false detections per frame;
- array coherence of 0.92.

None of these can be produced. The CFAR/MTI conclusions near range bin 0 are therefore optimistic.

**Fix (brief §6, R6).**
- A complex DC constant per RX.
- 1/f IF noise or a random walk of the leakage amplitude and phase in slow time.
- A `channel_gain`/phase table per virtual channel, with a calibration step (shared with S3).

**Test.**
- Fit the DC level and skirt slope to the UW capture (`test_uw_mat.py`). Near-DC false-alarm counts within a factor of 2 of the real data.
- After injecting a known mismatch, array coherence is 0.92 ± 0.02.

## S6-F5 (minor): the IF HPF is a single digital 1st-order section, starting at the first ADC sample with zero state

**Code.** `impairments.py:83-94` (`lfilter`, zero initial state per chirp, applied on the f_s grid); the web is the same (`impairments.ts:315-349`, `engine.ts:363-370`). The default is 150 kHz, 1st order.

**Physics.**
- The AWR HPF is analog: HPF1 (175/235/350/700 kHz) cascaded with HPF2. It runs from the chirp start, and `adcStartTime` exists precisely to let its transient settle.
- In the model the transient appears at sample 0 regardless of `adc_start_time`. With +40 dB leakage and a 1st-order corner at 150 kHz (τ = 1.06 µs, about 10.6 samples at 10 MHz), the step needs about 49 samples to fall below the noise. A real chip with adcStartTime of a few µs would already be partly settled.
- The real filter is the same on I and Q, so it cannot produce the asymmetric notch seen in the real data (report §7 row 1). That needs separate I and Q filters, i.e. a frequency-dependent IQ imbalance.

**Fix.**
- Run the filter analytically from t = 0 of the ramp, or pre-roll it over adcStartTime.
- Add an HPF1+HPF2 cascade preset (AWR settings).
- Add optional I/Q-specific corners.

**Test.**
- The transient energy in the first ADC samples decreases with adc_start_time as exp(−2π f_c·t_adc).
- The cascade response matches the TI corner table within 0.5 dB.

## S6-F6 (minor, test honesty): the phase-noise generator under-represents the residual at short delay, and V4 tests only a long delay

**Evidence (check D, 40 realisations, default `PhaseNoise`).**

| delay τ (target range R) | simulated / analytic residual variance |
|---|---|
| 0.67 ns (0.1 m leakage) | 0.756 |
| 33 ns (5 m) | 0.790 |
| 333 ns (50 m) | 0.968 |
| 1 µs (150 m) | 0.983 |

V4 (`validation.py:223-263`) checks only τ = 0.68 µs (R = 102 m), where the bias is small. It claims "var within ±2 %" without stating that this holds only there.

**Physics.** Linear interpolation of φ on the 50 MHz grid attenuates components near f_gen/2. For small τ the residual is weighted by f², so it is dominated by exactly those components. The leakage and near-range skirt are about 1.2 dB too low. The web uses the same grid and interpolation, so it is affected too.

**Fix.** Raise `fs_gen` adaptively for short τ, or for the leakage path use the exact small-τ form Δφ ≈ τ·φ'(t), with φ' generated from S_φ·(2πf)².

**Test.** Run V4 at τ = 0.67 ns, 33 ns and 1 µs, each within ±5 %, in py and ts.

## S6-F7 (minor; 2-D/geometry): the interference model is Python-only, its INR does not depend on geometry, and its steering is azimuth-only

**Code.** `impairments.py:202-253`:
- `inr_db` is fixed, independent of `distance`, the interferer's EIRP and the antenna gains;
- `steer = exp(−j2π·rx_pos·sinθ)` has no φ/z term (the target path in `signal.py:183-185` does have one);
- the IF band is an ideal brick wall (`keep`), not the IF chain;
- it is not used by `pipeline.py`, and the web has no interference.

**Physics.** The one-way Friis power ∝ R⁻² makes INR geometry-dependent; it is typically +30 to +60 dB at tens of metres (Brooker 2007). An interferer on a car or drone has elevation. The burst shape is set by the real HPF/LPF.

**Fix (brief R7).** Specify the interferer by pose, P_t and G_t. Compute INR with Friis and the S3 patterns. Use 3-D RX steering. Pass the burst through the same IF chain (S6-F3, S6-F5). Port it to the web with a UI toggle.

**Test.**
- INR falls by 6 dB per doubling of distance.
- The interference DoA from the virtual array matches (θ, φ) for an elevated interferer.
- py and ts agree.

## S6-F8 (minor): no atmospheric or rain attenuation

**Code.** `signal.py:53-68`: the amplitude has R⁻² (or radar equation) only. There is no `exp(−γR)` anywhere (grep `atmos|rain` finds nothing).

**Numbers (brief §4; ITU-R P.676/P.838).**
- Two-way loss at 200 m in clear air: 0.16 dB at 77 GHz, i.e. negligible.
- Rain at 25 mm/h: about 10 dB/km at 77 GHz, which gives about 4 dB two-way at 200 m. At 24 GHz it is about 4 dB/km, giving about 1.6 dB.
- For 60 GHz presets, O₂ gives about 15 dB/km, i.e. 6 dB two-way at 200 m.

**Fix.** Add a `weather` scene parameter with a γ(f) table, applied per path (including multipath legs).

**Test.** Echo power ratio between 100 m and 200 m (after removing R⁻⁴) equals 2·γ·0.1 km ± 0.05 dB.

## S6-F9 (minor): ADC and IQ settings are not hardware-like and differ between py and ts

**Code.**
- Python `adc_quantize` defaults to full scale = 4 × rms of the current cube (`impairments.py:64-66`). This is a per-frame AGC: a strong target entering the scene lowers the gain for all others, which no AWR does.
- The web uses a fixed 50 dB above σ (`impairments.ts:66`, `engine.ts:377`), so the two engines disagree by default.
- IQ imbalance uses one (g, δ) for every RX (`impairments.py:141-145`, `engine.ts:362`). Real devices differ per RX.
- The ADC is applied after IQ imbalance and the digital filters. That order is right for the digital stage, but because the filters are digital (S6-F3, S6-F5), quantisation occurs after "analog" filtering only nominally.

**Fix.**
- Fixed full scale referred to the input (dBFS from the RX gain), identical default in py and ts.
- Per-RX IQ parameters.

**Test.**
- Clipping count and quantisation noise are unchanged when a second target is added.
- py and ts ADC output is identical for the same cube and settings.

---

## Tests that should exist (summary)
- Two-ray with Fresnel Γ and four MIMO paths (F1).
- Clutter range law and py/ts parity (F2).
- Out-of-band attenuation (F3).
- DC/skirt/mismatch fitted to the UW data (F4).
- HPF settling versus adcStartTime (F5).
- Phase-noise variance at three delays (F6).
- Interference Friis and 3-D DoA (F7).
- Weather loss (F8).
- ADC with fixed full scale (F9).

All need both py and ts versions and golden vectors at conventionVersion 3.
