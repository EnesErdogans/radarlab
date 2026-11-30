# S6 expert brief: propagation channel and hardware impairments

Auditor S6. Written from the literature before reading RadarLab code. It is also the requirements spec for G2 (radar pose, ground plane, two-ray, clutter) and for the receiver-chain part of the 3-D migration.

## 1 Frames and geometry (3-D)
- World ENU, ground plane z = 0. Radar phase centre at p_r = (0, 0, h_r), mount pose (yaw, tilt, roll). Target scatterer at p = (x, y, z) with z measured **from the ground**.
- Direct path: R_d = |p − p_r|. Image of the radar (or of the target) in the ground: p_r' = (0, 0, −h_r). Image path: R_i = |p − p_r'|.
- Grazing angle at the specular point: ψ = atan((h_r + h_t)/d), d the horizontal distance.
- Depression angle of the direct ray: φ_d = atan((h_t − h_r)/d); of the ground ray at the radar: φ_i = −atan((h_r + h_t)/d). Both go through the element pattern G(θ, φ) (see S3-F2).

## 2 Ground reflection and true two-ray (four-path) model
Monostatic radar over flat ground has four two-way paths (Skolnik, *Radar Handbook* 3rd ed. ch. 26; Richards, *Fundamentals of Radar Signal Processing*; [two-ray model](https://en.wikipedia.org/wiki/Two-ray_ground-reflection_model); FMCW height from multipath, [arXiv 2312.11148](https://arxiv.org/pdf/2312.11148)):

| path | TX leg | RX leg | delay | amplitude |
|---|---|---|---|---|
| direct | d | d | 2R_d/c | 1 |
| mixed 1 | d | i | (R_d+R_i)/c | Γ·ρ_s·g_i/g_d |
| mixed 2 | i | d | (R_d+R_i)/c | Γ·ρ_s·g_i/g_d |
| image | i | i | 2R_i/c | (Γ·ρ_s·g_i/g_d)² |

For a MIMO array the two mixed paths are **not** equivalent: mixed 1 leaves every TX in the direct direction and arrives at every RX from the image direction, so its spatial phase is exp(−j2π(tx_k·u_d + rx_k·u_i)), mixed 2 the reverse. Only for a single element do they merge to 2Γ.

Propagation factor (far field, single element): F = 1 + Γρ_s·(R_d/R_i)·exp(−jk(R_i − R_d)), received power ∝ |F|⁴/R⁴. With Γ = −1: |F|² = 4 sin²(2π h_r h_t/(λd)); nulls at d_n = 2h_r h_t/(nλ); envelope from +12 dB to −∞. With |Γρ_s| < 1 the envelope is (1 ± |Γρ_s|)⁴, e.g. |Γ| = 0.5 → +7.0 / −12.0 dB.

**Fresnel coefficients** (Balanis, *Advanced Engineering Electromagnetics* ch. 5), grazing angle ψ, complex ε_r:
- Γ_H = (sin ψ − √(ε_r − cos²ψ)) / (sin ψ + √(ε_r − cos²ψ))
- Γ_V = (ε_r sin ψ − √(ε_r − cos²ψ)) / (ε_r sin ψ + √(ε_r − cos²ψ))
- Pseudo-Brewster angle for V: ψ_B ≈ atan(1/√Re ε_r) (asphalt ≈ 29°).

Numbers at 77 GHz (my script, `/tmp/audit/S6/checks.py`): asphalt (ε_r ≈ 3.2 − 0.1j) |Γ_V| = 0.93/0.68/0.46/0.16 at ψ = 1/5/10/20°, |Γ_H| = 0.98/0.89/0.79/0.63. Concrete and wet soil are similar. Γ ≈ −1 only holds below about 2°.

**Roughness** (Ament / Beckmann–Spizzichino): ρ_s = exp(−½ (4π σ_h sin ψ/λ)²). At 77 GHz (λ = 3.9 mm): asphalt σ_h = 1 mm gives 0.96 at 5°; σ_h = 5 mm gives 0.37 at 5°; grass σ_h = 2 cm gives 0.08 at 2°. At mm-wave the specular term collapses quickly and diffuse scattering takes over.

**Polarisation.** AWR/IWR boards use linear patch antennas. Γ_H or Γ_V must follow the board's polarisation orientation relative to the ground, so it is a radar-config parameter.

**Lobing scale.** The lobe period in d is λd²/(2h_r h_t). At 77 GHz with h_r = 1 m, h_t = 0.5 m and d = 20 m it is 1.6 m. That gives deep multi-dB fades within a few frames for a walking target. This is a real effect, seen in the measured data of arXiv 2312.11148.

## 3 Clutter vs grazing angle and terrain
- Area clutter per range–azimuth cell: σ_c = σ⁰(ψ)·A_c, with A_c = R·Δθ_eff·ΔR/cos ψ (beam-limited, low grazing) and Δθ_eff the azimuth beamwidth or the azimuth-bin width after DoA.
- Constant-γ model: σ⁰ = γ·sin ψ, with γ ≈ −10 to −20 dB for rough ground (Nathanson, *Radar Design Principles*; Long, *Radar Reflectivity of Land and Sea*; Ulaby & Dobson, *Handbook of Radar Scattering Statistics for Terrain*). At low grazing σ⁰ falls off faster ("critical angle"), and the two-ray factor F⁴ multiplies it.
- Consequence: with h_r fixed and ψ ≈ h_r/R, σ_c ≈ γ·h_r·Δθ·ΔR is roughly **independent of R**, so clutter power per cell ∝ R⁻⁴ (and steeper below the critical angle). Point clutter uniform in area with a fixed mean RCS gives R⁻³ instead.
- Amplitude statistics: Rayleigh for coarse cells, but K/Weibull/log-normal for fine mm-wave cells (Ward, Tough & Watts, *Sea Clutter*; Billingsley, *Low-Angle Radar Land Clutter*). Doppler spectrum: wind-blown vegetation gives a narrow exponential spectrum (Billingsley). Static points alone have no spectral width.
- Clutter must sit on the ground (z = 0) and pass through the element pattern at its depression angle.

## 4 Atmospheric and rain attenuation
- Clear air ([ITU-R P.676](https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.676-13-202208-I!!TOC-HTM-E.htm)), sea level, 7.5 g/m³: about 0.2 dB/km at 24 GHz (water-vapour line at 22.2 GHz) and about 0.4 dB/km at 77 GHz (O₂ wing). At 60 GHz it is about 15 dB/km (O₂ peak), which matters for 60 GHz presets.
- Rain (ITU-R P.838, γ = k·R^α): 25 mm/h gives about 4 dB/km at 24 GHz and about 10 dB/km at 77 GHz.
- Two-way loss = 2·γ·R/1000 dB. At 77 GHz and 200 m that is 0.16 dB in clear air (negligible) but about 4 dB in heavy rain. A correct model is one scalar exp(−γR) per path. Rain backscatter clutter is optional.

## 5 Phase noise and range correlation
- Beat phase residual: Δφ(t) = φ(t) − φ(t − τ). Its PSD is S_Δφ(f) = 4 sin²(πfτ)·S_φ(f) and its variance is ∫S_φ(f)·4 sin²(πfτ) df (Budge & Burt 1993; Siddiq et al., "Detailed Analysis and Modeling of Phase Noise and Systematic Phase Distortions in FMCW Radar Systems", IEEE JMW 2022, [cris.fau.de](https://cris.fau.de/publications/281301680)).
- Short τ (leakage, about 1 ns): the residual is ∝ τ², strongly suppressed. It is still the dominant near-range skirt, because the leakage is 40–60 dB above the targets ([arXiv 1809.06708](https://arxiv.org/pdf/1809.06708), [1807.06324](https://arxiv.org/pdf/1807.06324)).
- Convention: ℒ(f) (SSB, dBc/Hz) equals the two-sided S_φ(f). AWR1843 datasheet: −95 dBc/Hz at 1 MHz (77 GHz).
- One realisation per frame, shared by every path. Linear interpolation of a sampled φ(t) underestimates the high-frequency part, which dominates for small τ, so the generator must be checked at the leakage τ, not only at long range.

## 6 TX→RX leakage, DC offset, DC skirt
- Leakage: a path at τ_L of 0.1–1 ns (on-chip, in-package, radome or bumper). Its beat lies at S·τ_L (kHz), below the HPF corner. It is static, but it carries phase noise and slow LO drift.
- DC offset: mixer self-mixing and LO feed-through give a complex constant per RX, often larger than the noise. It produces a spike at range bin 0 at zero Doppler.
- DC skirt in slow time: 1/f IF noise and thermal drift of the leakage give spread in Doppler around range bin 0. The RadarLab real-data report §7 rows 2–3 observe it in the UW AWR1843 captures.

## 7 IF chain: HPF, LPF, anti-alias, ADC
- TI AWR1843: HPF1 (175/235/350/700 kHz, 1st order) cascaded with HPF2 (350k–2.8 MHz), then an IF anti-alias LPF and a digital decimation filter. The decimation filter has a steep stopband, so far targets beyond f_s (complex) or f_s/2 (real) are attenuated, not folded at full power. The ADC is 12-bit Σ-Δ with decimation. (TI AWR1843 datasheet and "Programming chirp parameters" app note SWRA553.)
- The HPF is analog and continuous in time. It must be applied **before** sampling, and its state carries through the idle time. The chirp-start transient is what adcStartTime is chosen to skip.
- Anti-aliasing can only be simulated by synthesising on an oversampled grid (or with an analytic attenuation |H_LPF(f_b)| per scatterer) and then decimating. A digital LPF applied to already-sampled data cannot remove aliases.
- ADC: fixed full scale referred to the input, clipping, and quantisation noise LSB²/12. There is no per-frame AGC.

## 8 IQ imbalance
- y = μx + νx*, μ = (1 + g e^{−jδ})/2, ν = (1 − g e^{jδ})/2, IRR = |μ|²/|ν|². Examples: g = 0.5 dB with δ = 3° gives about 29 dB; 1 dB with 5° gives about 23 dB.
- The image appears at −f_b, i.e. the mirror range bin in complex mode. Each RX has its own (g, δ), and the I and Q filters can differ, which gives a frequency-dependent imbalance and the asymmetric HPF notch.

## 9 FMCW mutual interference
- Victim IF from an interferer (one-way): the received power follows Friis, P_i = P_t G_t G_r λ²/((4π)² R²), against R⁻⁴ for targets. INR is therefore geometry-dependent and usually large.
- Difference frequency f_v(t) − f_i(t) sweeps through the IF band. Burst duration T_b = 2·B_IF/|S_v − S_i|. Inside the burst the IF is a chirp of rate S_v − S_i, which raises the noise floor across the range spectrum (Brooker 2007; Kim, Lee & Kim, IEEE Access 2018; Toth et al. 2018).
- Equal slopes with a time offset give a coherent ghost target. The burst passes the real IF LPF and HPF; a brick-wall window is an approximation.
- The interferer arrives at the victim RX from its own 3-D direction (θ, φ). Only the RX steering applies.

## 10 What a correct implementation must reproduce (numbers)
1. Two-ray nulls at d_n = 2h_r h_t/(nλ) with λ at the window centre. Γ = −1 envelope +12 dB; with Fresnel V-pol asphalt at ψ = 10° the null depth is about −12 dB instead of −∞.
2. Constant-γ clutter: cell power slope −40 dB/decade in R at a fixed h_r.
3. Phase-noise residual variance equal to the analytic integral within a few per cent at τ = 0.67 ns, 33 ns and 1 µs.
4. A target at 1.3·R_max is attenuated by the anti-alias filter (≥ 30 dB with a realistic filter), not folded at full power.
5. IRR matches |μ|²/|ν|² exactly.
6. Interference burst length 2B_IF/|ΔS|.
7. Rain attenuation of 77 GHz at 25 mm/h is about 10 dB/km.

## 11 Assumptions that break in 2-D / planar geometry
- Radar at z = 0 with targets "at z = 0" means the targets are at the radar height, not on the ground. Ground, clutter and two-ray need z measured from the ground and an explicit h_r.
- The grazing angle, Fresnel Γ, roughness, the clutter cell area and the element-pattern weight of the ground bounce all depend on elevation.
- The MIMO spatial signature of the mixed paths needs separate TX and RX legs (see S3-F9).
- Interference DoA and leakage need 3-D antenna positions.

## 12 Requirements for the 3-D / material redesign (G2)
- R1 Radar pose: `height`, `tilt`, `yaw`. Targets and clutter are defined with z from the ground.
- R2 `Ground` object: material from the S8 library (ε_r(f)), roughness σ_h, polarisation from the radar. It computes Γ_H/Γ_V(ψ)·ρ_s per path.
- R3 Four-path synthesis per scatterer, with separate TX and RX directions and the element pattern on each leg. It is on by default when a ground exists, in both engines.
- R4 Clutter generator on z = 0: σ⁰(ψ, material) (constant-γ plus critical angle), cell-area based density, optional K-distribution and wind Doppler spread.
- R5 Atmospheric and rain loss per path (P.676 and P.838 tables at 24/60/77 GHz).
- R6 Receiver chain in physical order: (leakage + DC + 1/f) → analog HPF (continuous state from the chirp start) → anti-alias LPF on an oversampled grid → decimate → ADC (fixed FS) → IQ imbalance per RX, in both engines with golden vectors.
- R7 Interference: Friis power from the interferer pose, 3-D RX steering, filtered by the same IF chain, and exposed in the web UI.
- Tests: the list in §10, each in both py and ts.
