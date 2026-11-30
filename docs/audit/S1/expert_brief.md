# S1 expert brief: 3-D geometry and FMCW signal model

Auditor S1, round 2 (2026-11-30). This brief was written from the literature before reading RadarLab code. It also serves as the requirements spec for the 3-D migration (Phase G0/G1/G2/G4) for geometry, frames and the beat model.

## 1. Frames and poses (required for 3-D)

| Frame | Definition |
|---|---|
| World W | Local ENU. Ground plane z_W = 0, z up. |
| Radar mount M | Origin at the array phase centre, at p_R = (x_R, y_R, h_R) in W. Attitude R_WM = Rz(−ψ_R)·Rx(ε_R)·Ry(ρ_R), with yaw ψ_R (boresight azimuth, clockwise from +y), tilt ε_R (positive = boresight up) and roll ρ_R. In M, boresight is +y, x is right and z is up. This is the current brief frame. |
| Target body B | Origin at the target reference point. Axes: x right, y forward (nose), z up. Attitude R_WB = Rz(−ψ)·Rx(θ_p)·Ry(φ_r), with yaw/heading ψ, pitch θ_p (nose up +) and roll φ_r. Use Euler ZXY (or quaternions), and document it in the conventions. |

A scatterer with body position b(t) and body velocity ḃ(t) gives:

- p_W = p_B(t) + R_WB(t)·b
- v_W = v_B + ω_W × (R_WB·b) + R_WB·ḃ. The ω×r term is required when attitude changes, for example a turning car or a pitching drone.
- Radar frame: p = R_WMᵀ(p_W − p_R), v = R_WMᵀ v_W. The radar is assumed static. For a moving radar, subtract v_R.

Measured quantities, all in the radar frame M:

- R = |p|. This is the **slant range**, the only range an FMCW radar measures.
- θ = atan2(p_x, p_y)
- φ = atan2(p_z, √(p_x²+p_y²))
- v_r = p·v/|p|

Ground range is ρ = √(x_W² + y_W²) about the radar foot, = √(R² − Δz²) with Δz = z_W − h_R, only when tilt and roll are 0. Height is z_W = h_R + R·sinφ_W, where φ_W is the elevation in W, not in M. (MathWorks `range2height`/`height2range` add curved-earth corrections; these matter only beyond ≈10 km. Flat earth is enough here.)

**Canonical numbers.** The case is a drone at altitude 30 m, a radar at h_R = 1 m, ground range 20 m, azimuth 30°.

| Quantity | Value |
|---|---|
| Δz | 29 m |
| R | 35.23 m |
| φ | 55.4° |
| u_x = sinθ·cosφ | 0.284 |
| u_y | 0.491 |
| u_z | 0.823 |

The same drone at 40 m ground range, flying straight at the radar at 5 m/s horizontally, has v_r = −5·40/49.41 = **−4.05 m/s**. The Doppler is not −5 m/s. A climb rate v_z adds v_z·sinφ.

Direction cosines measured by arrays:

- A horizontal ULA measures **u_x = sinθ·cosφ** (cone angle), not θ.
- A vertical pair measures u_z = sinφ.
- A tilted mount measures these in M, so they must be rotated to W before forming height or ground range.

Azimuth bias of an azimuth-only array that assumes φ = 0, θ̂ − θ in degrees (reproduced by `/tmp/audit/S1/cone.py`):

| θ \ φ | 10° | 20° | 30° | 45° | 55° |
|---|---|---|---|---|---|
| 5° | −0.08 | −0.30 | −0.67 | −1.47 | −2.13 |
| 15° | −0.23 | −0.92 | −2.05 | −4.45 | −6.46 |
| 30° | −0.50 | −1.98 | −4.34 | −9.30 | −13.33 |
| 45° | −0.86 | −3.36 | −7.24 | −15.00 | −21.07 |
| 60° | −1.47 | −5.53 | −11.41 | −22.24 | −30.22 |

## 2. Beat-signal model

The ramp is s_T(t′) = exp(j2π(f_c t′ + ½S t′²)), with t′ the time since the chirp start t_{m,t}.

The received echo for TX element at a_t and RX element at a_r is the transmitted signal delayed by τ(t), where:

- t_b = t − |p(t_b) − a_r|/c (bounce time, implicit)
- τ = (|p(t_b) − a_t| + |p(t_b) − a_r|)/c

Dechirping with s_T·conj(s_R) gives:

  x(t′) = A·exp(j2π[f_c τ + S τ t′ − ½ S τ²])

The three terms are:

- **f_c τ**: carrier phase. Its time variation is the Doppler term, and its element dependence is the spatial term.
- **S τ t′**: beat frequency S·τ (range).
- **−½Sτ²**: residual video phase (RVP). This is Carrara, Goodman and Majewski, *Spotlight SAR*, 1995, §B; Stove, IEE Proc. F 1992.

Expansions:

- Far field: τ ≈ 2R/c − (a_t + a_r)·û/c. The spatial term is −2π(d_k·û)/λ with d_k in metres, which is negative under this mixing sign.
- Linear motion inside a chirp: τ(t′) = τ_0 + (2v_r/c)·t′. The beat frequency is then f_b = S·2R/c + 2v_r/λ, so the range bin carries the **range-Doppler coupling** ΔR = f_D·c/(2S).
- Quadratic terms: the dropped intra-chirp terms are ½·a_r·t′² (radial acceleration, including v_t²/R) and the change of θ and φ within one chirp. For a rotor blade tip, a_r ≤ Ω²L: at 5400 rpm and L = 0.12 m, a_r ≈ 3.8·10⁴ m/s². Over a 100 µs ADC window this is a phase error of 4π·½·a_r·t²/λ ≈ 0.2 rad at 24 GHz. That is acceptable but not zero.
- TDM-MIMO: TX t starts at t_{m,t} = m·T_e + t·T_c. The angle snapshot then carries the Doppler phase 2π·(2v_r/λ)·t·T_c. It must be removed with the estimated v before the angle FFT. If v is aliased, the compensation is wrong by π per T_c for 2 TX (TI TIDUD31B §4.4.1.1: two hypotheses H₁ = e^{−jΔφ}, H₂ = −e^{−jΔφ}). The Doppler-induced shift of u_x is Δu = 2v_r·T_c/(d·λ)·(t-index slope).
- Real IF: x_r = Re{x}. The spectrum is Hermitian, so the unambiguous range halves and a target beyond R_max,real folds with Doppler and angle sign flips. The noise power per real sample is half the complex one.
- RVP magnitude: π·S·τ². At S = 30 MHz/µs and R = 100 m this is 0.042 rad; at 300 m it is 0.38 rad. It is constant over n and scales with R², so it only matters for long-range or high-slope cases. It does not change the range bin.
- Effective Doppler wavelength: the Doppler wavelength is c/(f_c + S·t′). Using λ = c/f_c (start frequency) biases velocity by S·t′_mid/f_c, about 0.3–1 %. Use the centre frequency of the ADC window for v and for the angle scale (TI uses the start frequency plus the ADC-start slope).

What a correct implementation must reproduce:

1. An independent exact-path synthesiser and the model agree to < 0.05 rad. The residual is near-field and retarded-time terms.
2. The beat peak sits at bin (2R/c·S + 2v_r/λ)·N/f_s.
3. v_r = p·v/|p| uses the 3-D velocity, including v_z.
4. The canonical drone numbers in §1.
5. TDM-compensated θ is unbiased up to |v| < v_max. The TI two-hypothesis test is needed beyond that.

## 3. Pitfalls where 2-D or planar assumptions break

1. **Slant versus ground range.** A ground-plane (x, y) built from slant R, or a 2-D EKF using h(x) = √(x² + y²), overestimates ground range by R − √(R² − Δz²). This is 15 m in the canonical case.
2. **Cone angle.** An azimuth-only array that sets φ = 0 reports asin(sinθ·cosφ) (table above). Both x/y and θ are wrong.
3. **v_r versus horizontal speed.** v_r = v_h·cosφ·cos(Δaz) + v_z·sinφ. A 2-D tracker that reads v_r as horizontal underestimates speed and cannot represent climb.
4. **Radar height and ground reference.** All targets, the ground plane, multipath and clutter must share one ground (z_W = 0) and one h_R. If "radar at z = 0" for some models and "ground at z = 0" for others, targets float or sink.
5. **Mount tilt.** A tilted radar measures φ_M = φ_W − ε. The element pattern applies in M, and height must be formed in W.
6. **Target attitude.** Heading is not atan2(v_x, v_y) in general: think of a hovering drone, crab angle, wind, or reversing. Multirotors pitch nose-down in forward flight (typically 5–25°), which tilts the rotor discs. That changes the aspect β of the blade flash and the micro-Doppler extent 2Ω·L·cosβ/λ. Birds pitch when climbing. Heading must follow the path when turning, and the ω×r velocity term must be included.
7. **Line-scatterer (blade) sinc.** Φ = (2π/λ)·ℓ·(ê·û) uses the 3-D blade direction ê. It is correct only if ê comes from the tilted rotor plane.
8. **FOV and warnings.** Grating-lobe and FOV limits apply to u_x, not to θ. There is no elevation-FOV warning, yet a target at φ = 55° is far outside a typical patch elevation beam (≈ ±20–30°). S3 covers the patterns.

## 4. Requirements for the 3-D redesign (G0/G1/G2/G4)

- **R1.** Add a world frame plus a radar mount pose {h_R, yaw, tilt, roll} in the config (py/ts identical, camelCase in TS). Synthesis works in M. Truth, the scene editor, the clutter and the two-ray ground use W with ground z = 0.
- **R2.** Targets carry a full 6-DoF trajectory: position, velocity, acceleration, yaw/pitch/roll and their rates. Body scatterers are rotated with R_WB(t), and velocities include ω×r. Defaults: heading follows the velocity only when the horizontal speed is above 0.1 m/s; drone pitch and roll follow from the commanded acceleration and drag, or are user-set.
- **R3.** Point cloud: estimate u_x and u_z where the array allows it. Otherwise flag "elevation unknown" instead of silently setting φ = 0. Then rotate (R, û) from M to W. Report slant R, ground range ρ and height z_W separately.
- **R4.** Tracker: a 3-D state (x, y, z, v_x, v_y, v_z) with h = (R, θ, [φ], v_r) in M after the pose transform. With azimuth-only arrays, use a known-altitude constraint or a 3-D state with weak z observability, and never treat slant R as ground range.
- **R5.** Keep the exact beat model (verified, §2). Optionally use the centre-frequency λ for Doppler and angle scaling, and the intra-chirp quadratic term for fast micro-motion.
- **R6.** Warnings: elevation outside the beam, slant range beyond R_max although the ground range is inside, and u_x beyond the grating-lobe limit.
- **R7.** Tests:
  - the canonical drone at 30 m altitude seen from 1 m (point-cloud ρ and z within 1 % with an elevation array; az-only: flagged);
  - the cone-angle table;
  - v_r of horizontal and climbing flight;
  - a tilted mount (±10°) where height is recovered;
  - a turning target whose heading follows the path;
  - a pitched drone whose blade aspect β shifts the flash (with S2);
  - an exact-path synthesiser cross-check for 3-D motion (< 0.05 rad).

## References

- TI, *TIDUD31B, Automotive short-range radar reference design*, §3.2 and §4.4.1.1: TDM-MIMO Doppler-induced phase compensation and velocity-ambiguity hypotheses. https://ti.com/document-viewer/lit/html/TIDUD31B/angle-estimation-with-tdm-mimo-and-velocity-ambiguity-t4918443-33.html
- TI, *SWRA554, MIMO radar* (TDM-MIMO virtual array, Doppler compensation). https://ti.com/lit/swra554
- Phase-difference-based Doppler disambiguation for TDM-MIMO FMCW radars, arXiv:2208.03231. https://arxiv.org/pdf/2208.03231
- MathWorks, `range2height` / `height2range` (slant range, height, elevation; flat and curved earth). https://de.mathworks.com/help/radar/ref/range2height.html, https://it.mathworks.com/help/radar/ref/height2range.html
- A. G. Stove, "Linear FMCW radar techniques", *IEE Proc. F*, 139(5), 1992: beat model, RVP.
- W. G. Carrara, R. S. Goodman, R. M. Majewski, *Spotlight Synthetic Aperture Radar*, Artech House, 1995: residual video phase.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., 2014, ch. 2 and 4: range-Doppler coupling, coordinate geometry.
- V. Winkler, "Range Doppler detection for automotive FMCW radars", EuRAD 2007.
- V. C. Chen, *The Micro-Doppler Effect in Radar*, 2nd ed., 2019: body frames, Euler rotations, rotor aspect β.
- J. Martin, B. Mulgrew, "Analysis of the theoretical radar return signal from aircraft propeller blades", IEEE Int. Radar Conf. 1990: line-blade sinc.
- Y. Bar-Shalom, X. R. Li, T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, 2001: polar/3-D measurement models.
- Peek, FMCW signal model thesis (University of Twente), for the intra-chirp derivation. https://www.utwente.nl/ewi/sacs/teaching/Thesis/peek.pdf
