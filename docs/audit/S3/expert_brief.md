# S3 expert brief: antennas, virtual array and direction of arrival (3-D)

Auditor S3, 2026-11-30. Written from the literature before the RadarLab code was opened. It is also the requirements spec for roadmap G3 (az/el element patterns, 2-D virtual arrays, joint az/el DoA, 3-D point cloud).

## 1. Geometry and the far-field steering vector (full 3-D)

Brief frame: radar at the origin, boresight +y, x right, z up. θ = atan2(x, y), φ = atan2(z, hypot(x, y)). The unit line-of-sight vector is

    û = (u_x, u_y, u_z) = (sinθ·cosφ, cosθ·cosφ, sinφ).

Element k of the virtual array sits at p_k = (x_k, 0, z_k) in wavelengths (antennas lie in the x–z plane; any y offset of the radome is ignored). Under the brief's mixing convention, the far-field spatial phase of the TX t → RX r path is

    ψ_k = −2π·(p_tx,t + p_rx,r)·û = −2π·(x_k·u_x + z_k·u_z),   p_k = p_tx + p_rx   (virtual element, far field).

Consequences:
* **A horizontal (azimuth-only) array measures u_x = sinθ·cosφ, not sinθ.** This is a cone angle: all directions on the cone u_x = const give the same response.
* **A vertical array measures u_z = sinφ.** A 2-D (x–z) array measures (u_x, u_z), and u_y = +√(1 − u_x² − u_z²) follows (front half-space only).
* **The correct 3-D point** is x = R·u_x, z = R·u_z, y = R·u_y. Then θ = atan2(x, y) and φ = asin(u_z).
* **If an azimuth-only array assumes φ = 0:**
  * x = R·u_x is still correct;
  * y = R·√(1 − u_x²) = √(y² + z²) is too large;
  * z = 0;
  * θ̂ = asin(sinθ·cosφ), which is biased towards boresight.

  Example: a drone 30 m above the radar and 50 m ahead (θ = 0). The estimate is ŷ = 58.3 m, an error of +8.3 m, and the altitude is lost. At θ = 20° the error is θ̂ = 17.3° (−2.7°).
* **Far-field validity.** The Fraunhofer distance is 2D²/λ. For the AWR1843 virtual aperture D ≈ 3.5 λ this gives 24.5 λ ≈ 9.5 cm at 77 GHz, so it does not matter for this simulator. The wideband phase error over the aperture (B/fc ≈ 5 %) is also small for D ≤ 4 λ.

## 2. Element patterns (azimuth AND elevation)

The received amplitude of path k is scaled by the one-way field pattern of the TX and the RX element:

    A_k ∝ √(G_tx,t(θ, φ)·G_rx,r(θ, φ)) · √σ / R²,

and both patterns depend on azimuth and elevation. Neither pattern is a scalar gain.

Board numbers:
* **TI AWR1843BOOST / IWR1843BOOST** (series-fed patch arrays, Rogers RO4835), [TI radar toolbox, antenna radiation patterns, iwr1843boost](https://dev.ti.com/tirex/content/radar_toolbox_2_30_00_12/hardware_docs/antenna_radiation_patterns/iwr1843boost.html):
  * azimuth FoV ±60°, elevation FoV ±15°;
  * peak gain about 7 dBi (76–81 GHz);
  * listed angular resolution 15° in azimuth and 58° in elevation.

  The patterns are published only as plots. The elevation beam is narrow because each element is a vertical series-fed patch column. A target at 30–45° elevation, such as a drone overhead at close range, is therefore attenuated by tens of dB two-way, so it can be missed in reality while an isotropic model detects it.
* **TI IWR6843AOP** (antenna-on-package, 60–64 GHz, 3 TX × 4 RX), [TIDUEP1](https://ti.com/document-viewer/lit/html/TIDUEP1A/iwr6843aop-antenna-on-package-evm-id-d7a1c560-4a49-4c58-8dc4-c297aa47ce9a.html): 120° FoV in azimuth and in elevation, with uniform angular resolution in both. That makes it the canonical "drone/people overhead" board.

**Requirement.** Use per-element (or per-TX/RX) gain tables G(θ, φ) on a grid, interpolated bilinearly. Ship them for AWR1843BOOST and IWR6843AOP, digitised from the TI plots. If no table is available, use an analytic fallback:
* G(θ, φ) = G0·cos^{q_az}(θ)·cos^{q_el}(φ) with q chosen from the half-power beamwidth: cos^q(θ_3dB/2) = 0.5.
* For the AWR1843BOOST elevation beam (±15° at about −6 dB two-way, i.e. about −3 dB one-way) this gives q_el ≈ 20.
* A 1 × 4 series-fed column at 0.5–0.7 λ pitch gives an array factor with this beamwidth.

The pattern also weights clutter, ground multipath (the ground image at −φ_i is suppressed by the elevation beam) and the SNR budget (`'physical'` mode).

## 3. Virtual arrays (TDM-MIMO)

| Board | TX positions (λ) | RX positions (λ) | Virtual array |
|---|---|---|---|
| AWR1843BOOST / IWR6843ISK | TX1 (0, 0), TX2 (1, 0.5) elevated by λ/2, TX3 (2, 0) | 0, 0.5, 1, 1.5 | 8-element λ/2 azimuth ULA (TX1 + TX3) plus a 4-element row at z = λ/2 overlapping x = 1…2.5 λ |
| IWR6843AOP | 3 TX | 4 RX | about a 4 × 4 λ/2 grid, roughly half filled: 12 virtual elements on a planar layout |

Notes:
* **AWR1843BOOST / IWR6843ISK.** The TI SDK default chirp order is TX1, TX3, TX2 (`chirpCfg` masks 1, 4, 2). The TDM time slot therefore differs from the TX index, and motion compensation must use the **slot** index.
* **IWR6843AOP.** TI describes the layout through `antGeometry0/1` and **`antPhaseRot`** (±1 per virtual channel). The RX patches are mirrored, which gives a 180° phase flip on some channels. My recollection of the SDK 3.5 values, not yet checked against the SDK `.cfg` files:
  * `antGeometry0 -1 -1 0 0 -3 -3 -2 -2 -1 -1 0 0`
  * `antGeometry1 -1 0 -1 0 -3 -2 -3 -2 -3 -2 -3 -2`
  * `antPhaseRot 1 -1 1 -1 …`

  [TI E2E thread](https://e2e.ti.com/support/sensors-group/sensors/f/sensors-forum/1047535/awr6843aopevm-antenna-geometry-definition-when-data-processing-chain-is-not-used) confirms the RX phase-rotation vector {1, 1, 1, 1, −1, −1, −1, −1} in the gesture demo, and that "the 180 phase jump between the antennas can be compensated the same way as the phase compensation". G3 must take the exact geometry from the SDK `.cfg` files.
* **Grating lobes.** These are avoided only for spacing d ≤ λ/2 along each axis. For d > λ/2 the unambiguous region is |u| < 1/(2d), and a target outside it aliases to u − k/d **without any visible sign**. A simulator must warn about this (or show it) per axis.
* **Elevation resolution.** With two rows at Δz = λ/2 there is effectively no elevation resolution (TI lists 58°). It gives an **estimate** of the elevation of a single dominant scatterer per azimuth beam, not a separation of targets. Two targets in the same range–Doppler–azimuth cell at different elevations (for example a direct path and its ground image) give one mixed phase.

## 4. Estimators

* **FFT (Bartlett) beamforming.** Zero-pad the ULA (and the 2-D grid for planar arrays) and refine with interpolation. Rayleigh resolution is Δu ≈ 2/(N·d·2) = 1/(N·d): for 8 × λ/2 that is 0.25, i.e. 14.3° at boresight (TI: 15°). The peak sidelobe level is −13.3 dB with rectangular weighting.
* **Elevation, TI method (mmWave SDK AoA DPU).**
  1. Run the azimuth FFT on the z = 0 row.
  2. For each azimuth peak (several peaks per RD cell are allowed), form the beam outputs of the azimuth row and of the elevated row **at that azimuth**.
  3. The phase difference gives u_z.

  This keeps the elevation of different-azimuth targets in the same RD cell apart. A plain pair-sum over all same-x pairs mixes them.
* **CRLB (single tone, unknown amplitude and phase).** var(u) = 1/(2·η·M·N·(2π)²·Σ(x_k − x̄)²) with η the per-sample SNR. Then σ_θ = σ_u/(cosθ·cosφ), because u_x = sinθ cosφ. For joint (u_x, u_z) the 2 × 2 Fisher matrix uses Σ x̃², Σ z̃² and Σ x̃ z̃, where x̃ and z̃ are the centred positions.
* **MVDR / Capon.** P = 1/(aᴴ R⁻¹ a). **MUSIC.** P = 1/‖E_nᴴ a‖² (Van Trees, *Optimum Array Processing*, 2002; Schmidt 1986). Pitfalls:
  * In FMCW radar the natural snapshot count per detection is **1** (one RD cell), or the chirps of one range bin before the Doppler FFT.
  * Targets in the same RD cell are **fully coherent**, and ground multipath is coherent by construction. Plain MUSIC/MVDR then fail: R has rank 1.
  * Forward–backward averaging decorrelates 2 sources. Spatial smoothing (Shan, Wax & Kailath 1985) handles more, at the cost of aperture.
  * Diagonal loading is needed when L < K.
  * Tests must cover the coherent and single-snapshot case, not only i.i.d. uncorrelated sources with L ≫ K.

## 5. TDM-MIMO motion compensation

TX in slot t fires t·Tc after slot 0, so a target with radial velocity v adds the phase 2π·(2v/λ)·t·Tc to that slot's channels. Compensate with exp(−j·2π·(2v̂/λ)·t·Tc).

* With v̂ = v − 2n·v_max (Doppler aliasing, v_max = λ/(4·n_tx·Tc)), the residual is 2π·(2·2n·v_max/λ)·t·Tc = 2π·n·t/n_tx.
* With 3 TX and n = 1, that is 120° on slot 1 and 240° on slot 2. The result is gross azimuth and elevation errors, not a small bias.
* TI's remedy (the mmWave SDK "extended max velocity" / Doppler disambiguation): test the n-hypotheses, using overlapping virtual elements or the peak height of the angle spectrum, and pick the best. A simulator must at least **flag** detections whose velocity may be aliased.

## 6. Calibration and mutual coupling

The real snapshot is x = C·Γ·a(θ, φ)·s + n:
* Γ is the diagonal per-channel complex gain (RF path length, PCB, LO distribution); in TI it is set through `compRangeBiasAndRxChanPhase`.
* C is the mutual coupling matrix (near-banded Toeplitz, with edge effects).

The UW AWR1843 data analysed in this repo shows −4.3…+2.3 dB and −11…+13° channel mismatch.

Calibration:
* A corner reflector at boresight (one angle) estimates Γ.
* C needs several angles (Friedlander & Weiss 1991) or a known array manifold.
* With Γ uncalibrated, the angle error is of order the phase error divided by the aperture: about 1–3°, plus raised sidelobes and ghosting.

## 7. What a correct implementation must reproduce (canonical tests)

1. **AWR1843-like, target (R = 10 m, θ = 15°, φ = 12°).** Requirements: elevation within 0.3° (noiseless); θ = atan2(x, y) within 0.05°; xyz within 3 cm.
2. **Azimuth-only array, target at (0, 50, 30) m.** The point cloud must either be flagged as "cone-ambiguous" (y = slant ground distance) or use a mounting/altitude prior. Silent ŷ = 58.3 m is not acceptable without a flag.
3. **Element pattern.** The AWR1843BOOST power at φ = 30° must be at least 10 dB below boresight (two-way). The IWR6843AOP must be within 3 dB at ±45° in both planes.
4. **|v| > v_max.** The angle estimate must be correct after disambiguation, or the detection must be flagged.
5. **Two targets in one RD cell at different azimuths.** Both must be reported (multi-peak azimuth), each with its own elevation.
6. **d = λ.** A target at 45° must give a grating-lobe warning (aliasing to −17°).
7. **MUSIC/MVDR with 2 coherent sources and a single snapshot.** These must separate 9° only with FB or spatial smoothing; the test must show the failure without them.
8. **Channel mismatch.** A calibration from a boresight corner reflector must restore the angle accuracy to the CRLB.
9. **RMSE vs CRLB.** Angle RMSE must follow σ_u/(cosθ·cosφ) at high SNR.

## 8. What breaks in 2-D / planar geometry (relevance for the 3-D migration)

* **Cone angle.** x stays correct, but y is overestimated by √(y² + z²) − y, and z is lost. The BEV, the tracker and the clustering all inherit the error.
* **No elevation pattern.** Elevated and overhead targets, ground clutter and multipath images all get boresight gain.
* **Two-ray multipath.** The ground image arrives at φ_i < 0. The elevation estimate of the direct+image mix is wrong unless both arrivals are synthesised with their own spatial signatures; the "mixed" path splits into a TX-direct/RX-image leg and a TX-image/RX-direct leg, each with a different virtual-element phase.
* **Radar mounting tilt.** This rotates û before the array projection. Element patterns are defined in the antenna frame, not the world frame.

## 9. Requirements for G3 (and the links to G1b/S8 materials)

1. Use an `AntennaPattern` object per TX/RX, with a gain table over (θ, φ) in the antenna frame, built from TI plots or analytic models. Apply √(G_tx·G_rx) per virtual channel and per scatterer in both engines, and add a golden vector for it.
2. Make the radar pose (height, tilt, yaw) part of the config. Transform world → antenna frame before computing (u_x, u_z) and before the pattern lookup.
3. Add device geometries for IWR6843AOP (with `antPhaseRot`) and IWR6843ISK/AWR1843BOOST, ordered by TDM slot.
4. DoA:
   * 2-D FFT over the (x, z) grid for planar arrays;
   * multi-peak azimuth with per-peak elevation, as in TI's method;
   * Python MVDR/MUSIC with FB and spatial smoothing, and a joint (θ, φ) grid.
5. Detect TDM velocity aliasing (hypothesis test) or flag it.
6. Model channel gain/phase and a coupling matrix as impairments, plus a calibration utility (B3).
7. Planar arrays without elevation: carry a "cone-ambiguous" flag in the point cloud. The UI must show this, or use a ground/altitude prior.
8. Polarisation. The TI boards are linearly polarised (vertical E for series-fed columns). The material Fresnel coefficients from S8 must use the matching polarisation (TE or TM, relative to the plane of incidence), which depends on target aspect and elevation. This is handled in 3-D only.

## References

* TI, AWR1843BOOST/IWR1843BOOST antenna radiation patterns (radar toolbox): https://dev.ti.com/tirex/content/radar_toolbox_2_30_00_12/hardware_docs/antenna_radiation_patterns/iwr1843boost.html
* TI TIDUEP1, IWR6843AOP EVM design guide: https://ti.com/document-viewer/lit/html/TIDUEP1A/iwr6843aop-antenna-on-package-evm-id-d7a1c560-4a49-4c58-8dc4-c297aa47ce9a.html
* TI E2E, AWR6843AOP antenna geometry / phase rotation: https://e2e.ti.com/support/sensors-group/sensors/f/sensors-forum/1047535/awr6843aopevm-antenna-geometry-definition-when-data-processing-chain-is-not-used
* TI SWRA554, "MIMO radar" application note (TDM, virtual array, motion compensation): https://www.ti.com/lit/an/swra554a/swra554a.pdf
* H. L. Van Trees, *Optimum Array Processing*, Wiley 2002 (MVDR, MUSIC, CRLB).
* R. O. Schmidt, "Multiple emitter location and signal parameter estimation", IEEE TAP 34(3), 1986.
* T.-J. Shan, M. Wax, T. Kailath, "On spatial smoothing for direction-of-arrival estimation of coherent signals", IEEE TASSP 33(4), 1985.
* B. Friedlander, A. J. Weiss, "Direction finding in the presence of mutual coupling", IEEE TAP 39(3), 1991.
* C. A. Balanis, *Antenna Theory*, 4th ed., Wiley 2016 (patch / series-fed arrays, array factor, grating lobes).
