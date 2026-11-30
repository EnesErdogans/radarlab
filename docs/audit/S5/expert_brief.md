# S5 expert brief: tracking and point cloud (3-D)

Auditor S5, 2026-11-30. Written from the literature before reading the RadarLab tracking code. It is also the requirements document for roadmap step G4 (3-D tracking) and for the extended-target parts of G1.

## 1. Frames and state

- **World frame:** ENU with the ground at z = 0. **Radar frame:** the radar sits at p_R = (0, 0, h_R) with mount rotation C_RW (yaw, tilt, roll) (S1 brief R1).
- Relative position: r = C_RW (p − p_R) = (x, y, z), with boresight along +y (project convention).
- **Spherical measurement:**
  - R = √(x²+y²+z²) is the **slant** range.
  - θ = atan2(x, y) is the azimuth.
  - φ = atan2(z, √(x²+y²)) is the elevation.
  - v_r = (x·ẋ + y·ẏ + z·ż)/R, positive when receding (Bar-Shalom, Li & Kirubarajan 2001 §10; Duan/Han/Li, *A nonlinear tracking algorithm with range-rate measurements based on unbiased measurement conversion*, https://arxiv.org/pdf/1412.5524, which gives ṙ = (xẋ+yẏ+zż)/√(x²+y²+z²)).
  - With radar ego-motion, use the relative velocity: v_r = r̂·(v − v_R).
- **State:** the 3-D CV state is s = [x, y, z, ẋ, ẏ, ż]ᵀ. A CA variant adds 3 acceleration components.
  - F = [[I₃, T·I₃], [0, I₃]].
  - Continuous white-noise acceleration: Q = q·[[T³/3·I, T²/2·I], [T²/2·I, T·I]].
  - Discrete piecewise-constant acceleration (DWNA) instead gives Q = σ_a²·[[T⁴/4, T³/2], [T³/2, T²]].
  - The two must not be mixed in py/ts parity. For a target like a drone, the vertical q should be separable from the horizontal q (q_h ≠ q_v).
- **Jacobian** H = ∂h/∂s (4×6). With ρ² = x²+y²:
  - ∂R/∂p = r̂ᵀ.
  - ∂θ/∂p = [y/ρ², −x/ρ², 0].
  - ∂φ/∂p = [−xz/(R²ρ), −yz/(R²ρ), ρ/R²].
  - ∂v_r/∂p = (v − v_r·r̂)ᵀ/R and ∂v_r/∂v = r̂ᵀ.
  - Singularities: at ρ → 0 (target overhead), θ is undefined. Overhead fly-over is a real case for drones, so use guards or a Cartesian/converted-measurement filter.
- **Angle innovations** are wrapped: θ to (−π, π]. **Doppler innovations** are wrapped to (−v_max, v_max] when the measured v_r is aliased, because the measured value is v_r mod 2v_max.

## 2. What breaks in 2-D (planar [x, y, ẋ, ẏ] with h = (R, θ, v_r))

| Effect | Formula | Example (numbers checked in /tmp/audit/S5) |
|---|---|---|
| Slant range taken as ground range | ρ_err = R − ρ = R(1 − cos φ) | drone at 14 m above a radar, ground 15 m: R = 20.5 m, error +5.5 m (S1-F1) |
| Vertical velocity leaks into horizontal radial speed | v_r = v_h·cos φ·cos(Δψ) + v_z·sin φ | pure climb v_z = 3 m/s at φ = 43°: phantom receding speed 2.05 m/s; the 2-D track drifts away from the radar |
| A climb is self-consistent in 2-D | both the slant R and v_r grow together | the NIS stays small and **nothing flags** the model mismatch, so innovation tests cannot detect it |
| Fly-over | ρ → 0 while R ≥ h | a 2-D track can never pass through R < Δz; it "bounces" at R_min = Δz |
| Spatial gating and merging in x–y | targets at different heights (drone above a car, bird above a pedestrian) | in projection they are within metres and merge or associate wrongly |

## 3. Measurement noise (it must follow the sensor, not be a constant)

- **Range:** σ_R ≈ ΔR/(k·√(2·SNR)), with k ≈ 1–2 depending on the window and interpolation (Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., §7.4).
- **Doppler:** the same form with Δv.
- **Angle:** σ_θ ≈ θ_3dB/(1.6·√(2·SNR)) (monopulse/FFT CRLB form). Elevation uses the elevation aperture.
- **Extended targets:** add the scatterer spread (Σ_extent). For a car, length 4.5 m gives a uniform-spread σ ≈ L/√12 ≈ 1.3 m along the body axis.
- A constant σ (independent of SNR and resolution) gives NEES far from the state dimension. It is a legitimate engineering choice, but it must be documented. The consistency test is the NEES/NIS χ² band (Bar-Shalom 2001 §5.4).
- **Converted-measurement bias.** When tracking in Cartesian coordinates from (R, θ, φ), the multiplicative bias is λ = e^{−σ²/2} per angle (arXiv 1412.5524 §2). It matters when R·σ_θ²/σ_R ≳ 0.4 (Lerro & Bar-Shalom, IEEE TAES 1993). With a 4-element ULA (θ_3dB ≈ 28°), σ_θ is several degrees and the bias is not negligible at 50 m.

## 4. Data association, gating and track management

- **Gate:** d² = νᵀS⁻¹ν ≤ γ, with γ = χ²_{n_z}(P_G). For n_z = 4 (R, θ, φ, v_r) at P_G = 0.99, γ = 13.28. At P_G = 0.999 it is 18.47. A position-only gate uses n_z = 2 or 3.
- **GNN cost:** d² + ln|S| (the likelihood form) with Hungarian assignment. Ref: Blackman & Popoli, *Design and Analysis of Modern Tracking Systems*, 1999, ch. 6.
- **Initiation:**
  - M-of-N logic (2/3 or 3/5); or, better, the two-point initiation.
  - The single-point initiation from (R, θ, φ, v_r) knows only the radial velocity. The tangential velocity covariance must be ≥ (v_max,target)²/3.
  - When v_r is aliased, the initiating v_r is ambiguous by k·2v_max. A track must not be spawned with an aliased velocity unless the ambiguity is resolved (multi-PRF, or the range-rate from successive positions).
- **Deletion:** after K consecutive misses, or better from the existence probability / covariance size.
  - With per-frame P_D, the expected number of frames until K consecutive misses is (1 − m^K)/(P_D·m^K), where m = 1 − P_D.
  - P_D = 0.7, K = 3 gives about 51 frames. Fading targets (blade flash, Swerling 1) need K or IPDA tuned accordingly.
- **Doppler aliasing:** automotive presets have v_max of 12–15 m/s (44–55 km/h). Highway closing speeds exceed this routinely, so a tracker must handle ambiguous v_r. Options: wrap the innovation, do not use v_r for initiation until it is unwrapped, or use range-rate disambiguation (Chinese-remainder / multi-PRF, or a staggered TDM).

## 5. Extended targets and point clouds

At automotive resolution (ΔR = 4–40 cm, angle resolution 2–15°), a car gives 5–50 detections and a pedestrian gives several (torso plus limbs with micro-Doppler). Standard approaches:

- **Cluster then track.** Run DBSCAN in (x, y, z, v_r) with ε of about 1–2 m and a Doppler gate (TI mmWave People Counting / group tracker, the TI "gtrack" library). Each cluster gives one centroid measurement with an inflated covariance. Clustering must be 3-D: a drone above a car must not merge.
- **Extended-object tracking:** random-matrix (Koch 2008; Feldmann et al. 2011), the Gaussian-process / star-convex extent, and the "box" model with a PMBM / GGIW filter. Ref: Granström, Baum & Reuter, "Extended Object Tracking: Introduction, Overview and Applications", J. Adv. Inf. Fusion 2017 (https://arxiv.org/abs/1604.00970). MathWorks EOT overview: https://www.mathworks.com/help/fusion/ug/extended-object-tracking.html.
- **Pitfalls:**
  - **One track per scatterer.** Car bumpers and corners, pedestrian limbs.
  - **Merging nearby real targets.** Two pedestrians side by side.
  - **Centroid bias.** The visible face of a car is nearer than its centre (by up to L/2). The power-weighted centroid follows the strongest scatterer, not the geometric centre.
  - **Micro-Doppler points** pull the velocity estimate.
  - **Spawn suppression radii** larger than the target separation.
- **Cross-range resolution** limits whether two targets can be resolved: Δx ≈ R·θ_res. For the automotive 2×4 ULA (θ_res ≈ 14.3°) at 11 m this is about 2.7 m. Two pedestrians 3 m apart are therefore just resolvable in angle, and the tracker must not undo this.

## 6. What a correct 3-D implementation must reproduce (acceptance tests)

| # | Scenario | Pass criterion |
|---|---|---|
| T1 | Drone at 30 m altitude, radar h_R = 1 m, flying at the radar at 5 m/s, AWR1843-type 2-D array | ρ error < 1 %, z error < 0.5 m, \|v_h\| error < 0.2 m/s after 2 s |
| T2 | Pure climb, v_z = 3 m/s, at ρ = 15 m | estimated v_h < 0.3 m/s and v_z = 3 ± 0.3 m/s; never a phantom receding speed v_z·sinφ |
| T3 | Fly-over: the drone passes directly over the radar | the track is continuous (no ID switch), with no NaN at ρ = 0 |
| T4 | Car at \|v\| = 1.3·v_max | exactly one confirmed track with the true (unaliased) velocity within 1 m/s, or an explicit "ambiguous" flag; never a ghost track with velocity v − 2v_max |
| T5 | One car, one pedestrian | exactly one confirmed ID each for the whole run (python **and** web) |
| T6 | Two pedestrians at 3 m spacing, 11 m range (resolvable) | two tracks |
| T7 | Drone hovering 10 m above a car at the same x, y | two tracks (3-D clustering) |
| T8 | NEES consistency: simulated targets with matched noise | the mean NEES lies in the 95 % χ² band for the state dimension (6 for 3-D CV) |
| T9 | py/ts parity | the same point cloud in gives the same tracks (state 1e-6) for the **UI** tracker, not only for a reference port |

## 7. Requirements for G4 (3-D tracking) and G1/G1b

1. **State.** Use a 3-D CV EKF (or UKF) with h = (R, θ, φ, v_r) after the radar-pose transform. Separate horizontal and vertical process noise. An optional IMM (CV + CA, or CV + CT) for drones and cars.
2. **Arrays without elevation (azimuth-only ULA).** Measure h = (R, u_x, v_r), where u_x = sinθ·cosφ is the cone angle. Use a z prior (ground-target class: z = known height; air class: altitude prior with a large σ) or an altitude pseudo-measurement. Never project the slant R onto the ground.
3. **Noise model.** R_meas comes from SNR and resolution (§3), plus the extent covariance for clustered measurements.
4. **Doppler ambiguity.** Wrap the innovation (both engines). Do not initiate with an ambiguous v_r: initiate with a large radial-velocity covariance or a two-point range-rate, and resolve k by hypotheses.
5. **Extended targets.** Use one clustering routine shared by py and ts, in 3-D + Doppler, with a documented ε. The cluster covariance is reported. The centroid is corrected towards the body centre when a class/extent is known (G1 car box).
6. **Material/RCS link (G1b).** With aspect-dependent RCS, the dominant scatterer, and so the centroid, jumps with aspect (a car bumper versus its side). The tracker noise model must include this. A test should turn a car through 90° and require the track to stay continuous and the centroid bias to stay < L/2.
7. **Track management.** Use M/N initiation with an existence probability (IPDA) or a K-miss rule tuned to P_D. Document the expected track lifetime at the P_D the simulator produces for drones (blade flash, Swerling).
8. **Tests.** T1–T9 in pytest and vitest, plus golden v3 tracker vectors for the **UI** tracker.

## References
- Y. Bar-Shalom, X. R. Li, T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley 2001 (§5.4 NEES/NIS, §6.3 CV models, §10 coordinate conversion).
- S. Blackman, R. Popoli, *Design and Analysis of Modern Tracking Systems*, Artech House 1999 (gating, GNN, M/N).
- D. Lerro, Y. Bar-Shalom, "Tracking with debiased consistent converted measurements versus EKF", IEEE TAES 29(3), 1993.
- Z. Duan et al., "A nonlinear tracking algorithm with range-rate measurements based on unbiased measurement conversion", https://arxiv.org/pdf/1412.5524.
- K. Granström, M. Baum, S. Reuter, "Extended Object Tracking: Introduction, Overview and Applications", https://arxiv.org/abs/1604.00970.
- MathWorks, "Extended Object Tracking", https://www.mathworks.com/help/fusion/ug/extended-object-tracking.html; "Extended Kalman Filters", https://www.mathworks.com/help/fusion/ug/extended-kalman-filters.html.
- TI, mmWave "People Counting / gtrack" group tracker (3-D clustering + EKF with (R, θ, φ, ṙ)), TI Resource Explorer, mmwave_industrial_toolbox.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill 2014 (§7.4 measurement precision).
