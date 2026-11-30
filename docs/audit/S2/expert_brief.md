# S2 expert brief: micro-Doppler (drone, bird, pedestrian, cyclist, STFT)

Auditor S2, audit round 2 (2026-11-30). This brief was written from the literature before the RadarLab code was opened. It also serves as the requirement spec for the micro-Doppler parts of Phase G (G1 3-D targets, G1b materials).

Notation: radar at the origin of the world ENU frame (x right, y boresight, z up; brief convention). For a scatterer at world position p(t), the LOS unit vector is l = p/|p| and the radial velocity is v_r = l·ṗ (positive = receding). The micro-Doppler frequency is f_D = −2 v_r/λ. The slow-time sample rate is the per-TX chirp rate PRF = 1/T_e (T_e = n_TX·T_c), and the unambiguous band is |f_D| < PRF/2, i.e. |v_r| < v_max = λ/(4 T_e).

## 1. General 3-D rule (applies to every target)

A micro-motion only produces Doppler through its projection on the LOS:

  v_r,i(t) = l_i(t) · (v_body + ω_body × r_i + ṙ_i,local)    (1)

where r_i is the scatterer's offset from the body origin, already rotated into the world frame by the body attitude R(ψ,θ,φ). Every micro-Doppler model is a special case of (1). Three consequences matter for the audit:

1. **Vertical motion is invisible in a planar (z = 0) world.** If radar and target are at the same height, l has no z component, so any purely vertical motion (wing flap, leg lift, wheel top/bottom, a rotor disc seen edge-on) gives v_r = 0 to first order. A real radar is mounted 0.5–2 m high and a drone flies 10–100 m up. So l_z ≠ 0, and vertical motion contributes l_z·ż. A 2-D simulator removes this whole class of signatures.
2. **The projection depends on the aspect of the moving part's plane relative to the LOS, not on the azimuth alone.** For rotation in a plane with unit normal n, the Doppler scale is |l × n| = cos β, where β is the angle between the LOS and the rotation plane (Chen 2006; Martin & Mulgrew 1990).
3. **The LOS changes across an extended body.** For R ≫ size, a single l per target is acceptable, which is the far-field approximation. Below about 2D²/λ it is not: a 0.5 m drone at 24 GHz has 2D²/λ ≈ 40 m.

## 2. Rotor blades (drone, helicopter)

### 2.1 Geometry
- Hub position: h = p_body + R_body·a_k, where a_k is the arm vector of rotor k in the body frame (quad X-frame: |a| ≈ 0.12–0.25 m, at ±45°/±135°).
- Rotor axis: n = R_body·e_z,body. **The disc tilts with the body.** In forward flight a multirotor pitches nose-down by θ_p ≈ atan(D/W). This is typically 5–15° at 5 m/s and 20–35° at 15–20 m/s, and it is the only way the drone gets forward thrust.
- Blade k at rotation angle ψ_k(t) = 2π f_rot t + φ_0 + 2πk/N_b, with direction u_k(t) = cos ψ_k·e_1 + sin ψ_k·e_2, where (e_1, e_2) span the disc. The spin direction (CW/CCW) alternates between rotors.
- A blade point at radius r ∈ [L_0, L] (L_0 = root cut-out, typically 0.1–0.2 L) has range R ≈ R_h + r·(u_k·l_h).

### 2.2 Signal (line-blade / "sinc" model; Chen 2006 eq. (3.x); Martin & Mulgrew 1990)

  s(t) = Σ_k ∫_{L0}^{L} ρ exp(−j4π(R_h + r·u_k·l)/λ) dr
       = Σ_k ρ (L−L_0) exp(−j4πR_h/λ) exp(−j2π(L+L_0)(u_k·l)/λ) · sinc[2π(L−L_0)(u_k·l)/λ]    (2)

with sinc(x) = sin x / x, and u_k·l = cos β · cos(ψ_k − α), where β is the elevation of the LOS above the disc plane and α is the LOS azimuth inside the disc.
- Tip Doppler: f_tip = (2/λ)·2π f_rot·L·cos β. For a DJI Phantom (L = 0.13 m, f_rot ≈ 100 Hz), f_tip ≈ 13 kHz at 24 GHz and ≈ 50 kHz at 94 GHz (Rahman & Robertson 2018).
- **β = 90°** (radar on the rotor axis, e.g. looking straight up at a hovering drone): u_k·l = 0, so there is no rotor micro-Doppler, only a constant DC term. **β = 0** (disc edge-on, the usual ground-radar view of a hovering drone at low elevation): the spread is maximal.
- **Blade flash:** the sinc peaks when u_k·l = 0, i.e. the blade is perpendicular to the in-plane LOS projection. The tip velocity then lies along the LOS, and the flash is a vertical streak from 0 to ±f_tip.
  - Flash duration: Δt ≈ λ/(2π f_rot (L−L_0) cos β). This is about 150 µs for the Phantom at 24 GHz.
  - Flash rate: N_b·f_rot for even N_b, 2·N_b·f_rot for odd N_b (each blade flashes on the advancing and on the receding side; opposite blades coincide only when N_b is even).
  - Flash sign: for even N_b each flash spans both ±; for odd N_b the flashes alternate + and −.
  - The flash amplitude grows with (L−L_0)·cos β, and the flash duration shrinks as 1/cos β.

### 2.3 HERM lines vs flash regime
- **The complex return is periodic with 1/(N_b f_rot) for any N_b,** because a rotation by 2π/N_b maps the blade set onto itself. So the long-window spectrum consists of lines at f_body + m·N_b·f_rot. This is the chopping frequency. The **HERM line spacing is N_b·f_rot, not the flash rate** (2N_b f_rot for odd N_b) (Markow & Balleri 2020; Ritchie et al. 2015). With rotors at different speeds (a manoeuvring quad), each rotor makes its own line comb.
- **Regimes.** The flash regime needs a window T_w < 1/(N_b f_rot) and a PRF ≥ 2 f_tip (Markow & Balleri say ≥ 4 f_tip to see clean flashes). The HERM regime needs T_w ≥ several rotor periods; a PRF ≥ 2 N_b f_rot is enough to see some lines, and the tip band aliases.
- **Aliasing.** With PRF < 2 f_tip, the tip band wraps around the Doppler axis. In Rahman & Robertson's measurement, chirp periods of 80–235 µs are far above the ≈ 10–38 µs needed, so the blades alias. The simulator must reproduce this wrap. In particular it must not silently low-pass the blade return.
- **Sampling at the chirp instants matters.** A TDM radar samples one TX every T_c, so the slow time for a given virtual channel has rate 1/T_e. The blade phase must be evaluated at the true chirp time (and should vary within a chirp: f_tip·T_c may be ≫ 1/(2π), so intra-chirp motion smears the range FFT).

### 2.4 Material (G1b)
- The blade echo is dominated by the specular flash of the leading/trailing edge and the flat face. For a flat face of area A at normal incidence σ ≈ 4πA²/λ² × |Γ|².
- **Carbon fibre** (σ_c ≈ 10³–10⁴ S/m along the fibres) is effectively a conductor at K/W band: |Γ| ≈ 1.
- **Plastic** (ABS/PC/nylon: εr ≈ 2.5–3.2, tan δ ≈ 0.005–0.02 at 24–77 GHz) gives a half-space |Γ|² ≈ 0.05–0.08 (−11 to −13 dB). A thin slab adds a thickness resonance: |Γ_slab| → 0 when d ≈ m·λ/(2√εr), which is ≈ 3.5 mm at 24 GHz. So plastic blades are ≈ 10–20 dB weaker than carbon blades, and their weakness depends on frequency and thickness.
- Blade return is 20–40 dB below the body (Rahman & Robertson 2018), and the Phantom micro-Doppler was about 30 dB below the bulk.
- The blade-to-body ratio must therefore be a model parameter that depends on material, frequency and aspect. It must not be a fixed RCS.

### 2.5 Must reproduce (numbers)
| Check | Expected |
|---|---|
| Phantom-like (L = 0.13 m, f_rot = 100 Hz, 24 GHz, β = 0) | max |f_D| = 13.07 kHz, v_tip = 81.7 m/s |
| Same at β = 60° / 90° | half (6.53 kHz) / zero |
| Flash rate N_b = 2, 3, 4 | 200, 600, 400 Hz at f_rot = 100 Hz |
| HERM line spacing N_b = 2, 3 (long window, PRF ≥ 2 N_b f_rot) | 200 Hz, 300 Hz |
| Flash 3 dB width at 24 GHz, Phantom | ≈ 0.6·λ/(2π f_rot L cosβ) ≈ 90–150 µs |
| PRF below 2 f_tip | tip line wraps (aliased), visible sawtooth |
| Drone at 30 m altitude, ground radar at 1 m height, 30 m ground range | β = asin(29/42.4) ≈ 43° → spread ×0.73 vs 2-D |
| Forward flight 10 m/s toward radar, pitch 15° nose-down, radar below | β changes by up to ±15° depending on geometry; front and rear rotors at different f_rot |

## 3. Bird (flapping wings)

Chen's model (Chen 2011, ch. 5; Chen 2006) has a two-segment wing per side:
- Upper arm L_1, flapping angle ψ_1(t) = A_1 cos(2π f_f t) + ψ_10.
- Forearm L_2 with additional flap ψ_2(t) = A_2 cos(2π f_f t + φ_2), plus a twist/sweep (lead-lag) angle ζ(t). The wingtip traces an ellipse or figure-eight, not a line.
- **The flapping plane is the body's y–z plane** (perpendicular to the flight direction x_b, wings along ±y_b, flapping about x_b). So for a bird flying along the LOS (head-on), the flap motion (along z_b and y_b) is perpendicular to the LOS. Its first-order Doppler is then zero; only the sweep (x_b) component and the elevation term l_z·ż contribute.
- For a side-on view at zero elevation, the LOS lies along the span, and the radial wingtip velocity = −L ψ̇ sin ψ (folded, double-frequency signature).
- **For a radar seeing the bird at elevation ε, a term L ψ̇ cos ψ·sin ε is added. It is first-order and dominates for ε ≳ 10°.** This term does not exist in a 2-D model.
- Wingbeat frequency f_f ≈ 4–6 Hz for 0.3–2 kg raptors (Rahman & Robertson 2018); scaling f_f ∝ m^(−1/6)…m^(−1/3) (Pennycuick). Pigeon ≈ 6–8 Hz, small passerines 10–20 Hz. The wingbeat Doppler spread is 2–12 m/s (Rahman & Robertson 2018, Table).
- **Gliding:** ψ̇ = 0, so there is only the body line. Birds alternate flap and glide; the model needs a duty cycle or flap/glide states.
- Wing/body RCS: wing micro-Doppler is 0–10 dB below the body (vs 20–40 dB for drone blades). This is a key classification feature and must emerge from the model.

## 4. Pedestrian (Boulic 1990, implemented by Chen 2011 ch. 4 / Chen's MATLAB `ped`)

- **Inputs:** body height H, thigh/leg length H_T (Boulic normalises by thigh height, ≈ 0.245·H·… ; Chen uses H_T = height of the hip joint), and walking speed V.
- **Relative velocity** RV = V/H_T. The model is valid for RV ≤ 2.3 (walking).
- **Cycle duration** T_c = 1.346/√RV. Relative stride length = 1.346·√RV. Duty factor ≈ 0.6–0.65 (double support).
- **Trajectories (Boulic, functions of RV):**
  - vertical translation of the torso with amplitude 0.015·RV (fraction of H_T) at twice the gait frequency;
  - lateral translation 0.032·RV (at the gait frequency);
  - forward translation oscillation (RV-dependent amplitude);
  - pelvis rotation/list/tilt;
  - hip flexion, knee flexion, ankle, shoulder and elbow flexion: periodic curves with RV-dependent amplitudes. For example, the shoulder swing amplitude grows from ≈ 7° to ≈ 25° over RV 0.5–2.
- **All segments move in 3-D.** The legs swing in the sagittal plane (forward/vertical); the vertical components (foot lift ≈ 0.1–0.15 m, torso bob ≈ 2–5 cm) are only visible with l_z ≠ 0. The lateral components are only visible when the heading is not radial.
- **Signature numbers** (V = 1.4 m/s, radial heading):
  - torso ≈ V;
  - feet peak ≈ 2.5–3·V (≈ 4 m/s) and 0 in stance;
  - arms ≈ ±1.5 V around the torso (hands up to ≈ 2–2.5 m/s);
  - cycle ≈ 1.0–1.1 s;
  - the envelope is periodic, with foot "loops" twice per cycle (one per leg).
- **Slow walk** (V = 0.3 m/s, H_T = 0.9): RV = 0.33, T_c ≈ 2.3 s, and the swing amplitudes shrink with RV. A model with speed-independent joint amplitudes over-predicts the limb extent at low speed.
- **Heading:** at aspect angle α between the walking direction and the LOS, the torso Doppler scales as cos α. The leg/arm swing (sagittal) also scales ≈ cos α. At α = 90° the residual micro-Doppler comes from the lateral sway and the l_z vertical terms, and the spread drops by ≈ 10–20 dB. A purely planar model gives zero spread at α = 90°.
- Body-part RCS (Chen; Van Dorp & Groen 2003): torso ≈ −2…0 dBsm, arm ≈ −15 dB, leg ≈ −10 dB, head ≈ −15 dB, at K-band. Skin is lossy and high-permittivity (εr ≈ 15–j15 at 24 GHz, ≈ 7–j10 at 77 GHz; Gabriel 1996), |Γ|² ≈ 0.4–0.5.

## 5. Cyclist
- Bicycle and rider move at V.
- **Wheels:** a rim point at angle χ has velocity V·(1 + cos χ) forward and −V sin χ vertical (top 2V, contact point 0). For a radial heading with a horizontal LOS, rim and spoke points give Doppler from 0 to 2V; a line spectrum appears from discrete spokes (32–36 per wheel, which smear at practical PRF).
- **Pedals/cranks:** crank length ≈ 0.17 m at cadence f_c ≈ 1–1.5 Hz (60–90 rpm), set by V via the gear ratio (V = 2π r_w f_c·G, G ≈ 2–4).
- **Legs:** they follow the pedals (a two-link knee IK). The legs move mostly vertically, so with l_z = 0 they contribute almost nothing; with radar height their vertical motion appears.
- **Crossing (α = 90°):** the wheel rotation plane is perpendicular to the LOS, so there is essentially no Doppler from the wheels.
- Published reference: Stolz et al. 2018 (77 GHz cyclist signatures, wheel and leg components); Belgiovane & Chen 2017.

## 6. STFT and display
- The slow-time signal y[m] = Σ over the target's range bins (one bin can miss limbs; feet span ±0.5 m). Track the range bin as the target moves, or sum over a range gate.
- The spectrogram is S(t,f) = |Σ_m y[m] w[m−n] e^{−j2πfm/PRF}|².
  - Doppler resolution ≈ 1/T_w (Hann: 2/T_w main-lobe width).
  - Time resolution is T_w; the trade-off is the flash vs HERM regime above.
  - Typical choices: pedestrian T_w ≈ 0.1–0.25 s, drone flash ≤ 1/(N_b f_rot) ≈ 2–5 ms, HERM 30–500 ms.
- **Axis:** convert f → v = −λf/2 (the sign must follow the receding-positive convention); state the reference λ. Use fftshift so that 0 is at the centre.
- **Frame stitching:** frames are separated by idle time T_f − M·T_e.
  - Concatenating chirps from consecutive frames as if contiguous gives a wrong time axis (it compresses time by M·T_e/T_f).
  - It also puts phase jumps at every boundary (spectral splatter) and scales every periodic feature (gait cadence, wingbeat, HERM spacing in frequency stays right only within a frame).
  - Correct options: (a) STFT inside each frame only; (b) place the samples on the true time grid and pad the gaps with zeros, or use a non-uniform/Lomb or masked STFT; (c) a continuous-chirp mode (frame period = M·T_e).
- **dB scaling:** normalise to the max (or to the noise floor) with a fixed dynamic range (e.g. 40–60 dB). Blade returns sit 20–40 dB below the body, so a 30 dB display range hides them. The colour limits must not be renormalised per column, or the relative strength is lost.
- MTI/DC removal changes the body line. Whether it is on must be stated in the plot.

## 7. Assumptions that break in 2-D (planar z = 0, azimuth only)
1. The rotor disc is always horizontal and the LOS horizontal, so β = 0 always. A 2-D model therefore over-predicts the drone spread for elevated drones (cos β), never shows the β → 90° collapse, and cannot model body tilt in forward flight.
2. Bird flap is vertical: in 2-D it is either invisible or only second order, while in 3-D the elevation term dominates.
3. Pedestrian foot lift, torso bob and the cyclist wheel/leg vertical motion are lost. A crossing pedestrian or cyclist shows zero micro-Doppler.
4. A single l for the whole target ignores LOS curvature at short range (near field) and multipath (ground bounce adds a mirrored micro-Doppler path via −z; see S6).
5. Material: a fixed RCS per scatterer cannot make carbon blades flash 10–20 dB brighter than plastic ones, and it cannot make the bird wing/body ratio differ from the drone blade/body ratio.

## 8. Requirements for the 3-D redesign (Phase G1/G1b, micro-Doppler)
- R1: Every micro-motion is computed as a body-frame scatterer set, rotated by the 6-DoF attitude and projected on the per-scatterer LOS using eq. (1), using the true chirp time per TX.
- R2: Drone: per-rotor hub position, axis n = R_body e_z, spin direction, f_rot per rotor (hover vs forward-flight differential), blade root L_0, sinc weight using u_k·l (eq. 2), pitch/roll from flight dynamics (θ_p = atan(k·V²/g) or user-set), material per blade.
- R3: Bird: two-segment Chen wing in the body y–z plane, with sweep; flap/glide states; f_f scales with mass.
- R4: Pedestrian: full Boulic (RV-dependent amplitudes, T_c = 1.346/√RV) for any heading, any radar height.
- R5: Cyclist: wheel rim and spokes as rotating line scatterers (0–2V), cranks at the cadence given by the gear ratio, leg IK.
- R6: Spectrogram: true time axis, gap handling, range-gate summing and bin tracking, velocity axis with sign, fixed dB range, warnings for PRF < 2 f_tip and for a window longer than the flash.
- R7 tests (each with a numerical expected value):
  - drone β sweep 0/30/60/90° → spread ∝ cos β (±1 bin);
  - flash rate even/odd N_b; HERM spacing N_b f_rot;
  - aliasing wrap at PRF < 2 f_tip;
  - bird side-on vs head-on vs elevated: spread ratios from the analytic formula;
  - pedestrian: T_c and foot peak vs Boulic at RV = 0.5, 1.5; crossing pedestrian non-zero spread only with radar height;
  - cyclist: rim max = 2V radial, zero at crossing;
  - spectrogram time axis equals wall-clock time across frames.

## References
- V. C. Chen, F. Li, S.-S. Ho, H. Wechsler, "Micro-Doppler effect in radar: phenomenon, model, and simulation study," IEEE TAES 42(1), 2006. doi:10.1109/TAES.2006.1603402
- V. C. Chen, *The Micro-Doppler Effect in Radar*, Artech House, 2011 (2nd ed. 2019): ch. 4 (human, Boulic), ch. 5 (birds), rotor chapter.
- J. Martin, B. Mulgrew, "Analysis of the theoretical radar return signal from aircraft propeller blades," IEEE Int. Radar Conf. 1990.
- R. Boulic, N. Magnenat-Thalmann, D. Thalmann, "A global human walking model with real-time kinematic personification," The Visual Computer 6(6), 1990.
- S. Rahman, D. A. Robertson, "Radar micro-Doppler signatures of drones and birds at K-band and W-band," Scientific Reports 8:17396, 2018. https://www.nature.com/articles/s41598-018-35880-9 (24 GHz CRF 4.25 kHz → aliasing; Phantom 13 cm blades, ≈100 Hz, 13 kHz at 24 GHz; blades 20–40 dB below body; birds 4–6 Hz, 2–12 m/s spread)
- J. Markow, A. Balleri, "An investigation of rotary drone HERM line spectrum under manoeuvering conditions," Sensors 20(20):5940, 2020. https://www.mdpi.com/1424-8220/20/20/5940 (chopping f_C = N_b·Ω; flash needs PRF ≥ 4 f_D,max; HERM needs PRF ≥ 2Ω)
- G. Björklund, "Signatures of small drones using MIMO radar," FOI / Radar conf. 2017–2019 (HERM and flash measurements).
- P. Molchanov et al., "Classification of small UAVs and birds by micro-Doppler signatures," Int. J. Microwave Wireless Tech. 6(3–4), 2014.
- M. Ritchie, F. Fioranelli, H. Griffiths, B. Torvik, "Micro-drone RCS analysis," IEEE Radar Conf. 2015.
- Modelling micro-Doppler of drone propellers in ISAC, arXiv:2401.14287 (restates the Chen sinc model with β).
- M. Stolz et al., "Multi-target reflection point model of cyclists for automotive radar," EuRAD 2017; D. Belgiovane, C.-C. Chen, "Micro-Doppler characteristics of pedestrians and bicycles for automotive radar sensors at 77 GHz," EuCAP 2017.
- S. Gabriel et al., "The dielectric properties of biological tissues III," Phys. Med. Biol. 41, 1996.
- P. van Dorp, F. Groen, "Human walking estimation with radar," IEE Proc. RSN 150(5), 2003.
- MathWorks, "Introduction to micro-Doppler effects": https://www.mathworks.com/help/radar/ug/introduction-to-micro-doppler-effects.html
