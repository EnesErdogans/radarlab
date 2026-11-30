# S7 expert brief: web parity and visualisation of an FMCW MIMO radar simulator

Auditor S7. Written before the RadarLab UI code was read. This brief says what each panel of a radar teaching/analysis UI claims to show, what the physics behind it is in full 3-D, how such panels are drawn by convention, and what a correct UI must reproduce. It also serves as the UI requirement list for Phase G5 (3-D scene view).

## 1. Frames and the quantities a radar actually measures (3-D)

World frame ENU, radar at height h, boresight along +y, azimuth θ measured from +y towards +x, elevation φ measured from the horizontal plane. A scatterer at radar-relative position **p** = (x, y, z) (z relative to the radar phase centre) with velocity **v** gives

- slant range R = |**p**| = √(x² + y² + z²)  (this is what the beat frequency measures: f_b = S·2R/c);
- ground (horizontal) range ρ = √(x² + y²) = R·cos φ;
- radial velocity v_r = **p**·**v** / R (includes v_z·z/R);
- azimuth θ = atan2(x, y), elevation φ = asin(z / R);
- direction cosines u_x = x/R = sin θ cos φ, u_z = z/R = sin φ, u_y = cos θ cos φ.

A horizontal linear array (elements along x) measures only the spatial frequency u_x = sin θ cos φ (the *cone angle*). It cannot tell θ from φ. A UI that converts (R, u_x) into a plan position with φ = 0 places the point at

x̂ = R·u_x = x (correct), ŷ = R·√(1 − u_x²) = √(y² + z²) (too far by √(y²+z²) − y).

Example: target at (0, 20, 30) m → R = 36.06 m, ŷ = 36.06 m, so the detection is drawn 16 m behind the true ground position. At (0, 100, 30): 4.4 m. The error is ≈ z²/(2y) for z ≪ y.

## 2. What each panel shows, and the convention

| Panel | Physical quantity | Conventional axes / units | Pitfalls |
|---|---|---|---|
| Chirp / IF | f(t) of TX and RX ramps; beat signal of one channel/chirp | t [µs], f − f_start [MHz]; IF amplitude vs fast time | Delay τ = 2R/c is tiny compared with T_c, so drawings must say they exaggerate it. f_b = S·τ + f_D, where f_D = −2v_r/λ (physical) or +2v_r/λ depending on the mixing convention. The sign must match the brief. |
| Range profile | |X(r)|² vs **slant** range, r·ΔR, ΔR = c/(2B_eff) | m, dB | R_max = f_s·c/(2S) for complex IF and half of that for real IF. The dB reference must be stated (dBFS, re noise, or arbitrary). |
| Range–Doppler | P[r, d] = Σ_k |X_k[r, d]|², slant range × radial velocity | v [m/s] (d − M/2)·Δv, R [m] | The radial velocity is projected onto the LOS, so an elevated target has v_r ≠ v_y. Bin-centre alignment: the extent is ±½ bin. Aliasing wraps at ±v_max. |
| Range–angle | Beamformer output vs (R, u_x). A Cartesian fan plot uses x = R·u_x, y = R·√(1−u_x²) | Plan view in metres, polar grid | This is a **cone-angle / slant-range** image, not a ground map. Ground truth must be projected the same way, (x, √(y²+z²)), or the map must be labelled as slant. |
| Bird's-eye view / point cloud | Detections and tracks in the ground plane | x (cross-range), y (down-range) [m]; rings = ground range | With azimuth-only arrays the z of every point is unknown. A correct BEV either (a) uses measured elevation, or (b) states that it assumes z = 0 and marks the uncertainty, e.g. by drawing each point as an arc of possible ground positions for |φ| ≤ φ_max. Truth and detections must be drawn in the same convention. |
| Micro-Doppler spectrogram | STFT of the slow-time signal at one range bin (beamformed) | time [s], v [m/s] or f_D [Hz]; the window length in ms and the velocity resolution should be shown | Time must be real time. Concatenated frames with gaps misrepresent periodicities (Chen 2019, ch. 2). Velocity resolution = λ/(2·T_win). Blade tips reach v_tip = ωL, and the radial maximum is ωL·cos(β), with β the angle between the LOS and the rotor plane. Blade "flashes" are broadband vertical lines. |
| CFAR cut | P(r) at one Doppler bin and the threshold α·Ẑ | m, dB | The threshold must be shown in the same units as P (the same sum over K). |
| Budget | ΔR, R_max, Δv, v_max, Δθ, FOV, data rate | | Δθ ≈ 1/(L·d) rad (Rayleigh, unwindowed), where L is the number of elements of the **azimuth** ULA, not K. A Hann taper widens the −3 dB beam by ≈ 1.6×. With an elevated TX (AWR1843) the azimuth aperture is 8 of the 12 virtual elements. |

## 3. Colour and dB conventions

- Use perceptually uniform colormaps (viridis, inferno, cividis). Avoid jet/rainbow, which creates false boundaries (Crameri, Shephard & Heron 2020; Borland & Taylor 2007).
- A colorbar must show its absolute values or say what they are relative to: "dB re max", "dBFS" or "SNR dB". If every panel auto-scales per frame, frames cannot be compared and weak targets seem to "breathe". Good practice is a lock / fixed-range option and a clamp at the noise floor (TI mmWave Demo Visualizer offers both).
- An empty buffer (no data yet) must not be mapped onto the colour scale (e.g. −300 dB placeholders). Show "no data" instead.
- Different panels apply different coherent gains (range FFT only; range + Doppler with ΣK). The same target therefore has different dB values in each panel. The UI should say so, or normalise to SNR.

## 4. Teaching texts (Learn mode): canonical statements

1. Beat signal under the brief rev. 1 convention: x = A·exp(j[2π(f_c τ + S τ t_f − ½ S τ²) − 2π(p_x·u_x + p_z·u_z)]), where u_x = sin θ cos φ. The spatial term is **negative** and involves the cone angle.
2. Range FFT: ΔR = c/(2B_eff). R_max = f_s c/(2S) (complex) or f_s c/(4S) (real). Hann PSL = −31.5 dB.
3. Doppler: Δφ per chirp = 4π v_r T_e/λ, v_max = λ/(4T_e), Δv = λ/(2M T_e).
4. CFAR: CA α = N(P_fa^(−1/N) − 1) for K = 1; OS (Rohling 1983): P_fa = Π_{i=0}^{k−1} (N−i)/(N−i+α).
5. MIMO DoA: an azimuth-only ULA measures sin θ cos φ. Δθ ≈ 2/L rad for d = λ/2, where L is the number of azimuth elements. Extra TX antennas improve azimuth resolution only if they extend the azimuth aperture.
6. Point cloud: x = R u_x, y = R √(1 − u_x² − u_z²), z = R u_z. With u_z unknown, y is an upper bound of the ground range.
7. Micro-Doppler: v_tip = 2π(rpm/60)·L. The radial excursion is ≤ v_tip and equals v_tip·cos β. 6000 rpm, L = 0.12 m → 75.4 m/s.

## 5. Python ↔ TS behavioural parity: what must hold beyond golden vectors

- Presets with the same name must be the same radar (golden `presets.json` versus web `PRESETS`). Otherwise figures in the paper/README and the demo disagree.
- The default processing parameters (MTI, windows, CFAR guard/train, SNR reference) should match, or each difference should be listed.
- Equivalent scenes must give the same detections (R, v, x, y) within resolution, including for elevated targets.
- Derived quantities shown in the UI (warnings, readouts) must use the same definitions as the Python library.

## 6. Requirements for the 3-D UI (Phase G5)

1. 3-D scene view (orbit camera) plus a **side view (y–z)** showing the radar height/tilt, the elevation beam and target altitude.
2. BEV: truth drawn at its ground position, and detections drawn according to what was measured. For azimuth-only arrays, draw each detection as the locus of possible ground positions (an arc from ρ = R cos φ_max to R), or project the truth into the radar's measurement space (x, √(y²+z²)) with a visible link to its ground position. Label rings as *ground range*.
3. Range–angle map titled "slant range vs sin θ cos φ". Truth markers projected the same way.
4. Every readout states slant R, ground ρ, z, θ and φ (truth) side by side.
5. Spectrogram on a real time axis in seconds, with gaps shown. The window in ms and the resulting Δv are displayed.
6. Warnings computed from 3-D quantities (elevation outside the beam, cone-angle error > resolution, micro-Doppler tip speed > v_max).
7. Colorbar mode selector: auto / locked / SNR re noise. Empty buffers shown as "no data".
8. Learn texts revised to the 3-D equations of §4.

## References

- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014 (range/Doppler/CFAR conventions, window losses).
- V. C. Chen, *The Micro-Doppler Effect in Radar*, 2nd ed., Artech House, 2019 (rotor tip speed, flashes, spectrogram time–frequency trade-off).
- H. Rohling, "Radar CFAR thresholding in clutter and multiple target situations", IEEE TAES 19(4), 1983.
- J. E. Martin, B. Mulgrew, "Analysis of the theoretical radar return signal from aircraft propeller blades", IEEE Int. Radar Conf. 1990.
- TI, "Programming chirp parameters in TI radar devices" (SWRA553) and the mmWave Demo Visualizer user guide; AWR2944 visualizer user guide (plot settings, heatmaps): https://ti.com/document-viewer/ja-jp/lit/html/SWRU587A/GUID-80896397-9880-42BB-A03E-CAAAC7CABD67
- TI, "MIMO radar" (SWRA554), virtual array and elevation via an offset TX (AWR1843).
- F. Crameri, G. E. Shephard, P. J. Heron, "The misuse of colour in science communication", Nat. Commun. 11, 5444 (2020).
- D. Borland, R. M. Taylor, "Rainbow color map (still) considered harmful", IEEE CG&A 27(2), 2007.
- Altair WinProp radar signal processing results (range–Doppler/range–angle display conventions): https://help.altair.com/Winprop/topics/winprop/user_guide/proman/results/proman_results_signal_processing.htm
- FMCW radar principles review (displays, spectrograms): https://arxiv.org/pdf/2410.08483
- MathWorks, "Pedestrian and bicyclist classification using deep learning" (spectrogram axes in s and Hz/m/s): https://www.mathworks.com/help/radar/ug/pedestrian-and-bicyclist-classification-using-deep-learning.html
