# S4 expert brief: detection and CFAR

Auditor S4, 2026-11-30. Written from the literature before reading the RadarLab code. It is also the requirements text for the CFAR/detection part of the 2-D → 3-D migration (ROADMAP G1–G6, G1b).

## 1. Signal and noise model at the detector input

- Each virtual channel k = 1…K gives a range–Doppler(–angle) cell X_k[r,d] = s_k + w_k, with w_k ~ CN(0, σ²).
- The noise is white only if the processing is unitary and has no window. A window w makes adjacent bins correlated. The complex correlation at lag ℓ is ρ(ℓ) = Σ w²[n]·e^{−j2πℓn/N} / Σ w²[n]. For periodic Hann, ρ(1) = −2/3 and ρ(2) = 1/6. The power correlation is |ρ|²: 4/9 at lag 1 and 1/36 at lag 2.
- 3-D target term: s_k = a·g_tx(θ,φ)·g_rx(θ,φ)·√σ(aspect, f, material, pol)/R² · exp(−j2π(x_k·sinθ·cosφ + z_k·sinφ)). Here (θ, φ) are azimuth and elevation in the radar **mount** frame (height and tilt). The target aspect is the LOS expressed in the target body frame, using its yaw, pitch and roll.
- Non-coherent sum: P = Σ_k |X_k|². Under H0, P/σ² ~ Gamma(K, 1). Under H1 it is σ²/2·χ'²(2K, 2Σ|s_k|²/σ²). With equal per-channel SNR χ, this gives Pd = Q_K(√(2Kχ), √(2T)).
- Coherent alternative (beamforming first): Y_b = Σ_k X_k·e^{+j2π u_b x_k}/√K. With a K-point unitary DFT on a λ/2 ULA, the beam noise is i.i.d. CN(0, σ²), so the single-channel α is exact per beam. A zero-padded DFT, a non-uniform or 2-D virtual array, or overlapping virtual elements all make the beams correlated. The "any-beam" Pfa must then be recalibrated (union bound / Šidák: p_b = 1 − (1 − Pfa)^{1/B} holds only for independent beams).

## 2. CFAR threshold multipliers (training cells i.i.d. Gamma(K), N cells)

- **CA:** T = α·S/N, where S is the sum of the training cells. Then N·P/S ~ F(2K, 2NK), so Pfa = F̄_{2K,2NK}(α) = 1 − I_{α/(N+α)}(K, NK).
  - K = 1: α = N(Pfa^{−1/N} − 1) (Finn & Johnson; Richards ch. 7).
- **OS (rank k):** Pfa = ∫₀¹ Q(K, α·F_K⁻¹(u))·Beta(u; k, N−k+1) du.
  - K = 1: Pfa = Π_{i=0}^{k−1} (N−i)/(N−i+α) (Rohling 1983).
- **GO/SO (two halves of n = N/2 cells):** Pfa = ∫₀¹ Q(K, β·G⁻¹(u))·w(u) du, with w = 2u (GO) or 2(1−u) (SO). For K = 1 there are closed forms (Gandhi & Kassam 1988).
  - The formulas hold **only for equal halves**. Unequal halves (n₁ ≠ n₂ at the range edges) need the joint law of (S₁/n₁, S₂/n₂).
- **Noncoherent-integration CFAR** (Shor & Levanon 1991 for OS; Ritcey for GO/MX-MLD): the Gamma(K) results above are classical, not new.
- Pd for a CA-CFAR is Pd = E_S[Pd_fixed(T = α·S/N)].
  - SW1, K = 1, closed form: (1 + α/(N(1+χ)))^{−N}.
  - CFAR loss of CA relative to a fixed threshold is ≈ −5·log10(Pfa)/N dB for large N (Richards).

## 3. Swerling models and what is legal in a coherent FMCW frame

| Model | RCS pdf | Correlation | Pd (fixed T, K channels, χ = mean per-channel SNR) |
|---|---|---|---|
| SW0 | constant | — | Q_K(√(2Kχ), √(2T)) |
| SW1 | exponential | scan-to-scan: constant over the CPI and over all K channels | 1 − P(K−1, T) + (1 + 1/(Kχ))^{K−1}·P(K−1, T/(1 + 1/(Kχ)))·e^{−T/(1+Kχ)} |
| SW2 | exponential | pulse-to-pulse: independent per **integrated sample** | Q(K, T/(1+χ)) **only if** each of the K summed terms has its own independent RCS |
| SW3 | χ²₄ | as SW1 | K = 1: (1 + 2Tχ/(2+χ)²)·e^{−2T/(2+χ)}; K > 1 by quadrature |
| SW4 | χ²₄ | as SW2 | Q-type closed form exists (Richards ch. 6); needs independence per integrated sample |

**Pitfall:**
- SW2/SW4 "pulse-to-pulse" assumes decorrelation between the samples that are integrated **non-coherently** (frequency agility).
- In an FMCW frame, the M chirps are integrated **coherently** by the Doppler FFT. An independent random phase per chirp therefore turns the target into broadband Doppler noise. The theory for "SW2 Pd" then no longer applies.
- Physically, RCS decorrelation comes from aspect change. Its decorrelation time is τ_c ≈ λ/(2·L·ω_aspect), where L is the target extent and ω_aspect the aspect rate. At 77 GHz with L = 0.3 m and ω = 0.1 rad/s, τ_c ≈ 65 ms, which is much longer than a frame. Swerling 1/3 (frame-to-frame) is therefore the physically consistent choice for a CPI. A 3-D, many-scatterer target model should make the fluctuation emerge rather than impose it.

## 4. Known pitfalls a correct implementation must avoid

1. Using the K = 1 α on a K-channel sum.
   - At Pfa = 1e-4 the threshold is too high by 4.51/4.21/4.07 dB for K = 4 (N = 16/24/32) and by 6.10/5.74/5.57 dB for K = 8.
   - The realised Pfa is then 4.3e-13 to 6.2e-13 (K = 4) and 4.6e-24 to 1.1e-23 (K = 8).
   - The SNR loss for Pd = 0.5–0.9 is 3.9–7.4 dB for SW0 and 4.6–7.5 dB for SW1 (correlated).
   - All of these are reproduced independently in /tmp/audit/S4/a_claims.py.
2. Window correlation inflates Pfa, because the effective number of training cells is smaller than N.
   - Guard cells do **not** fix this: the correlation that matters is between training cells, and the CUT–training correlation beyond lag 1 is only 1/36.
   - Remedies: larger N, an α calibrated by Monte-Carlo, or an effective-N correction.
3. MTI or DC removal before CFAR makes the noise level depend on Doppler. A mean-subtraction notch or a 4·sin²(πf_d·T) two-pulse response breaks the "homogeneous training" assumption near zero Doppler.
4. Real-IF sampling: range bin 0 (and the Nyquist bin) is real-valued. Each channel is then χ²₁, and the Doppler spectrum has Hermitian mirror pairs. Both are non-Gamma(K) statistics.
5. If the Doppler window is wider than M bins, wrap-around counts cells twice and can bring the CUT or guard cells into the training set (self-masking).
6. At range edges, α must be recomputed for the actual N. For GO/SO, unequal halves need their own α, or a fallback.
7. The SNR readout taken from the CFAR statistic is biased for OS/GO/SO.
   - OS: the k-th order statistic overestimates the mean. For K = 1 with rank 0.75, the bias is ln 4 = 1.39 dB.
   - The readout also includes the noise in the CUT (χ + 1).
8. Clustering: with 8-connected clustering on a Hann map, two targets less than about 2 bins apart in either dimension merge into one detection. The CFAR mask also gets thicker as the SNR rises, so the cluster size depends on SNR.

## 5. Canonical numbers a correct implementation must reproduce

| Check | Value |
|---|---|
| CA α, K = 4, N = 16, Pfa = 1e-3 | 3.533 |
| CA α, K = 8, N = 24, Pfa = 1e-3 | 2.535 |
| Pfa of the K = 1 α on K = 8, N = 40, design 0.1 | 1.94e-3 (F distribution) |
| K = 8, N = 32, Pfa = 1e-4, SW0, Pd = 0.9 | exact power sum 5.01 dB; K = 1 α 10.81 dB; beam centre 4.23 dB; random sinθ 5.66 dB (MC); half-beam 6.82 dB (MC) |
| Hann, K = 8, guard 1, train 2 (N = 40) | Pfa ratio 1.06 @ 1e-1, 1.40 @ 1e-3, 1.68 @ 1e-4 |
| Hann, default (guard 2, train (8, 4), N = 248) | 1.09 @ 1e-3, 1.18 @ 1e-4 |
| SW1/SW2/SW3 closed forms vs RCS-pdf quadrature | 5 significant digits for K = 1, 4, 8 |

## 6. What breaks in 2-D (azimuth-only / planar) geometry

- **SNR and Pd vs range.** In 2-D the element gain in elevation is ignored. A drone at 30 m height seen from a radar 1 m high sits at φ ≈ 20–45° at short range, where a patch element is several dB down. A 2-D model therefore overstates Pd. A mount tilt changes this too.
- **Aspect-dependent RCS.** σ(aspect, f, material) depends on body pitch and roll (drone belly vs side view, blade flash). Pd vs aspect cannot be studied in 2-D. The SW1 "one draw per frame" model replaces physics that should come from the 3-D scatterer interference (G1b).
- **CFAR after beamforming.** With an azimuth-only array the spatial frequency is u = sinθ·cosφ, so the straddle (inter-beam) loss distribution depends on elevation. 2-D arrays (AWR1843 elevated TX, IWR6843AOP) give a (u, v) beam grid. Its noise correlation, and the any-beam Pfa, differ from the 1-D ULA analysis.
- **Ground clutter.** The clutter level against grazing angle (it needs the radar height) makes the CFAR background non-homogeneous in range. CA-CFAR then masks targets at the clutter edge; GO/OS are needed and must be tested.
- **Multipath.** Two-ray fading (it needs heights) produces deep Pd nulls against range. A Pd claim must state whether multipath is included.

## 7. Requirements for the 3-D / material redesign (detection side)

- **R1.** The SNR in the detector comes from the 3-D link budget: G_tx(θ,φ)·G_rx(θ,φ)·σ(aspect, f, material, pol)·λ²/((4π)³R⁴·kTBF·L). Golden vectors must carry these factors, not a scalar `rcs`.
- **R2.** RCS fluctuation:
  - SW1/SW3 are per frame (or per CPI) and shared over the chirps and channels.
  - SW2/SW4 are either removed from coherent frames or implemented as amplitude-only fading with AR(1) correlation, with τ_c taken from the aspect rate.
  - Preferably the fluctuation emerges from the composite primitives.
  - `pd_swerling` must exist for every model the simulator offers, and it must use the **same** correlation structure.
- **R3.** CFAR α stays exact Gamma(K) for i.i.d. cells. Add:
  - (a) α calibrated by Monte-Carlo, or an effective-N correction, for the Hann/window combination in use;
  - (b) Doppler-dependent noise normalisation, or excluding the notch bins from training, when MTI is on;
  - (c) special handling of real-IF bin 0;
  - (d) a guard against a Doppler window wider than M.
- **R4.** A CFAR-after-beamforming option in both engines, with (u, v) beams for 2-D arrays and an any-beam Pfa calibrated for correlated or zero-padded beams. Test it against §5.
- **R5.** Pd/Pfa validation must run through the **default** pipeline (Hann, MTI options, real IF, edges) and not only on i.i.d. maps.
- **R6.** Tests with a pre-registered σ-based tolerance (|z| < 4 on Poisson counts), not a fixed ±15 % regardless of the number of events.

## References

- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014, ch. 6 (Swerling Pd), ch. 7 (CFAR).
- H. Rohling, "Radar CFAR thresholding in clutter and multiple target situations," IEEE T-AES 19(4), 1983.
- P. P. Gandhi, S. A. Kassam, "Analysis of CFAR processors in nonhomogeneous background," IEEE T-AES 24(4), 1988, pp. 427–445.
- M. Shor, N. Levanon, "Performances of order statistics CFAR," IEEE T-AES 27(2), 1991 (OS-CFAR with noncoherent integration). Author page PDF: https://www.nadavlevanon.sites.tau.ac.il/_files/ugd/dfbcdc_cbd8c9b3725248fdb6cd3d000bc1b261.pdf
- J. A. Ritcey, noncoherent-integration GO/MX-MLD CFAR analysis (cited in the paper as ritcey1990detection).
- P. Swerling, "Probability of detection for fluctuating targets," IRE T-IT 6(2), 1960.
- G. V. Weinberg, "An introduction to radar sliding window detectors," arXiv:1709.09786: https://arxiv.org/pdf/1709.09786
- Multipulse OS-CFAR in Pareto background (noncoherent integration with an OS detector): https://arxiv.org/pdf/1901.03437
- TU Berlin, Radar detection theory and CFAR lecture notes: https://commit-web.commit.tu-berlin.de/en/book/rfi/chapter/ch09/section/s05 and https://platform.commit.tu-berlin.de/en/book/fsi/chapter/ch04/section/s03
- Purdue lecture notes on detection and CFAR: https://engineering.purdue.edu/~mrb/resources/LecturesF/Session_41.pdf
- F. J. Harris, "On the use of windows for harmonic analysis with the DFT," Proc. IEEE 66(1), 1978 (window correlation and processing loss).
