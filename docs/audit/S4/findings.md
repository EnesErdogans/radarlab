# S4 findings: detection and CFAR

Auditor S4, 2026-11-30. The method follows docs/audit/PLAN.md. The brief is `expert_brief.md`. All check scripts are in `/tmp/audit/S4/`: a_claims, b_edges, c_gs_edge, d_hann, e_swerling, f_small_md, g_mti, h_misc, i_beam, j_guard. Nothing in python/src, web/src, the tests or golden was changed. `docs/audit/professor_notes.md` did not exist; I checked again before writing this file.

**Summary:** 0 critical, 2 major, 8 minor. Every numeric Pd/Pfa/SNR claim in README.md and main.tex was recomputed independently, and all of them hold (§V). The problems are in what the claims do **not** cover: SW2/SW4, MTI, real IF, small M, and the default Hann pipeline.

---

### S4-F1: The simulator's Swerling 2/4 are not the Swerling 2/4 that the Pd theory describes. Pd collapses, and no theory exists for SW4. Severity: **major**. Tags: material/RCS. Related: S8-F4
**Evidence**
- `impairments.py:42–46` draws an independent gain **per (TX, chirp)**. The same gain is shared by all RX channels. It is applied before the coherent Doppler FFT.
- `metrics.py:25,116,121,133` documents and computes SW2 as "independent per channel", Pd = Q(K, T/(1+χ)).
- `pd_swerling(4)` raises "Swerling model must be 0..3", but the simulator, README §4 table (l. 206) and the paper (l. 83) all offer SW1–4.
- `e_swerling.py`, V2 set-up (fixed threshold, on-grid target, M = 8, N = 16, rect windows, Pfa = 1e-4, 600 trials):

| Case | Pd simulated | Pd from `pd_swerling` |
|---|---|---|
| K = 8, SW2, 8 dB | 0.087 | 0.985 |
| K = 8, SW2, 16 dB | 0.823 | 1.000 |
| K = 1, SW2, 16 dB | 0.203 | 0.798 |
| K = 8, SW4, 8 dB | 0.075 | (none) |

  - The fraction of the range-bin energy in the target Doppler bin is 0.12–0.13 for SW2/SW4, against 0.50–0.85 for SW0/SW1.
  - SW0/1/3 agree with theory (for example K = 8, SW1, 8 dB: 0.733 vs 0.734).
- The closed forms themselves are correct: SW1/SW2/SW3 match quadrature over the RCS pdf to 5 digits for K = 1, 4, 8.

**Physics.** "Pulse-to-pulse" decorrelation applies to samples that are integrated non-coherently. Here the chirps are integrated coherently by the Doppler FFT. A random phase per chirp therefore spreads the target over all Doppler bins: the target becomes noise-like, not a fluctuating point target. A rigid target is coherent over one mm-wave frame (τ_c ≈ λ/(2Lω), tens of ms; brief §3).

**Effect on the published claims.** V2 (README l. 333, paper l. 136/178) tests only SW0/1/3, so the published Pd numbers stand. However:
- the advertised "Swerling 1–4" capability gives Pd values that no formula in the package predicts;
- any user Pd study with SW2/4 is wrong by up to 0.9 in Pd.

**Fix**
- Remove SW2/SW4 from coherent frames, or redefine them as independent per **frame** and per **channel**, as the metrics docstring assumes. The README already notes that this "per-frame-per-channel decorrelation recommended in the fidelity requirements … is not implemented".
- Alternatively, use amplitude-only AR(1) fading.
- Add `pd_swerling(4)`.
- Long term: make the fluctuation emerge from the 3-D primitives (G1b).

**Test.** Extend V2 to every model the simulator offers (MC Pd within the 99.9 % CI of `pd_swerling(model)`), plus S8's test that the Doppler peak keeps ≥ 90 % of its energy within ±1 bin.

### S4-F2: MTI before CFAR breaks the homogeneous-noise assumption. False alarms rise ×2.5–3.6 next to zero Doppler, or detection drops to zero there. This is undocumented and untested. Severity: **major**
**Evidence**
- `pipeline.py:84–89` applies `dsp.mti` (`fft.py:53–66`) and then the unchanged Gamma(K) CFAR. The web engine does the same (MTI toggle, `web/STATUS.md`).
- `g_mti.py`: noise only, K = 8, M = 64, N = 128, Hann, default CA guard (2,2) and train (8,4), Pfa = 1e-3, 400 frames. Ratio = measured/design Pfa per Doppler bin, centre bin ±6:

| MTI | Bins c−6…c+6 | Far bins (\|d\| > 16) |
|---|---|---|
| off | 0.79–1.32 | 1.07 |
| `mean` | 2.52, 3.52, 3.10, 3.03, 2.38, 0.19, **0**, 0.09, 2.82, 3.59, 2.78, 2.52, 2.52 | 1.07 |
| `two_pulse` | 0 in every near-DC bin | **1.54** |

**Physics**
- `mean` MTI notches the DC bin and part of its Hann neighbours. Training windows that contain the notch underestimate the noise, which causes excess false alarms around ±1–6 bins.
- The two-pulse canceller shapes the noise as 4·sin²(π f_d T_e). The noise level then varies over the 2·(gd+td)+1 = 13-bin Doppler window. Near DC the CUT noise is far below the training mean: no detections (Pd → 0 for slow targets). Elsewhere the curvature of the noise level causes excess false alarms.
- In addition, `two_pulse` sets chirp 0 to zero, so the Hann taper is applied to an artificial zero sample.

**Fix**
- Normalise the Doppler noise profile before CFAR (divide by the MTI noise response |H(f_d)|²·window), and exclude the notch bins from training.
- Or document that the CFAR Pfa is invalid within ±(gd+td) bins of DC when MTI is on, and grey out those bins in the UI.

**Test.** Noise-only pipeline with MTI on: the FA ratio in every Doppler bin outside the notch lies within a |z| < 4 Poisson band of the design value.

### S4-F3: The default pipeline uses Hann windows, but α assumes i.i.d. cells. The paper's remedy ("widen the guard cells") is physically wrong and its conclusion is tied to one configuration. Severity: minor
**Evidence**
- `pipeline.py:24–25` sets Hann as the default and `cfar.py:31–32` states the i.i.d. assumption. The README (l. 350) documents it.
- `d_hann.py`, independent FFT noise path, K = 8, interior rows:
  - Paper configuration (guard 1, train 2, N = 40): ratio 1.062 @ 1e-1, 1.397 @ 1e-3 (CA), 1.406 (OS), 1.679 @ 1e-4. This confirms Fig. 2b (1.07, 1.40).
  - Default configuration (guard (2,2), train (8,4), N = 248): **1.017 @ 1e-1, 1.088 @ 1e-3, 1.181 @ 1e-4**.
- `j_guard.py` at 1e-3:
  - guard 1, train 2 (N = 40): 1.402;
  - guard 3, train 2 (N = 72): 1.251;
  - guard 1, train 3 (N = 88): 1.255.
  
  The guard width helps only by changing N. The relevant correlation is between training cells (|ρ(1)|² = 4/9). The CUT–training correlation at lag ≥ 2 is only 1/36.
- Paper l. 165 recommends "koruma hücrelerinin genişletilmesi" (widening the guard cells). Conclusion l. 192 says that Hann "can raise the FA rate more than 2× at small Pfa". That holds for N = 40, but the default N = 248 gives about 1.2 at 1e-4.
- The 2.44 @ 1e-5 value rests on 60 events (95 % CI ≈ 1.9–3.1) and includes the edge rows. The text gives no interval.

**Fix**
- Replace "widen the guard cells" with "use more training cells, or calibrate α by Monte-Carlo or an effective-N correction".
- State N and the window in the conclusion, and give the CI.
- Offer a window-aware α (MC table keyed by window, guard and train).

**Test.** A pipeline-level Pfa test with the default Hann settings and a documented expected ratio and tolerance.

### S4-F4: The Python CFAR mis-wraps Doppler when the window is wider than M. The CUT can fall in its own training set, and Python and TS diverge. Severity: minor
**Evidence**
- `cfar.py:182–184` pads with `P[:, -hd:]` and `P[:, :hd]`. That is correct only for hd ≤ Md. The web code (`cfar.ts:230`, `((d % M)+M)%M`) wraps correctly for any M.
- `f_small_md.py`, default guard (2,2) and train (8,4), hd = 6:
  - Md = 4: n_train = 227 (meaningless). A single strong cell gets threshold/noise = **43**, instead of 3.3 with Md ≥ 8. It masks itself.
  - Md = 8: the guard offsets ±2 wrap into the training offsets ∓6. Cells are counted twice (248 "cells" out of 168 distinct), giving a Pfa ratio of 1.09.
- The UI allows M ≥ 16 with editable trainD. The Python API allows any M (V2 uses M = 8, but with a fixed threshold).

**Fix.** Wrap the Doppler index with a modulo, as TS does. Reject or warn when 2·(gd+td)+1 > M, and count only distinct cells.

**Test.** A golden `cfar_maps` case with M = 8 and M = 4, py vs TS. An assertion that no training offset is ≡ a guard or CUT offset (mod M).

### S4-F5: GO/SO at range edges use α(n_min) for unequal halves, which is not exact. SO is 10–17 % conservative there. Severity: minor
**Evidence**
- `cfar.py:225–233`.
- `c_gs_edge.py`: 2·10⁶ draws of the sufficient statistics per row, Pfa = 1e-3, default kernel. With the edge at distance 4–6 rows (n_lead = 46–72, n_lag = 124), SO gives 0.83/0.87/0.89 × design for K = 1 and 0.89/0.93/0.96 for K = 8. GO stays within ±4 %.
- The full-map MC (`b_edges.py`, 6000 maps) agrees: SO rows 4–5 at 0.85–0.91. CA and OS edges are within ±10 %.
- The docstring calls this a "documented approximation". It was not quantified until now.

**Fix.** Compute the exact α for (n₁, n₂) with the same quadrature: G⁻¹ of each half, joint max/min.

**Test.** An edge-row Pfa test for GO/SO.

### S4-F6: Real-IF range bin 0 is real-valued, so its noise is not Gamma(K). Severity: minor
**Evidence**
- `h_misc.py`, K = 8, real-IF, Hann, default CFAR: the FA ratio at range bin 0 is 1.56, against 1.11 in the interior.
- At a fixed threshold, the theoretical Pfa of a real-valued bin is 1.0e-3 for a design value of 1e-5: P/σ² ~ 2·Gamma(K/2) instead of Gamma(K).
- Along that row the Doppler spectrum is Hermitian, so cells d and −d are equal. The training cells are duplicated, and the CUT's mirror cell lies in its own training set.

**Fix.** Exclude bin 0 (and the Nyquist bin) from detection in real-IF mode, or use a Gamma(K/2, 2) α there. Document it.

**Test.** A real-IF noise-only Pfa test per range bin.

### S4-F7: The detection "SNR" readout is P / CFAR statistic. It is biased by the CFAR type and includes the noise. Severity: minor
**Evidence**
- `pointcloud.py:16,88`; web `detect.ts:16,162`.
- `h_misc.py`: the noise statistic / true mean is 0.00 dB (CA), +0.07 dB (GO), −0.08 dB (SO), **+0.81 dB (OS, K = 8)** and **+1.38 dB (OS, K = 1)** (ln 4). The same target therefore shows up to 1.4 dB lower SNR under OS.
- The readout equals (χ+1) per channel, not χ, so 0 dB is reported for pure noise.
- It is a post-window SNR, and this is not labelled.

**Fix.** Divide by the noise-mean estimate (the CA mean of the training cells), whatever the detector. Report 10·log10(P/μ̂ − 1). Label it "per-channel post-FFT SNR".

**Test.** Noise plus a known χ: the SNR readout must be within ±0.3 dB for all four types.

### S4-F8: The CFAR tests use only i.i.d. synthetic maps, and their tolerances are not σ-based. `cfar_1d` silently ignores K. Severity: minor
**Evidence**
- `tests/test_cfar.py` uses `rng.gamma` or `rng.exponential` maps throughout. No test runs the default pipeline (Hann, MTI, real IF, edges, small M) through CFAR. That is why F2, F4 and F6 were not caught. V1 also uses rect windows.
- Every Pfa test uses rel = 0.15 regardless of the number of events:
  - `test_gamma_exact_ca_k4`: 164 expected events, so ±15 % = 1.9σ. This is fragile and passes only through the fixed seed.
  - `test_empirical_pfa_go_so_1d`: 2048 events, so ±15 % = 6.8σ. This is too loose to catch a 20 % α error.
  - `test_empirical_pfa_gamma_k8`: 1024 events, 4.8σ.
- `cfar_1d` (`cfar.py:253–262`) has no `n_channels` parameter. On a K-channel sum it silently uses the K = 1 α, which is exactly the pitfall the paper warns against.

**Fix.** Use |z| < 4 Poisson bounds with enough events for 15 % resolution (≥ 2000). Add pipeline-level tests (F2, F3, F6, F4). Add `n_channels` to `cfar_1d`.

### S4-F9: The "CFAR after beamforming" result is a stand-alone 1-D ULA model. Neither engine implements it, and it ignores elevation, TDM motion and the real arrays. Severity: minor. Tags: **2-D/geometry**
**Evidence**
- `grep beamform python/src web/src` finds no CFAR-after-beamforming option. Only `python/examples/paper/fig_beamforming_vs_sum.py` exists, which uses an 8-element λ/2 ULA with u = sinθ, no element pattern and no TDM Doppler phase.
- The numbers are reproduced independently (`i_beam.py`, 40k trials per point): beam centre 4.23 dB, random sinθ 5.66 dB, half-beam 6.82 dB. The paper gives 4.2/4.3, 5.7 and 6.9. The power sum is 5.01 dB and the K = 1 α gives 10.81 dB (`a_claims.py`).
- But in 3-D:
  - with an azimuth-only array u = sinθ·cosφ, so the straddle distribution changes with target elevation;
  - the AWR1843 virtual array (12 elements, 4 elevated, overlaps) and TDM motion phase shift the beams;
  - the 64-point zero-padded range–angle map (`doa.py:199`) has correlated beams, so Šidák p_b is invalid there.

**Fix.** State this scope in paper §IV. Implement R4 of the brief: a (u, v) beam grid, a calibrated any-beam Pfa, and TDM compensation before beamforming.

**Test.** A pipeline-level MC Pd for a target at (θ, φ) = (10°, 20°), with any-beam Pfa measured within a |z| < 4 band.

### S4-F10: The Pd/SNR model behind every detection claim has no elevation gain or aspect/material RCS. Severity: minor (now); a requirement for G1/G1b. Tags: **2-D/geometry**, **material/RCS**
**Evidence**
- The V2 and paper Pd curves are against "per-channel SNR χ". The link from scene to χ (the `snr_ref`, R⁻⁴ scaling) has no element gain in elevation and no σ(aspect, f, material) (see S3/S8). This is a cross-reference; I did not re-audit signal.py amplitudes.
- Any "Pd at range R" statement for elevated drones is therefore optimistic in 2-D. The README and paper make no such statement today, so the severity is minor.

**Fix.** Brief R1/R2: carry G(θ,φ)² and σ(aspect, material) into χ, and add Pd-vs-range validation with a 3-D target.

---

## V. Every numeric Pd/Pfa/SNR claim, checked independently

My code does not import the repository formulas (`a_claims.py`, `i_beam.py`, `d_hann.py`).

| Claim (README / main.tex) | Independent value | Verdict |
|---|---|---|
| Threshold error 4.51/4.21/4.07 dB (K = 4), 6.10/5.74/5.57 dB (K = 8), N = 16/24/32, Pfa = 1e-4 | identical | ✓ |
| Realised Pfa 4–6·10⁻¹³ (K = 4) | 4.26/5.43/6.15·10⁻¹³ | ✓ |
| ≈10⁻²³ (K = 8) | 4.6·10⁻²⁴ – 1.06·10⁻²³ | ✓ ("≈10⁻²³" is the upper end) |
| SNR loss SW0 3.9–7.4 dB | 3.92–7.37 | ✓ |
| SNR loss SW1 4.6–7.4 dB | 4.63–7.45 | ✓ (rounding) |
| K = 8, N = 40, design 0.1 with α₁ → 1.94·10⁻³ (MC 1.92·10⁻³) | 1.939·10⁻³ | ✓ |
| Beamforming Pd = 0.9: 5.0 / 4.2 (MC 4.3) / 5.7 / 6.9 / 10.8 dB | 5.01 / 4.23 / 5.66 / 6.82 / 10.81 | ✓ |
| Hann K = 8, N = 40: 1.07 @ 1e-1, 1.40 @ 1e-3 | 1.062, 1.397 | ✓ |
| Hann 2.44 @ 1e-5 | not rerun; 60 events (CI ≈ 1.9–3.1) | ✓ with caveat (F3) |
| Hann adjacent correlation −2/3 | analytic −2/3 | ✓ |
| V2 SW0/1/3 vs theory | closed forms = quadrature (5 digits); my SW1 K = 8 MC 0.733 vs 0.734 | ✓ |
| Real-data 1.12–1.18× | not in scope (T1) | — |

## 2-D/geometry and material dependencies
F9 and F10 need the 3-D pose and the elevation pattern (G1–G3). F1 needs the G1b fluctuation model. The brief §6–7 lists requirements R1–R6.
