# S5 findings: tracking and point cloud

Auditor S5, 2026-11-30. Brief: `docs/audit/S5/expert_brief.md`.

Scripts are in `/tmp/audit/S5/` and are not in the repository:
- `py_chain.py`: Python full chain with `Simulator` + `Tracker`.
- `py_noise.py`: point-cloud errors, NEES and aliasing.
- `web_s5.test.ts` + `vitest.s5.config.mjs`: web `Engine` full chain. Run it with `npx vitest run --root web --config /tmp/audit/S5/vitest.s5.config.mjs`.

`docs/audit/professor_notes.md` did not exist at the start or at the time of writing.

**S1-F1 (both trackers are 2-D, slant range used as ground range) is not repeated here.** S5-F1 and S5-F7 go beyond it.

Counts: **0 critical, 5 major, 5 minor.**

---

## S5-F1 (major, 2-D/geometry): vertical velocity becomes a phantom horizontal motion, and nothing in the filter can detect it

**Evidence.** A pure climb (v_x = v_y = 0, v_z = 3 m/s) was run in both engines.

| Engine | Setup | Truth | Track |
|---|---|---|---|
| Python (`py_chain.py`) | `awr1843_like`, a preset that **measures** elevation | at frame 40, ground (0, 10), z = 8 | [0, 12.73, 0, **+1.87**]; the tracker reports a target receding at 1.87 m/s |
| Web (`web_s5.test.ts`) | `drone` preset, start (0, 15, 2) | ground y = 15 | y = 20.37, v_y = **+2.03** m/s |

Prediction:
- Python: v_z·sinφ = 3·8/12.8 = 1.87 m/s. Exact.
- Web: φ ≈ 43°, so 3·sin 43° = 2.05 m/s.

The engine truth output (`m.truth`) also has no z/v_z, so the UI cannot even display the discrepancy.

**Physics.** v_r = v_h·cosφ·cos Δψ + v_z·sinφ. In a planar model the slant R and v_r both grow at the same rate, so the 2-D track is *self-consistent*: the innovations stay small, the NIS stays normal, and no gate or consistency test can flag the error. A hovering-and-climbing drone (the main counter-UAS behaviour) is reported as a drone flying away. Descent is reported as approach. This is a mis-classification risk for any threat logic built on track velocity.

**Fix (G4).**
- Use a 3-D CV state with h = (R, θ, φ, v_r).
- Use separate horizontal and vertical process noise (q_h, q_v).
- For azimuth-only arrays, use an altitude prior or pseudo-measurement (brief §7.2).

**Tests:** brief T2 (pure climb: v_h < 0.3 m/s, v_z = 3 ± 0.3 m/s) and T3 (fly-over continuity at ρ = 0; the current h has R ≥ Δz, so a 2-D track "bounces").

## S5-F2 (major): targets faster than v_max are never tracked (Python) or create a ghost track (web)

The automotive v_max is only 15.2 m/s in Python and 12.2 m/s in the web version (55 and 44 km/h).

**Evidence.**
- **Python, `ekf.py:129`.** `nu = z - meas_fn(tr.x)` has no Doppler wrap. `_init_track` (`:110`) initialises the velocity from the aliased v_r. `py_noise.py` uses a point target at 1.3·v_max: true v_r = −19.77 m/s, measured +10.59 (= v − 2v_max).
  - The track is initialised moving away, while the target moves 1 m/frame closer.
  - The range innovation exceeds the gate every frame, so the tracker re-initiates every frame.
  - Result: 0 confirmed tracks in 40 frames and 75 tentative tracks (`py_chain.py`).
- **Web, `tracker.ts:180`.** This wraps the innovation (correct). But `spawn` (`:256`) seeds the velocity with the aliased v_r. The car at 1.3·v_max gives:
  - 4 distinct confirmed IDs;
  - a ghost track #27 with v_y = **+8.34** m/s (receding) next to the real one;
  - track #9 with v_x = 4.36 m/s, against a true value of 0.

**Physics.** The measured v_r is ambiguous mod 2v_max. Initiation from one aliased sample puts the velocity in the wrong ambiguity, and a CV prediction with the wrong velocity diverges in range by 2v_max·T per frame. Highway and urban closing speeds routinely exceed 44–55 km/h, so this is not an edge case for the "automotive" preset.

**Fix.**
- Python: wrap ν_vr with v_max.
- Both engines: do not use an ambiguous v_r for initiation. Initiate with radial σ_v ≈ v_max, or a two-point range-rate, then resolve k (brief §4).
- Optionally, a `warnVel` link in the UI.

**Test:** brief T4 (one track, the true velocity within 1 m/s, no ghost), in pytest and vitest.

## S5-F3 (major): the Python tracker makes one track per scatterer (review m10 unfixed and worse than recorded); py and ts behave differently

**Evidence.** `pipeline.measurements_from_points` (`pipeline.py:104-106`) feeds every point-cloud point to the tracker. There is no spatial clustering: the `dbscan` option clusters in range–Doppler cells only. `py_chain.py`, automotive_77ghz, 40 frames:

| Target | Points/frame | Confirmed tracks/frame | Distinct confirmed IDs |
|---|---|---|---|
| `Car` (wheels) at 10 m/s | 6.2 | **3.0** | 3, at y = 8.1, 10.5 and 12.7 (bumper/centre/bumper, 4.6 m apart) |
| `Pedestrian` at 1.4 m/s | 3.0 | **2.83** | **13** |

The web engine merges detections first (`mergeDetections`), so the same scene gives 1 track in the web version and 3 to 13 in Python. Any result in the paper or README that uses the Python tracker on extended targets is therefore not comparable with the UI.

**Physics.** At ΔR = 0.39 m a car spans more than 11 range bins, and a pedestrian's limbs carry separate micro-Doppler. A point-target tracker needs cluster-then-track or an extended-object model (brief §5).

**Fix.** Use one shared 3-D + Doppler clustering routine, with py/ts parity and golden vectors, that outputs a centroid plus a covariance. Alternatively, port `mergeDetections` (3-D version) to Python.

**Test:** brief T5 (exactly one ID per car or pedestrian over 40 frames, both engines).

## S5-F4 (major): the web merger and spawn suppression erase resolvable real targets, and extended targets still produce several IDs

**Evidence.** `web_s5.test.ts`, automotive preset (angular resolution 14.3°, ΔR = 0.195 m), 60 frames.

| Scene | Result |
|---|---|
| Two pedestrians **1.5 m** apart at 11 m | 1 track at x = −0.03 (expected: probably unresolvable, acceptable) |
| Two pedestrians **3 m** apart at 11 m (cross-range resolution ≈ R·θ_res = 2.7 m, so resolvable) | **1 track** at x = +0.86 for 50 frames; the other pedestrian is never tracked |
| Car + pedestrian 2.5 m beside it, same speed | 5 distinct confirmed IDs; final tracks offset 1.9–2.4 m from truth, with a spurious v_x = 1.58 m/s |

**Causes** (`tracker.ts`):
- `mergeDetections` single-linkage chaining (`:374`): the ε is max(2.5 m, 2.5·ΔR), and limb points chain across the gap. There is also a second link rule, |ΔR| < 3ΔR and |Δaz| < angRes, which spans 14.3°.
- `spawnSuppress` = 3.5 m (`:52`), which is larger than the separation.
- `spawnGate` = 16 in a covariance gate that grows with P.

All three are fixed numbers and are not tied to the sensor resolution or target class.

**Physics.** Cluster ε must stay below the minimum resolvable separation (R·θ_res, ΔR). Otherwise the tracker undoes the radar's resolution. Single linkage is known to chain (DBSCAN with minPts = 1).

**Fix.**
- Use DBSCAN with minPts ≥ 2 in (x, y, z, v_r), with ε scaled to the resolution and an extent prior per class.
- Spawn suppression should use the Mahalanobis gate only, with a cap that depends on the class extent.
- Report "unresolved" rather than silently dropping a target.

**Tests:** brief T6 (two pedestrians 3 m apart give 2 tracks); T5 for car + pedestrian (2 IDs for the whole run).

## S5-F5 (major, 2-D/geometry): association, merging and spawn suppression are done in the ground-plane projection, so targets at different heights fuse

**Evidence.**
- `mergeDetections` links on `Math.hypot(a.x−b.x, a.y−b.y)` (`tracker.ts:374`), ignoring z.
- Spawn suppression is on 2-D distance (`:321`).
- The gate is a 2-D position χ² (`:200-208`).
- Python uses (R, θ) only.

So a drone hovering above a car or pedestrian at the same x, y (within 2.5 m) is merged into one measurement when |Δv_r| < 8 m/s, which is the case for any hovering or slow drone. The power-weighted mean is dominated by the car (10 m² against 0.05 m²), so the drone disappears.

For the 2-D arrays where z is known, the z is available but unused. For azimuth-only presets, the slant-range difference also separates them, but the merger collapses that via the (R, az) rule.

**Physics.** Targets are separated in 3-D, and in the measurement space (R, θ, φ, v_r). The ground projection is not a sufficient statistic.

**Fix.** Do the clustering and gating in 3-D (or in measurement space including φ), and in Python and TS alike.

**Test:** brief T7 (a drone 10 m above a car gives 2 tracks).

---

## S5-F6 (minor): measurement noise is a constant, unrelated to SNR or resolution, and the filters are inconsistent (NEES ≪ dimension)

**Evidence (`py_noise.py`, Python defaults σ_R = 0.2 m, σ_θ = 1.5°, σ_vr = 0.1 m/s, `ekf.py:86-88`).** The actual point-cloud errors of a point target (automotive, SNR_ref 25 dB) are:

| Quantity | Actual std | Actual mean | Default σ (ratio) |
|---|---|---|---|
| R | 0.005 m | −0.023 m | 0.2 m (40×) |
| θ | 0.01° | — | 1.5° (150×) |
| v_r | 0.003 m/s | — | 0.1 m/s (30×) |

The resulting state NEES is:

| Preset | Mean NEES (should be 4 ± χ²₄ band) |
|---|---|
| automotive | 0.7 |
| drone_24ghz | 1.9 |

So the filter is grossly pessimistic for points, and far too optimistic for extended-target centroids (S5-F3/F4, a spread of about 1 m). The web derives σ from the resolution (`engine.ts:158-163`), which is better but still ignores SNR and extent. The systematic range bias of −0.023 m (6 % of a bin) is S4's domain.

**Fix.** Use R_meas from the CRLB form of SNR and resolution, plus the cluster covariance (brief §3).

**Test:** brief T8 (NEES within the χ² 95 % band).

## S5-F7 (minor, 2-D/geometry): track initiation and gates ignore the conversion bias and the cone-angle error of azimuth-only arrays

- The single-point initiation (`ekf.py:106-121`, `tracker.ts:253-264`) converts (R, θ) to Cartesian without debiasing.
- For the drone/micro presets (σ_θ ≈ 9.5° in the web's `max(1, angRes/3)`), R·σ_θ²/σ_R = 50·0.027/1.0 ≈ 1.4 at 50 m. This is well past the Lerro–Bar-Shalom 0.4 threshold, where an EKF on raw polar measurements becomes inconsistent.
- For elevated targets, the measured "θ" is the cone angle asin(sinθ·cosφ) (S1-F2), so the 2-D gate is centred on a biased position.

**Fix (G4):**
- Use h = (R, u_x, v_r) for azimuth-only arrays.
- Use a debiased converted-measurement initiation or a UKF.

**Test:** an off-boresight elevated drone with the drone preset; the gate must still contain the truth (NIS in band).

## S5-F8 (minor): track management is not tuned to the simulator's own P_D (blade flash, Swerling)

- Python deletes a confirmed track after 3 consecutive misses (0.15 s at 20 Hz).
- With per-frame P_D = 0.7, the expected lifetime is (1 − 0.3³)/(0.7·0.3³) ≈ 51 frames ≈ 2.6 s, so a fading small drone loses its ID every few seconds.
- The web uses 5 misses for confirmed tracks and cumulative (not M-of-N) hits for confirmation, so the py and ts lifecycles differ without documentation.

**Fix:**
- Use an existence probability (IPDA) or a K chosen from the P_D the simulator reports.
- Document both lifecycles.

**Test:** a Swerling-1 drone at a P_D of about 0.7 over 200 frames gives ≤ 1 ID switch.

## S5-F9 (minor, test honesty): the tests do not test what a tracker must guarantee

- `python/tests/test_track.py::test_tracker_rmse_below_measurement_noise` asserts only RMSE_track < 0.7·RMSE_measurement. It does not test NEES, velocity or 3-D, and has no full-chain Python test. The extended-target split (S5-F3) has therefore always passed.
- `web/tests/track.test.ts` "full chain: a moving car yields one confirmed track" accepts a 2.5 m position error and a 1.5 m/s velocity error, which hides the centroid bias. It tests only one target.
- Only `ReferenceTracker`, which the UI never uses (web/STATUS.md:32), is golden-checked against Python. The **UI tracker has no py/ts parity at all**.

**Fix:** tests T1–T9 from the brief, and a golden vector for the UI tracker or a single shared design.

## S5-F10 (minor, material/RCS): the centroid follows the strongest scatterer, so aspect-dependent RCS (G1b) will move tracks

`mergeDetections` (`tracker.ts:395-411`) uses a power-weighted centroid. Python `Car` puts 30 % of the RCS on the rear bumper (`scene.py:225`), so the centroid is pulled about 0.7 m toward the rear even now. Web car crossing at 10 m: the track lags 0.74 m in x and its v_x is 7.42 instead of 8.0 m/s (`web_s5.test.ts`).

Once G1b makes the RCS aspect- and material-dependent (specular car sides, a bumper flash), the dominant scatterer will jump with aspect, and the track will jump by up to L/2. **Fix:** use the extent model or a box-centre correction, and add the scatterer-spread covariance. **Test:** a car turning through 90°: the track stays continuous and the centroid bias is < L/2.

---

## Verified correct (no finding)

- **Python Jacobian.** It matches a finite difference (the existing test, re-derived). The analytic H is identical in `tracker.ts:159-172`.
- **Process noise.**
  - Python Q is the continuous WNA (Bar-Shalom §6.3.2), as documented.
  - Web Q is the DWNA (σ_a²·[T⁴/4, T³/2; T³/2, T²]).
  - Both are correct for their stated models. They are different models (q = 1 m²/s³ against σ_a = 3 m/s²), which must be noted in any parity claim.
- **Web Doppler-innovation wrap.** The period 2·v_max with v_max = λ/(4T_e) is correct for TDM.
- **Updates.** The Python Joseph update and the web symmetrised update are both stable.
- **GNN cost.** Python's d² + ln|S| is the proper likelihood cost.
- **Python M/N bookkeeping.** It matches its docstring.
