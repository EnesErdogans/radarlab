# S8 Findings: scattering, materials and RCS

Scope: the RCS assignment and amplitude path in Python (`python/src/radarlab/scene.py`, `signal.py`, `impairments.py`) and in TS (`web/src/sim/targets.ts`, `synth.ts`, `scenes.ts`), compared with `expert_brief.md`.
Scripts (outside the repo): `/tmp/audit/S8/materials.py`, `primitives.py`, `radarlab_checks.py`. Run them with `python3 <script>`.
`docs/audit/professor_notes.md` did not exist when this file was written.

Summary: 0 critical, 6 major, 5 minor.

---

### S8-F1: Every scatterer has a constant scalar σ: no aspect, elevation, frequency, polarization or material dependence. Severity: **major**. Tags: material/RCS, 2-D/geometry
**Evidence.**
- Python: `Scatterers.rcs` is filled from constructor scalars (`scene.py:178`, `194`, `231`, `300`, `434/439`, `502`).
- TS: `put(..., tg.rcs * w, ...)` (`targets.ts:139–251`).
- The amplitude is `sqrt(σ)·(R_ref/R)²·…` (`signal.py:60`, `synth.ts:30`). Nothing depends on the LOS direction in the body frame or on fc.

`radarlab_checks.py` D: the car's Σσ is 12.00 m² at headings 0°, 45°, 90°, 135° and 180°. All 11 scatterers are always present.

**Physics.** At mm-wave, flat and multi-bounce returns are extremely directive. A 0.1 m plate drops by 23 dB 5° off normal at 77 GHz, and its first null is at 2.2° (`primitives.py`). Measured RCS of drones (Ezuma 2019) and cars (Buller 2017) varies by 20–40 dB with aspect. A constant σ is only correct for a sphere.

**Fix.** Implement brief R3/R4: per-scatterer primitive + orientation + material, with σ evaluated per chirp from k̂_body.
**Test that would have caught it.** A plate target rotated through 0–10° must reproduce the PO sinc² pattern (null at asin(λ/a)). A car's broadside-to-quarter ratio must be ≥ 15 dB.

### S8-F2: RCS does not scale with frequency; in the default `snr` amplitude mode even λ² is absent. Severity: **major**. Tags: material/RCS
**Evidence.**
- `signal.py:60` / `synth.ts:30`: `A = sqrt(σ)(R_ref/R)²·10^(snrRefDb/20)`, which has no fc dependence.
- `physical` mode (`signal.py:66`) has λ² in the radar equation, but σ itself is fixed.

`radarlab_checks.py` E: a 1 m² point target gives 39.9 dB in the 24 GHz preset and −3.2 dB in the 77 GHz preset. That difference comes only from different Pt/G/noise; σ is the same. A trihedral "corner reflector" (the typical PointTarget use) should be 10.1 dB larger at 77 GHz than at 24 GHz. A 4.35 cm trihedral is −10.2 dBsm at 24 GHz but −0.05 dBsm at 77 GHz.

**Physics.** Plate, dihedral and trihedral σ ∝ f². Cylinder σ ∝ f. Sphere and wire ≈ f⁰.
**Fix.** σ(f) from primitives (R9). PointTarget gets `kind='sphere'|'trihedral'|'isotropic'`. **Test:** a preset switch 24→77 GHz changes the trihedral peak SNR by +10.1 ± 0.1 dB (plus the radar-equation terms) and leaves the sphere unchanged.

### S8-F3: The drone blade flash has a fixed peak σ_b: independent of material (carbon vs plastic), blade width, blade pitch, elevation and λ. Only the along-length sinc is modelled. Severity: **major**. Tags: material/RCS, 2-D/geometry
**Evidence.**
- `scene.py:366` `blade_rcs=0.005` (−23 dBsm) for every fc.
- `targets.ts:205` `bladeRcs = rcs·0.2/(nR·nB)` (0.00125 m² = −29 dBsm for the UI default `rcs: 0.05`).
- The sinc weight `signal.py:170–172`, `synth.ts:140–141` uses only `seg·û`. With a horizontal rotor the flash peak is the same for β = 0° (edge-on) and β = 80° (face-on).

`primitives.py`: the same blade 0.12×0.015 m is −17.6 dBsm edge-on (thin-wire formula) but +4.3 dBsm face-on (PEC plate, 77 GHz). That is ≈ 22 dB of elevation dependence. The face-on value is −5.8 dBsm at 24 GHz, so there is also a 10 dB frequency dependence.

`materials.py`: CFRP |Γ|² = −0.25 dB at 77 GHz (skin depth 18 µm), while a 2 mm ABS blade gives −8.1 dB (a 1.5 mm one at 60 GHz gives −26 dB, because of the slab resonance). So carbon blades flash 8–26 dB more strongly than plastic ones. The simulator cannot show this, although Enes's addendum asks for it explicitly.

The `points` blade model (`σ_b/P²` per point, `scene.py:434`) is internally consistent with `line`: a coherent sum of P points at flash gives σ_b.

**Fix.** Model the blade as a Plate primitive (length ℓ, chord w, pitch angle) with a Wire/edge term, a Material (CFRP|ABS|nylon), a polarization factor cos⁴ (wire), and β from the 3-D LOS in the rotor frame (needs G1 body attitude).
**Tests.**
- (a) At β = 0° vs 60°, the blade peak ratio follows plate/wire PO within 1 dB.
- (b) CFRP vs ABS (2 mm) at 77 GHz flash ratio 7.8 ± 0.5 dB.
- (c) The 24 vs 77 GHz face-on flash differs by 10.1 dB.

### S8-F4: Swerling 2/4 multiply every chirp by an independent random **phase**, which destroys Doppler (and micro-Doppler) coherence. Severity: **major**. Tags: material/RCS
**Evidence.** `impairments.py:42–46`: with `per_chirp` the gain is `sqrt(power)·exp(2jπ·U)` drawn per chirp; it is applied in `signal.py:164–166`.

`radarlab_checks.py` A, point target at 20 m and 5 m/s, 77 GHz preset: the peak Doppler bin holds 96.6 % of the range-bin energy for SW0/SW1 but only **4.9 % (SW2)** and **3.7 % (SW4)**. Peak-to-median drops from 49 dB to 10/8 dB. The target is spread over the whole Doppler axis.

The existing test `test_impairments.py:56–62` checks only the moments of |g|², not whether the Doppler peak survives.

**Physics.** Pulse-to-pulse Swerling decorrelation assumes frequency agility or a decorrelation time shorter than the PRI. A mm-wave FMCW frame (a few ms, one carrier) of a rigid or slowly rotating target is coherent. RCS scintillation must come from aspect change (interference between scatterers, brief R8), with a decorrelation time ≈ λ/(2·L·ω_aspect). Measured drone RCS also fits GEV/log-normal better than Rayleigh (Ezuma).

The web engine offers only SW1/3 (`web/STATUS.md`), so here py and ts differ in their behaviour.

**Fix.**
- Remove SW2/4 from coherent frames, or implement them as amplitude-only, slowly correlated fading (AR(1) with τ_c from the aspect rate).
- Long term: emergent fluctuation from composite primitives.

**Test.** For any fluctuation model, the Doppler peak of a constant-velocity point target must keep ≥ 90 % of its energy within ±1 bin.

### S8-F5: Swerling gains are drawn per **scatterer**, not per target. Severity: minor. Tags: material/RCS
**Evidence.** `swerling_gains(model, S, …)` with S = all scatterers (`signal.py:166`). The web draws one gain per scatterer in synthesis order (`synth.ts:279/308`, `engine.ts:349`).

For composite targets (car with 11 points, pedestrian with 10) each limb fades independently. The target-level σ is then a sum of independent exponentials (closer to Swerling 3/chi-square with 2·S degrees of freedom), not the selected Swerling case. The Pd curves in `metrics.pd_swerling` then do not apply to these targets.

**Fix.** Draw one gain per target (`label`), or document it. **Test:** the total σ of a 10-scatterer target under SW1 must be exponential (KS test).

### S8-F6: The car model ignores aspect, specular flashes and occlusion; the Py and TS cars differ. Severity: **major**. Tags: 2-D/geometry, material/RCS
**Evidence.**
- Python `Car` (`scene.py:226–237`): 7 fixed points (front bumper 30 %, rear bumper 20 %, 4 corners, roof). The wheels add 4 × 5 % **extra**, so Σσ = 1.2·`rcs_total` (12 m² for 10 m², check D). There are no side-panel scatterers and no visibility test: the front bumper keeps 30 % of σ when the car is seen from behind.
- TS (`targets.ts:71–89`): 9 points with different weights (side panels 4 %). It culls far-side wheels (`targets.ts:146–152`), but no body points.

Literature: side broadside 20–30+ dBsm, front/rear 10–20, oblique 5–10 dB lower (Buller 2017). The simulated car has the same mean σ from every aspect, and its range extent is wrong (rear-bumper energy seen head-on).

**Fix.** A box of plate faces (paint-over-steel), bumper dihedrals and trihedrals, glass, back-face culling, and a unified py/ts definition. **Test:** cross-engine parity of a car scene at headings 0/45/90°; a side/quarter σ ratio ≥ 15 dB; no return from back-facing faces.

### S8-F7: The web drone's rotors are all phase-synchronised and its default RCS split differs from Python. Severity: **major** (parity). Tags: material/RCS
**Evidence.**
- `targets.ts:217`: `psi = 2πb/nB + om·tm`, so there is no per-rotor random phase. Python uses `psi0` random by default (`scene.py:392`). In both engines all body and blade phase0 = 0 (`scene.py:432`, `targets.ts:209/234`).
- Check B (77 GHz, 20 m): synchronised rotors give a peak blade return of **−11.5 dBsm**; random phases give −17.4 dBsm. That is a 6 dB stronger and perfectly periodic flash train in the web engine.
- Default σ: Python body 0.057 / blade 0.005 m²; TS body 0.04 / blade 0.00125 m² (a 6 dB lower blade-to-body ratio).

**Fix.** Use a random psi0 per rotor from the target seed in TS, and shared default constants in the config schema. **Test:** a py↔ts parity test of the drone spectrogram flash-time statistics and of the default blade/body ratio.

### S8-F8: No polarization model. Severity: minor (major once dihedrals or wires exist). Tags: material/RCS, 2-D/geometry
There is no ê_tx/ê_rx in `RadarConfig` (Python) or the TS config. Fresnel TE/TM, a dihedral's co-pol null at 45° roll, the cos⁴ response of a wire/blade, the CFRP anisotropy (−0.2 vs −4 dB) and the ground Γ_h ≠ Γ_v (asphalt ψ = 10°: 0.79 vs 0.46) cannot be represented.
**Fix:** brief R6. **Test:** a dihedral at 0°/45° roll gives co-pol 22.2 dBsm vs a null.

### S8-F9: Clutter and ground carry absolute σ with no material, grazing angle or Fresnel. Severity: minor (overlaps with S6). Tags: material/RCS, 2-D/geometry
`static_clutter` (`scene.py:522–532`) draws exponential σ with `rcs_mean` in m² per point, independent of patch area, grazing angle ψ and surface material. Physical clutter is σ = σ⁰(ψ, material, f)·A_cell. The ITU ground models must not be used above 10 GHz (brief §3). The two-ray Γ(ψ) for asphalt/grass is in `materials.py`.
**Fix:** a σ⁰ model per material (e.g. asphalt/grass at 77 GHz) times the cell area, with Γ_h/Γ_v for multipath. **Test:** clutter power scales with range resolution × range (area) and with ψ.

### S8-F10: Default target RCS values are uncited and inconsistent between engines. Severity: minor. Tags: material/RCS
| target | Python default | TS default / scenes | literature (77 GHz unless noted) |
|---|---|---|---|
| pedestrian | 1.0 m² (0 dBsm, `scene.py:287`) | 0.5 (`targets.ts:46`) / 0.6 | −10 … 0 dBsm, mean ≈ −5 (Deep 2019 ray-trace −10…+5) |
| drone body | 0.057 (`scene.py:366`) | 0.04 | 25 GHz mean −12.4 … −9.6 dBsm (Ezuma), i.e. the whole drone, not the body alone |
| bird | 0.005 body + 2×0.002 wings | 0.02 total (0.8 body, 0.1 per wing) | ≈ −30 … −20 dBsm pigeon-sized; feathers ≈ transparent (|Γ|² ≈ −13 dB) |
| car | 10 m² (+20 % with wheels) | 10 / 8 | mean ≈ 10 dBsm, strongly aspect-dependent |

The bird wing scatterers carry 29 % (Py) and 20 % (TS) of the σ. Feather layers are low-ε (brief §3) and contribute much less than the body. The wing micro-Doppler comes mostly from the wing flesh near the shoulder, not from the wing tip.
**Fix:** cite each default; derive the defaults from composite primitives in G1b.

### S8-F11: Coherent random phase0 is static, so composite-target RCS statistics are not emergent. Severity: minor. Tags: material/RCS
`phase0` is a fixed random number per scatterer (`scene.py:240`, `301`, `471`). TS uses deterministic constants (`i·1.7`, `targets.ts:144`). Because σ_j does not depend on aspect, the only fluctuation source is the relative range change between points. That is right in principle (interference), but the reflection phase of each primitive (e.g. Γ ≈ −1 for metal, a ∠Γ that depends on the material, the 180° shift for even-bounce dihedrals) is missing.
**Fix:** take the complex Γ·S into the amplitude (R4). **Test:** the scintillation of a two-sphere target vs its rotation angle must match the analytic |1 + e^{j2kΔR}|².

---

## Tests audit
- `test_impairments.py:56–62` (Swerling) checks only gain statistics. It would not catch F4 or F5.
- There is no test anywhere of RCS vs aspect, frequency, material or polarization (`grep -i rcs python/tests web/tests`). The golden vectors carry `rcs` as a plain scalar per scatterer (PROJECT_BRIEF §golden schema), so they cannot catch any of F1–F3 and F6–F8.
- The line-blade sinc argument was checked and is correct: Φ = (2π/λ)·ℓ·(û_seg·û_LOS) equals the half-phase of the monostatic integral ∫exp(j2k x cos) dx over [−ℓ/2, ℓ/2] (`signal.py:171`, unnormalised sinc via `np.sinc(Φ/π)`).

## 2-D/geometry dependencies
F1, F3, F6 and F8 need the body-frame LOS including elevation and body attitude (G1). F9 needs the radar height and grazing angle (G2). The brief §5 lists these.
