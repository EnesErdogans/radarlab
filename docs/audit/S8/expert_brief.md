# S8 Expert brief: scattering, materials and RCS (requirements spec for ROADMAP G1b)

Author: audit specialist S8, 2026-11-30. Written from the literature before reading RadarLab code.
The check scripts are in `/tmp/audit/S8/` (`materials.py`, `primitives.py`, `radarlab_checks.py`), outside the repo. The numbers below come from them.

## 1. Governing equations (full 3-D, monostatic, far field)

**Complex scattering amplitude.** A target is a set of scatterers j. Each has a body-frame position p_j, an orientation and a material. The received complex amplitude of a co-located TX/RX with unit polarization vectors ê_t and ê_r is

    s(t) = Σ_j  sqrt(σ_j(k̂_j, f)) · exp(jφ_j(k̂_j,f,pol)) · exp(−j·2k·R_j(t)) · ...        (1)
    sqrt(σ_j)·e^{jφ_j} = sqrt(4π)·ê_r · S_j(k̂, f) · ê_t      (S_j: 2×2 scattering matrix, k = 2π/λ)

Here k̂_j is the incidence direction in the body frame (LOS rotated by the target attitude R_bw^T). σ_j is therefore a function **σ_j(θ_b, φ_b, f, pol, material)**, not a scalar. The RCS is σ = 4π·R²·|E_s|²/|E_i|². Composite target RCS is σ_tot = |Σ_j sqrt(σ_j)·e^{jψ_j}|². Its mean over random phases is Σσ_j. Its fluctuation comes from the interference ("emergent Swerling").

**Material → reflection.** Use the complex relative permittivity ε_r = ε' − jε'' = ε' − jσ_c/(ωε₀) (ITU-R P.2040: η = a·f^b − j·17.98·c·f^d/f, with f in GHz). Fresnel coefficients at a half-space for incidence angle θ_i measured from the normal:

    Γ_TE (⊥, "H" for ground) = (cosθ − sqrt(ε − sin²θ)) / (cosθ + sqrt(ε − sin²θ))
    Γ_TM (∥, "V" for ground) = (ε·cosθ − sqrt(ε − sin²θ)) / (ε·cosθ + sqrt(ε − sin²θ))

Thin dielectric sheet of thickness d (propeller, radome, glass, feather layer): Airy sum
Γ_slab = Γ(1−P)/(1−Γ²P), with P = exp(−2j·k₀·d·sqrt(ε − sin²θ)). It is resonant: |Γ_slab| = 0 when d = n·λ_d/2.
Conductor skin depth: δ = 1/sqrt(π f μ σ_c). For CFRP with σ_c ≈ 10⁴ S/m, δ ≈ 18 µm at 77 GHz. Any CFRP laminate is therefore electrically opaque and behaves like a (lossy) metal.

**Material-weighted primitive (PO approximation).** σ_material(θ) ≈ |Γ(θ_local, pol)|² · σ_PEC(θ). This holds for specular/flat-plate type returns. For multiple-bounce primitives (dihedral, trihedral) use the product of the Γ of each bounce. For TM there is a Brewster angle (skin ≈ 75° at 77 GHz).

**Polarization.** AWR/IWR boards use linear polarization (typically horizontal E-plane, parallel to the antenna feed). A single bounce (plate, sphere) gives S ≈ Γ·diag(1, −1) in the h/v basis: co-pol, no cross-pol. A dihedral gives an even-bounce matrix diag(−1, 1)·Γ²·...; rotated about the LOS by α it gives cross-pol ∝ sin2α. At α = 45° the co-pol return of a dihedral is **zero** for a linearly polarized single-pol radar. A trihedral is odd-bounce: behaves like a plate and is insensitive to roll. Wires and blades are polarization filters: σ ∝ cos⁴(angle between E and the wire axis).

## 2. Closed-form primitives (Knott, Shaeffer & Tuley, *Radar Cross Section* 2nd ed., Table 5.1; Balanis, *Advanced Engineering Electromagnetics* ch. 11; Skolnik *Radar Handbook* ch. 14)

| primitive | peak σ (PEC) | angular pattern | f-scaling |
|---|---|---|---|
| sphere radius a (a ≫ λ) | πa² | isotropic | f⁰ (Mie ripple for ka < 10) |
| flat plate a×b (normal along body n̂) | 4π(ab)²/λ² | cos²θ·sinc²(ka sinθ cosφ)·sinc²(kb sinθ sinφ) (PO) | f² |
| cylinder radius a, length L, broadside | 2πaL²/λ | sinc²(kL sinθ) along the axis; isotropic around it | f¹ |
| dihedral a×b (90°) | 8π(ab)²/λ² | broad (±~30–40°) in the plane ⟂ fold; plate-like sinc in the fold plane; polarization-dependent (above) | f² |
| trihedral, triangular, edge a | 4πa⁴/(3λ²) | ±~20° 3-dB half-width around the symmetry axis | f² |
| thin wire / blade edge, length L, radius a ≪ λ, broadside | πL²/[(π/2)² + ln²(λ/(1.78πa))] (Knott) | sinc²(kL·sinθ) along the length; × cos⁴ of polarization angle | ≈ f⁰ |
| straight edge length L (knife edge) | L²/π (normal incidence, per polarization coefficient) | sinc²(kL sinθ) | f⁰ |

Numbers that a correct implementation must reproduce (from `primitives.py`; dBsm at 24 / 60 / 77 GHz):

| case | 24 GHz | 60 GHz | 77 GHz |
|---|---|---|---|
| sphere a = 0.1 m | −15.03 | −15.03 | −15.03 |
| plate 0.1×0.1 m, normal | 9.06 | 17.02 | 19.19 |
| same plate, 5° off normal | −4.29 | −3.82 | −3.83 |
| cylinder a = 5 cm, L = 0.5 m, broadside | 7.98 | 11.96 | 13.05 |
| dihedral 0.1×0.1 m | 12.07 | 20.03 | 22.20 |
| trihedral a = 4.35 cm | −10.17 | −2.21 | −0.05 |
| trihedral a = 0.1 m | 4.29 | 12.25 | 14.41 |
| blade as PEC plate 0.12×0.015 m, face-on | −5.83 | 2.12 | 4.29 |
| blade as wire L = 0.12 m, a = 1 mm, edge-on | −18.4 | −17.4 | −17.6 |

The first null of a 0.1 m plate is only 2.2° off normal at 77 GHz. A drone blade of 0.12 m has its flash sinc first null at 0.93° (77 GHz) and 2.98° (24 GHz). Flat-plate-like returns are therefore **extremely aspect-sensitive at mm-wave**. A scalar σ is only right for a sphere.

## 3. Material library (εr at 24 / 60 / 77 GHz) and normal-incidence |Γ|²

| material | εr (model) | |Γ|² dB 24/60/77 | source |
|---|---|---|---|
| PEC / aluminium (σ = 3.5e7) / steel (σ = 1.4e6) | −j·σ/(ωε₀) | ≈ 0 / 0 / −0.02 | conductor |
| car paint over steel | ε_paint ≈ 3–5 − j0.2–0.5, 50–150 µm over steel | ≈ 0 to −1 dB (thin lossy layer on PEC; metallic-flake paints add ≈ 1 dB loss) | Pfeiffer et al. 2011 (automotive bumper/paint at 77 GHz, IEEE MTT) [note: value range, not a single source number] |
| bumper plastic (PP/EPDM) without metal behind | 2.3–3.0 − j0.01–0.03 | −13 … −11 (+ slab resonance) | radome literature; TI app note on bumper integration |
| ABS (drone shell, plastic propellers) | 2.6(1 − j0.006) | −12.6 (half-space); thin slab d = 1.5–3 mm: −7 … −26 dB, strongly f- and d-dependent | typical ABS datasheets/mm-wave measurements |
| CFRP, in-plane (fibre direction) | σ_c ≈ 10⁴ S/m (10³–10⁵) | −0.14 / −0.22 / −0.25 | standard CFRP conductivities; skin depth 18 µm @77 GHz |
| CFRP, E ⟂ fibres | σ_c ≈ 10–100 S/m | −2.2 / −3.6 / −4.1 | anisotropy → polarization-dependent blade flash |
| human skin (water-rich tissue) | Gabriel: 28 GHz 16.6 − j16.6, 60 GHz 8.0 − j10.9, 73 GHz 6.8 − j9.3 (interpolated: 24 GHz ≈ 19.4 − j21.6, 77 GHz ≈ 6.5 − j8.9) | −3.0 / −4.2 / −4.7 (60 GHz value = 38 %, inside the published 34–42 %) | Wu, Rappaport, Collins, arXiv:1503.05944, Table I; Gabriel 1996 |
| bird body (muscle/skin) | as skin | −3 … −5 | same |
| bird feathers (keratin + air) | ≈ 1.5–2.5 − j0.05–0.1 | ≈ −13 … −20 | effective-medium estimate; feathers are nearly transparent, the body dominates |
| concrete | ITU-R P.2040: 5.24, σ = 0.0462·f^0.7822 | −8.1 | ITU-R P.2040-3, Table 3 |
| glass | ITU-R P.2040: 6.31, σ = 0.0036·f^1.3394 | −7.3 (half-space; a window pane is a resonant slab) | ITU-R P.2040-3, Table 3 |
| asphalt | ≈ 3.0–3.5 − j0.1–0.3 (77 GHz) | ≈ −11 | automotive road-reflectivity literature (range) |
| grass / vegetation | effective 1.5–6 − j0.3–3 (dry → wet) | −19 … −7 | ITU-R P.2040 ground models are valid **only 1–10 GHz**, do not extrapolate them |

Pitfalls: (a) ITU ground models are invalid above 10 GHz. (b) A thin plastic part is a slab, not a half-space: its reflectivity oscillates with f and d (2 mm ABS: −7.1 / −8.8 / −8.1 dB; 1.5 mm: −7.5 / **−26.2** / −9.9 dB). (c) The Brewster angle for TM on skin (≈ 70–80°) and on asphalt causes large polarization differences at grazing incidence. Two-ray ground reflection at 77 GHz on asphalt: ψ = 2°: |Γ_h| = 0.95, |Γ_v| = 0.86; ψ = 10°: 0.79 vs 0.46; the phase is ≈ 180° in both cases.

**Why carbon blades flash much more strongly than plastic ones.** CFRP is opaque (skin depth ≈ 18 µm, |Γ|² ≈ −0.2 dB). An ABS/nylon blade 1.5–3 mm thick reflects only −7 to −26 dB of the incident power, depending on f·d. At equal geometry the carbon blade flash is therefore **7–26 dB stronger** (typically ≈ 8 dB at 77 GHz for a 2 mm blade). Plastic blades also partly show internal metal (none) or a moulded hub, so the body dominates. CFRP is also anisotropic (E ∥ fibres −0.2 dB, E ⟂ fibres −4 dB), so the flash depends on polarization. Semkin et al. (IEEE Access 2020, 26–40 GHz, 9 drones) report that larger carbon-fibre drones are clearly more visible than plastic/styrofoam drones.

## 4. Published measured RCS (for validation targets)

- **Small drones, 15/25 GHz** (Ezuma, Funderburk, Guvenc, compact range, 0–360° az): mean RCS at 25 GHz: Trimble zx5 −9.6 dBsm, DJI Inspire 1 −11.1, DJI Phantom 4 Pro −12.4 (15 GHz: −14.4 / −14.2 / −15.0). Below 0 dBsm at all azimuths. Strong aspect lobes. The distribution is best fitted by GEV or log-normal, **Rayleigh (Swerling 1) is the worst fit**. arXiv:1911.05926.
- **Drones, 26–40 GHz**: Semkin et al., IEEE Access 8 (2020) 48958, open database. Carbon-fibre ≫ plastic.
- **Drones and birds in flight, 24 and 94 GHz**: Rahman & Robertson, IET RSN 13(2) 2019, 300–309. RCS scales with size (optical regime), is comparable at K- and W-band, and fluctuates strongly with attitude.
- **Pedestrians, 77 GHz** (ray tracing, validated against X-band data): co-pol σ_vv, σ_hh range −10 to +5 dBsm over a stride, for front/45°/90° aspects. Cross-pol ≈ 10 dB lower. At 24 GHz the frontal aspect has the highest mean, and HH is slightly above VV. Deep et al., arXiv:1910.13706. The usual automotive planning value for an adult pedestrian at 77 GHz is ≈ −10 … 0 dBsm, with a mean near −5 dBsm.
- **Passenger cars, 28/77/94 GHz**: Buller et al., ESV 2017 paper 17-0023: returns mostly −20 … +20 dBsm. Strong specular flashes at 90°/270° (side). Weak at oblique angles. The value depends on the radar height (0.6 m vs 1.1 m, more glass at 1.1 m). Typical planning values: mean ≈ 10 dBsm, front/rear 10–20 dBsm, side broadside 20–30+ dBsm, about 5–10 dB lower at oblique quarter views.
- **Birds** (pigeon-sized): roughly −30 … −20 dBsm at X-band to W-band, dominated by the water-rich body. Wings and feathers contribute little except near broadside of the wing flesh.
- **Calibration**: corner reflectors per the trihedral formula. TI/AWR demos use 4–5 cm trihedrals, ≈ 0 dBsm at 77 GHz but ≈ −10 dBsm at 24 GHz.

## 5. What breaks in 2-D / azimuth-only geometry

1. σ(θ_b, φ_b) needs the **incidence direction in the body frame**, including elevation. Examples: drone blades seen edge-on from a low radar (≈ wire, −18 dBsm) versus face-on from below or above (plate, +4 dBsm PEC at 77 GHz): about 20 dB of elevation dependence. A car roof or bonnet seen from a mast. A ground-plane specular only appears with height.
2. Body attitude (pitch/roll of a multirotor in forward flight) rotates the blade faces relative to the LOS. With a fixed horizontal rotor plane and heading-only rotation this cannot be represented.
3. Polarization needs a 3-D field vector: the roll of a dihedral or wire relative to the antenna E-vector.
4. Occlusion and visibility (far-side car wheels, a body hiding the rear bumper) need 3-D facet normals: back-facing primitives must contribute 0.
5. Ground bounce (four-path: direct, target-ground, ground-target, ground-ground) needs height and the ground Γ_h/Γ_v(ψ). The target's RCS is then multiplied by |1 + Γ·e^{jΔ}|⁴ (up to +12 dB or deep nulls).

## 6. Requirements for G1b (testable)

R1. `Material` record {name, εr(f) model (Debye/Cole-Cole/ITU power-law or table + interpolation), σ_c, optional thickness (slab), anisotropy (σ_∥, σ_⟂), reference}. A library with the entries in §3. Both py and ts must evaluate identically (golden εr and Γ at 24/60/77 GHz, at 0°/45°/80°, for TE and TM).
R2. `fresnel(eps, θ, pol)` and `slab(eps, d, f, θ, pol)`. Test against: PEC → −1; ABS half-space 77 GHz |Γ|² = −12.60 dB; skin 60 GHz |Γ|² ∈ [34 %, 42 %]; TM Brewster dip for skin near 70–80°; asphalt ψ = 10° |Γ_h| = 0.79, |Γ_v| = 0.46 (±0.02); 1.5 mm ABS slab at 60 GHz ≈ −26 dB.
R3. Primitive classes with body-frame orientation and analytic σ(k̂_body, f, pol): Sphere, Plate, Cylinder, Dihedral, Trihedral, Wire/Edge (sinc line). Each must reproduce the table in §2 within 0.1 dB at peak, and the null positions (plate 0.1 m at 77 GHz: first null at 2.23°).
R4. The scatterer amplitude is the complex `sqrt(σ_PEC(k̂,f))·Γ_material(θ_local,pol)` (complex, keeps the reflection phase), evaluated **per chirp** (per TX slot) from the instantaneous LOS in the body frame. It is not a constant `rcs` field. Keep `rcs_scale` only as an explicit override.
R5. Back-face culling (n̂·k̂ < 0 → 0) and a simple occlusion test, so that the far-side wheels and the far bumper vanish.
R6. Polarization: radar config gets ê_tx, ê_rx (default horizontal, along the array x-axis). The primitive returns a 2×2 S-matrix. Test: dihedral at 45° roll gives a co-pol null; a trihedral does not depend on roll.
R7. Composite targets built from material-tagged primitives:
   * drone: body (ABS or CFRP box/cylinder) + arms (cylinders) + battery (metal-ish box) + blades as Plate (with the blade pitch angle) ∘ Wire-edge, material CFRP | ABS. Validation: mean RCS over 0–360° az at 25 GHz within ±3 dB of Ezuma (−12.4 dBsm P4 Pro). Carbon vs ABS blade flash difference 7–10 dB at 77 GHz.
   * pedestrian: limb cylinders + torso cylinder/ellipsoid + head sphere, skin material. Mean −10 … 0 dBsm at 77 GHz; front > side.
   * car: box faces (plates), bumper dihedrals and trihedrals, wheels, paint-over-steel and glass. Mean ≈ 10 dBsm, side specular ≥ +15 dB above the quarter-view value.
   * bird: body ellipsoid of water-rich tissue + feather wings (low |Γ|²): −30 … −20 dBsm.
R8. Statistics: Swerling-like fluctuation should come from many-scatterer interference. The imposed per-scatterer Swerling models (`swerling=2/4`) must not randomise the carrier phase chirp-to-chirp inside a coherent frame unless "frequency agility" is explicitly modelled (see findings).
R9. Frequency consistency: switching presets 24 ↔ 77 GHz must change plate/corner RCS by 20·log10(77/24) = 10.1 dB and leave a sphere unchanged, in the `physical` mode **and** in the `snr` mode (σ evaluated at fc).
R10. Golden vectors: εr, Γ, σ of every primitive at three aspects × three frequencies; one composite target per class.

## 7. References
- E. F. Knott, J. F. Shaeffer, M. T. Tuley, *Radar Cross Section*, 2nd ed., SciTech 2004 (Table 5.1, ch. 5–6).
- C. A. Balanis, *Advanced Engineering Electromagnetics*, 2nd ed., Wiley 2012, ch. 11 (PO plate/cylinder RCS); M. Skolnik, *Radar Handbook*, 3rd ed., ch. 14.
- ITU-R P.2040-3 (2023), Table 3: https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.2040-3-202308-I!!PDF-E.pdf
- T. Wu, T. S. Rappaport, C. M. Collins, "The human body and millimeter-wave wireless communication systems", arXiv:1503.05944 (skin εr Table I, 34–42 % reflection at 60 GHz): https://arxiv.org/pdf/1503.05944
- M. Ezuma, M. Funderburk, I. Guvenc, "Compact-range RCS measurements and modeling of small drones at 15 GHz and 25 GHz", arXiv:1911.05926: https://arxiv.org/pdf/1911.05926
- V. Semkin et al., "Analyzing radar cross section signatures of diverse drone models at mmWave frequencies", IEEE Access 8, 48958 (2020): https://research.dial.uclouvain.be/entities/publication/0524f22b-e6f7-4c02-9a22-b63f05832cef
- S. Rahman, D. A. Robertson, "In-flight RCS measurements of drones and birds at K-band and W-band", IET RSN 13(2) 2019: https://research-portal.st-andrews.ac.uk/en/publications/in-flight-rcs-measurements-of-drones-and-birds-at-k-band-and-w-ba/
- A. Deep et al., "Polarimetric radar cross-sections of pedestrians at automotive radar frequencies", arXiv:1910.13706: https://arxiv.org/pdf/1910.13706
- W. Buller et al., "Evaluation of 3D surrogate vehicles for automotive safety tests", ESV 2017 paper 17-0023: https://www-nrd.nhtsa.dot.gov/pdf/ESV/Proceedings/25/25ESV-000023.pdf
- Martin & Mulgrew (1990) and V. C. Chen, *The Micro-Doppler Effect in Radar* (2nd ed. 2019): line-blade sinc model.

Values marked as a "range" or an "estimate" (paint, asphalt, feathers, grass, bird RCS, car planning values) are engineering ranges from the general literature, not single cited measurements. G1b should replace them with measured tables where possible.
