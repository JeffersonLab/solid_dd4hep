# SoLID-Lite against the full SoLID: simulation summary for the 2027 jeopardy updates

December 2026. Experiments: E12-10-006 and E12-11-007 (SIDIS on transversely and longitudinally polarized ³He,
one run group) and E12-12-006 (J/ψ near threshold). Acceptance-level results from this repository's simulation
with Monte Carlo truth: no reconstruction, no particle identification; statistical errors only, except in the
impact study.

## Summary

- **The simulation reproduces GEMC's acceptance** of the full SoLID within 2 % for electrons; pions are 6–7 % lower
  forward, from material GEMC did not have (section 2).
- **The solenoid turns tracks out of narrow segments.** Between the first forward GEM plane and the calorimeter a
  track turns by 3°–27° in azimuth, so a forward detector in 24° segments loses most particles below 2 GeV. Two
  wide segments keep more than four narrow ones of the same area (section 3).
- **SIDIS, beam time for the full SoLID's statistical errors, with Lite at four times the luminosity**: 0.4 with
  the Lite forward detector over the full azimuth, 1.4–1.5 with 2 × 96°, 1.8–2.0 with 4 × 48°, 6–7 with 2 × 48°
  and 10–13 with the 4 × 24° layout as drawn (section 4). Only the first three keep the approved beam time within
  a factor of two; with the drawn layout the approved run's errors would be 3.2–3.7 times larger.
- **Impact on today's global fit (JAM3D-22)**: the tensor charges improve 1.6–2.7-fold in every layout, limited by
  the fit rather than by the data; the Sivers d-quark function improves 9- to 16-fold and follows the statistics
  (section 5).
- **J/ψ**: Lite stage 1 with 4 × 24° at twice the luminosity records 58 % of the full SoLID's e⁺e⁻p events (beam
  time × 1.7), but only 31 % below 9.4 GeV, where the threshold physics is (section 6).
- **The polarized ³He target needs one correction coil** in the full SoLID and in stage 2; stage 1 cannot serve it
  (section 7).
- **At four times the luminosity the scintillator pads, not the GEMs, limit Lite** (section 8).

## 1. What was simulated

| configuration | in this repository | used for |
|---|---|---|
| full SoLID | `solid_SIDIS_He3.xml`, `solid_JPsi.xml` | reference |
| SoLID-Lite types: one CO₂ Cherenkov, scintillator pads for time of flight, GEM planes and calorimeter of the October 2026 workshop option | [lite_options.md](lite_options.md) | both |
| SoLID-Lite stage 2: CLEO-II iron with front piece and endcap (provisional), forward detector over the full azimuth | `solid_SIDIS_He3_lite.xml` (`bin/solid_lite_config --experiment SIDIS_He3 --iron stage2 --fa full`) | SIDIS |
| SoLID-Lite stage 1: CLEO-II iron as built, forward detector over the full azimuth | `bin/solid_lite_config --experiment JPsi --iron stage1 --fa full` | J/ψ |

Forward layouts in azimuthal segments are applied to the full-azimuth simulation as a selection on the detector
elements each particle hit, so every layout comes from the same events ([projections.md](projections.md)). The
layouts compared, with their share of the azimuth: 4 × 24° at 42°, 138°, 222°, 318° (the workshop option, 0.27),
2 × 48° at 42° and 222° (same area), 4 × 48° and 2 × 96° (0.53), and the full azimuth.

Samples:

- single particles flat in p, θ, φ and along the 40 cm cell, fast mode: 1.0–1.3 × 10⁵ each of e⁻, π⁺ and π⁻
  in the full SoLID and in Lite stage 2, for the acceptance maps;
- SIDIS-RC EvGen (Byer et al., CPC 287 (2023) 108702) on the neutron (with our isospin patch) and the proton,
  π⁺ and π⁻, at 11 and 8.8 GeV, 10⁵ events each; ³He = n + 2p;
- 3 × 10⁴ lAger J/ψ → e⁺e⁻ events at 11 GeV in the J/ψ configurations;
- 10⁷ beam electrons on the ³He target with all physics, for rates.

Detected means: 4 of 5 forward (3 of 4 large-angle) GEM planes, the particle's own scintillator-pad hit, and 5 MeV
in the calorimeter ([analysis.md](analysis.md)). Hadrons must lose less than 50 MeV before the calorimeter, which
removes those that crossed a collimator.

## 2. The simulation reproduces GEMC

| | forward arm | large-angle arm |
|---|---|---|
| electron edges, this simulation / GEMC 2017 | 8.2°–15.2° / 8.2°–15.1° | 16.8°–24.9° / 16.7°–24.7° |
| electron plateau, difference to GEMC | −1.8 % | +0.1 % |
| pion plateau, π⁺ / π⁻ | −6 % / −7 % | +1 % / −1 % |

The forward pion deficit is real: about one pion in ten interacts in material between the target and the forward
pads that GEMC's geometry did not have.

## 3. Segments keep less than their share

The solenoid turns a track in azimuth between the first forward GEM plane and the calorimeter: 27° at 0.5–1 GeV,
9° at 2–3 GeV, 3° at 6–8 GeV, in opposite senses for the two charges. A 24° segment therefore loses most
low-momentum particles of either charge.

![share of the forward acceptance kept by segments](images/jeopardy_2027/segment_share.png)

- 4 × 24° keeps 0.01–0.2 of the full-azimuth acceptance below 2 GeV, against an area share of 0.27.
- **Fewer, wider segments are better at the same area**: 2 × 48° records 1.8 times the e π⁺ coincidences of
  4 × 24°, and 2 × 96° 1.35 times those of 4 × 48°. At equal luminosity the Lite layouts record 0.75 (full
  azimuth), 0.22 (2 × 96°), 0.16 (4 × 48°), 0.058 (2 × 48°) and 0.033 (4 × 24°) of the full SoLID's.
- Turning the downstream segments to follow one charge loses the other.

## 4. SIDIS on ³He: rates and statistical errors

SIDIS events on the neutron and the proton (³He = n + 2p) folded with the acceptance maps of the electron (forward
above 1 GeV, large angle above 3 GeV) and the pion (forward), each event used at 16 azimuths
([projections.md](projections.md)). Bins of the 2010 proposals: 6 in Q², 8 in z (0.3–0.7), P_hT in 0.2 GeV steps,
up to 12 in x. Run plan of the approved experiments: transverse target 48 days at 11 GeV and 21 days at 8.8 GeV
(E12-10-006), longitudinal 22.5 and 9.5 days (E12-11-007); target polarization 0.60, efficiency 0.85. The full
SoLID at 10³⁶ ³He cm⁻² s⁻¹ (15 µA), every Lite layout at 4 × 10³⁶.

**Statistical power** below is Σ 1/σ² over all bins, both pion charges and both energies, relative to the full SoLID:
the inverse of the beam time each configuration needs for the full SoLID's errors.

| configuration | luminosity | e π⁺ / e π⁻ rate, 11 GeV | bins, π⁺ 11 GeV | transverse: Sivers, Collins | longitudinal: A_UL sin φ_h, A_LL | beam time for the full-SoLID errors | errors in the approved time |
|---|---|---|---|---|---|---|---|
| full SoLID | 10³⁶ | 2.6 / 1.7 kHz | 1511 | 1, 1 | 1, 1 | 1 | 1 |
| Lite, full azimuth | 4 × 10³⁶ | 7.8 / 5.1 kHz | 1332 | 2.4, 2.5 | 2.8, 2.7 | 0.4 | 0.6 |
| Lite, 2 × 96° | 4 × 10³⁶ | 2.3 / 1.6 kHz | 1279 | 0.67, 0.70 | 0.70, 0.71 | 1.4–1.5 | 1.2 |
| Lite, 4 × 48° | 4 × 10³⁶ | 1.7 / 1.1 kHz | 1241 | 0.53, 0.51 | 0.53, 0.54 | 1.8–2.0 | 1.4 |
| Lite, 2 × 48° | 4 × 10³⁶ | 0.60 / 0.43 kHz | 997 | 0.16, 0.16 | 0.15, 0.16 | 6.2–6.8 | 2.5–2.6 |
| Lite, 4 × 24° (as drawn) | 4 × 10³⁶ | 0.34 / 0.23 kHz | 885 | 0.092, 0.075 | 0.089, 0.098 | 10–13 | 3.2–3.7 |

![beam time for the full-SoLID statistical precision](images/jeopardy_2027/performance.png)

- **At four times the luminosity, a Lite forward detector with half the azimuth in two wide segments (2 × 96°)
  comes within 1.5 of the approved beam time** (errors 1.2 times larger in the approved time); four 48° segments
  need about twice the time. The layout as drawn, 4 × 24°, needs 10–13 times the approved beam time; in the
  approved time its errors are 3.2–3.7 times larger. With the forward detector over the full azimuth Lite needs 0.4
  of the time.
- At equal luminosity every Lite factor is four times larger: the case for Lite rests on the luminosity, which
  section 8 limits by the scintillator pads.
- **Two wide segments beat four narrow ones at the same area**: 1.6–2.1 times the statistical power at 0.27 of the
  azimuth (2 × 48° against 4 × 24°), 1.3–1.4 times at 0.53 (2 × 96° against 4 × 48°).
- The four-dimensional binning costs the segmented layouts more than their counts. 4 × 24° at 4 × 10³⁶ records
  0.13 of the full SoLID's e π⁺ coincidences but has 0.08–0.10 of its statistical power: in a narrow bin the
  segments see a narrow range of φ_h and φ_S, and the moments correlate. Coarser bins recover part of this at the
  cost of kinematic resolution.
- The neutron's share of the coincidences, 0.26 for π⁺ and 0.34 for π⁻, does not depend on the layout.
- The full SoLID's e π⁺ rate, 2.6 kHz at 11 GeV, is 1.6 times the 1.66 kHz of the 2010 proposal (different
  generator, cuts and acceptance; the luminosity is counted in ³He nuclei here).

![statistical errors against x](images/jeopardy_2027/sidis_errors_x.png)

## 5. Impact on transversity, the tensor charges and the Sivers function

Every one of the 465 replicas of the JAM3D-22 global fit (Gamberg et al., PRD 106 (2022) 034014; it includes the
lattice value of g_T and the earlier JLab ³He data) predicts the neutron Sivers and Collins asymmetries in every
transverse-target bin inside the fit's region (0.2 < z < 0.6, Q² > 1.63 GeV², 0.2 < P_hT < 0.9 GeV). Pseudo-data
at the mean prediction with the projected statistical errors, 6 % relative and 0.002 absolute systematic errors,
11 and 8.8 GeV, π⁺ and π⁻; linear Gaussian update in the space of the replicas. Error now and with the data
(×N: the error shrinks N-fold; transversity and Sivers: median over 0.1 < x < 0.6):

| | δu (now ± 0.105) | δd (± 0.112) | g_T = δu − δd (± 0.050) | transversity d | Sivers u | Sivers d |
|---|---|---|---|---|---|---|
| full SoLID | ± 0.055 (×1.9) | ± 0.042 (×2.7) | ± 0.038 (×1.3) | ×2.1 | ×5.3 | ×16 |
| Lite, full azimuth | ± 0.055 (×1.9) | ± 0.042 (×2.7) | ± 0.038 (×1.3) | ×2.1 | ×5.0 | ×14 |
| Lite, 2 × 96° | ± 0.058 (×1.8) | ± 0.046 (×2.5) | ± 0.039 (×1.3) | ×1.9 | ×4.3 | ×11 |
| Lite, 4 × 48° | ± 0.059 (×1.8) | ± 0.047 (×2.4) | ± 0.040 (×1.3) | ×1.8 | ×4.1 | ×11 |
| Lite, 2 × 48° | ± 0.066 (×1.6) | ± 0.061 (×1.8) | ± 0.043 (×1.2) | ×1.6 | ×3.5 | ×8.8 |
| Lite, 4 × 24° | ± 0.065 (×1.6) | ± 0.059 (×1.9) | ± 0.043 (×1.2) | ×1.6 | ×3.4 | ×8.6 |

![impact on JAM3D-22](images/jeopardy_2027/impact_jam3d.png)

- **The Sivers function follows the statistics**: the d-quark error shrinks 9- to 16-fold, the u-quark error 3- to
  5-fold, and the layouts rank as in section 4.
- **The tensor charges improve 1.6–2.7-fold in every layout and saturate**: Lite at full azimuth, with 2.4 times
  the full SoLID's statistical power, gives the same; statistics alone (no systematic errors) give ×2.0 and ×2.7.
  In this fit they are limited by what neutron data cannot fix: the Collins fragmentation function, which
  multiplies transversity in every Collins asymmetry, and the extrapolation outside the measured x range. The
  isovector g_T is already held by the lattice value inside the fit.
- **Without lattice input** (JAM3D-22 refitted without g_T from the lattice, published as tables of transversity
  and of the Collins function, 229 replicas; Collins asymmetries only): g_T = 0.71 ± 0.18 now; ± 0.094 with the
  full SoLID (×1.9), ± 0.100 with Lite 2 × 96° (×1.8), ± 0.112 with Lite 4 × 24° (×1.6). δd: ± 0.114 now, ± 0.048,
  ± 0.055, ± 0.068. SoLID would determine g_T to about 13 % from the world's SIDIS data alone: a test of the
  lattice (2 %) at the level of today's distance between phenomenology and lattice.
- These factors are much smaller than those of the 2022 update (×8 for δu and ×33 for δd, statistics only), which
  used the 2016 Kang-Prokudin-Sun-Yuan fit to the data of 2015 without lattice input. Since then COMPASS deuteron
  data, the lattice and the Soffer bound have entered the global fits. The impact depends on the fit's
  parametrization; a refit with SoLID pseudo-data in the fitters' own frameworks would settle it.

## 6. J/ψ in Lite stage 1

3-fold (e⁺e⁻ p) and 4-fold (with the scattered electron) acceptance relative to the full SoLID, and counts in
50 days (efficiency 0.85; full SoLID at 10³⁷, Lite at 2 × 10³⁷ cm⁻² s⁻¹; lAger's cross-section model):

| | 3-fold, ratio | 4-fold, ratio | 3-fold counts | below 9.4 GeV | \|t\| 2.5–4.5 GeV² | 4-fold counts |
|---|---|---|---|---|---|---|
| full SoLID | 1 | 1 | 6.9 × 10⁵ | 1.0 × 10⁵ | 5.3 × 10⁴ | 3.4 × 10⁴ |
| Lite, full azimuth | 0.66 | 0.60 | 9.2 × 10⁵ | 1.5 × 10⁵ | 8.0 × 10⁴ | 4.1 × 10⁴ |
| Lite, 4 × 24° | 0.29 | 0.11 | 4.0 × 10⁵ | 3.2 × 10⁴ | 5.8 × 10⁴ | 7.8 × 10³ |
| Lite, 2 × 48° | 0.30 | 0.11 | 4.2 × 10⁵ | 3.7 × 10⁴ | 5.8 × 10⁴ | 7.8 × 10³ |
| Lite, large angle only | 0.21 | 0.06 | 2.9 × 10⁵ | 1.1 × 10⁴ | 5.4 × 10⁴ | 4.0 × 10³ |

- The full-SoLID total agrees with the 2022 projection (8.0 × 10⁵).
- **The threshold region is what the forward segments buy.** Below 9.4 GeV the 4 × 24° layout keeps 15–17 % of
  the full acceptance; with the large angle alone nothing is left below 9 GeV. High |t| survives in every layout.
- For J/ψ the layout matters little (energetic particles turn little); the forward area counts.

## 7. Field at the polarized ³He target

The cell sits 3.5 m upstream of the coil centre. Without a correction coil (2D field, open boundary) it sees up to
48 G and 1.6 G/cm in the full SoLID, 36 G and 1.4 G/cm with the stage-2 iron, and 960 G with the stage-1 iron. One
copper correction coil of 5–12 kA-turns brings the full SoLID and stage 2 to ≤ 2.5–4.9 G and 54–69 mG/cm, the
pre-CDR level, without changing the field elsewhere ([magnet_field/README.md](../magnet_field/README.md)). Stage 1
cannot serve polarized ³He.

## 8. Background rates

10⁷ beam electrons on ³He, at 15 µA (10³⁶ ³He cm⁻² s⁻¹), thresholds 26 eV in a gas gap, half a MIP in the pads:

| | full SoLID | Lite stage 2 |
|---|---|---|
| GEM, highest rate | 1.15 MHz/cm² (plane 2, direct Møller electrons) | 0.10 MHz/cm² (forward plane 4) |
| forward scintillator pads, per pad | 3.4–5.0 MHz, occupancy 0.17–0.25 in 50 ns | 2.2–6.7 MHz, 0.11–0.34 in 50 ns |

- The Lite GEM planes start at larger radius and see a tenth of the full SoLID's hottest rate: at four times the
  luminosity they stay below the full SoLID at nominal. **The GEMs do not limit Lite; the scintillator pads do**
  (occupancy up to 1.4 in 50 ns at 4 × 10³⁶), which the pad segmentation and timing window of the Lite design
  have to address.
- About a third of the hits start in the beryllium windows of the beam line, a third in the ³He gas, a fifth in
  the glass cell (`scripts/analysis/rate_sources.py`).

## 9. Limits

- Acceptance and statistics only: no tracking efficiency, particle identification, trigger, background
  subtraction, radiative unfolding or systematic errors beyond those stated.
- Geometry is provisional: stage-2 iron and field, GEM plane positions, the re-used calorimeter is not modelled
  (the full-SoLID shashlik geometry stands in).
- The Lite luminosity of 4 × 10³⁶ (SIDIS) and 2 × 10³⁷ (J/ψ) is an assumption; section 8 says the pads, not the
  GEMs, would set it.
- The impact study is a linear update of today's fit and depends on its parametrization; a refit with pseudo-data
  in the fitters' own frameworks would settle it.
- Generators: one SIDIS model with isospin-rotated neutron structure functions; one J/ψ cross-section model.

## 10. How the numbers were made

| step | tool |
|---|---|
| single particles, particle tables | `scripts/analysis/gun_events.py`, `particle_table.py` ([analysis.md](analysis.md)) |
| acceptance maps, segments | `scripts/analysis/acceptance_maps.py` ([projections.md](projections.md)) |
| SIDIS events | SIDIS-RC EvGen in the `solid_xl` image, `scripts/generators/sidisgen2hepmc.py` ([generators.md](generators.md)) |
| bins and statistical errors | `scripts/analysis/sidis_projection.py` |
| rates | `scripts/analysis/rates.py`, `rate_sources.py` |
| impact | JAM3D-22 replicas (Gamberg et al., PRD 106 (2022) 034014), linear Gaussian update; scripts outside this repository |
