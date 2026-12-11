# Projections: acceptance maps and SIDIS statistical errors

From single-particle simulations to statistical errors of the azimuthal asymmetries in four-dimensional bins, the
way the SoLID proposals did it, rebuilt on the DD4hep simulation.

## 1. Acceptance maps

```
acceptance_maps.py table*.npz --config full --species e-  -o e.npz [--root e.root]
acceptance_maps.py table*.npz --config full --species pi+ --p-loss-max 0.05 -o pip.npz
acceptance_maps.py table*.npz --config lite --species pi+ --p-loss-max 0.05 --fa-segments 4x24 -o pip_4x24.npz
```

The tables are single particles flat in p, θ, φ and along the target (`gun_events.py`, `particle_table.py`), with
the forward detector over the full azimuth; the fast mode (`SOLID_FAST=1`) is enough. A map holds the detected
fraction per arm in cells of θ (0.5°), p (0.5 GeV) and vertex z (10 cm): the collimators of the ³He target
block the two ends of the cell differently, so z is an axis. Detection is defined in [analysis.md](analysis.md);
`--p-loss-max 0.05` removes hadrons that crossed a collimator or interacted on the way.

**Segments without a new simulation.** For a forward detector in azimuthal segments the map gets an azimuth axis
(4°). Every detected particle is turned about the beam axis to every azimuth of the grid, and counts there when
its GEM hits, scintillator pad and calorimeter cell, turned by the same angle, lie in the segments. One simulation
of the full-azimuth detector thus serves every segment layout. Checked against the direct selection on the same
20 000 pions in SoLID-Lite stage 2 with 4 × 24°: share kept 0.185 against 0.179, and the map, read at the
particles' own azimuths, expects 794 detected particles where the selection finds 798.

`--root` writes the (θ, p) maps averaged over the target and the azimuth under the histogram names of the GEMC
studies (`acceptance_ThetaP_forwardangle`, `acceptance_ThetaP_largeangle`).

## 2. SIDIS projections

```
sidis_projection.py --neutron n_pip/event.root --proton p_pip/event.root --emap e.npz --hmap pip.npz \
                    --target transverse --days 48 [--lumi 1e36] [--rotations 16] -o bins.csv
```

SIDIS-RC EvGen events ([generators.md](generators.md)) on the neutron and the proton, ³He = n + 2p, are folded
with the maps (electron forward above 1 GeV or large angle above 3 GeV, hadron forward) at a vertex drawn along
the cell. Each event carries its expected counts: luminosity (³He nuclei cm⁻² s⁻¹) × time × efficiency (0.85) ×
cross section × detection probabilities. Cuts: Q² > 1 GeV², W > 2.3 GeV, W′ > 1.6 GeV, 0.3 < z < 0.7.

Bins as in the 2010 proposals: 6 in Q², 8 in z, P_hT in steps of 0.2 GeV, and x divided by statistics in each
(Q², z, P_hT) cell (`--x-counts` expected counts per x bin). In every bin the azimuthal moments are fitted
together: their information matrix is taken over the events of the bin and over the target spin directions of
the run (transverse: vertical and horizontal; longitudinal: along the beam), and the error of a neutron asymmetry
is √((M⁻¹)ᵢᵢ / N) / (P · pₙ · f), with N the ³He counts, f the neutron's share (dilution), P = 0.60, pₙ = 0.865,
and the beam polarization 0.85 for the double-spin moments. The output is one row per bin (kinematics, counts,
dilution, errors of all moments) and a summary.

**Simulated events per bin.** A bin needs `--min-mc` (25) distinct simulated events, and x is split no finer than
that allows. With a segmented forward detector most generated events miss the segments, the bins come out coarse
and their angular coverage is overestimated. `--rotations R` uses every event R times, turned about the beam axis
in steps of 360°/R from a random start, each copy with 1/R of the cross section: the unpolarized cross section does
not depend on the azimuth, so the copies are a larger sample of it, and the target spin directions, fixed in the
hall, see each event at R azimuths. Copies of one event count once towards `--min-mc`. With R = 16 the full SoLID
and the Lite layouts reach comparable binning (π⁺, 11 GeV, transverse: 1511 bins full SoLID, 1279 for 2 × 96°, 885
for 4 × 24°, against 1349, 595 and 141 without), and the figure of merit of the 4 × 24° layout drops by a third:
narrow bins see a narrower range of angles. Memory about 2 GB at R = 16.

Not included: particle identification, tracking efficiency, background subtraction, radiative unfolding and
systematic uncertainties.
