#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
"""Acceptance maps from particle tables of single particles (python/solid_ana/maps.py).

usage:
    acceptance_maps.py TABLE.npz [...] --config full|lite --species e-|pi+|pi-|... -o MAP.npz
                       [--fa-segments none|4x24|C1,C2,..:WIDTH] [--la-segments ...] [--p-loss-max GEV]
                       [--root MAP.root] [--title TEXT]

The tables come from gun_events.py / particle_table.py with the detector over the full azimuth. Segments are
applied by turning the detected particles (maps.py). --p-loss-max (GeV) asks that the particle reaches the
calorimeter front having lost less than that (0.05 for hadrons: pions through the target collimators are
removed). --root also writes the (theta, p) maps in the histogram names of the GEMC acceptance studies.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))

from solid_ana import maps  # noqa: E402
from solid_ana.accept import FOUR_BY_24, Segments, arms  # noqa: E402
from solid_ana.table import concat_tables, load_table  # noqa: E402

PDG = {"e-": 11, "e+": -11, "pi+": 211, "pi-": -211, "K+": 321, "K-": -321, "p": 2212, "mu-": 13, "mu+": -13}


def segments(text):
    if text in ("none", "", None):
        return None
    if text == "4x24":
        return FOUR_BY_24
    centres, width = text.split(":")
    return Segments(tuple(float(c) for c in centres.split(",")), float(width))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tables", nargs="+")
    ap.add_argument("--config", required=True, choices=("full", "lite"))
    ap.add_argument("--species", required=True, choices=sorted(PDG))
    ap.add_argument("--fa-segments", default="none")
    ap.add_argument("--la-segments", default="none")
    ap.add_argument("--p-loss-max", type=float, default=0.0)
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--root")
    ap.add_argument("--title", default="")
    a = ap.parse_args()
    tabs = [load_table(f)[0] for f in a.tables]
    t = tabs[0] if len(tabs) == 1 else concat_tables(tabs)
    sel = t["pdg"] == PDG[a.species]
    t = {k: v[sel] for k, v in t.items()}
    fa, la = arms(a.config)
    edges = maps.default_edges(a.species)
    m = maps.build(t, {"forward": fa, "large": la}, edges,
                   {"forward": segments(a.fa_segments), "large": segments(a.la_segments)}, p_loss_max=a.p_loss_max)
    meta = {"species": a.species, "config": a.config, "fa_segments": a.fa_segments, "la_segments": a.la_segments,
            "p_loss_max": a.p_loss_max, "particles": int(sel.sum()), "tables": a.tables, "title": a.title}
    maps.save(a.output, m, meta)
    gen = m["generated"]
    for arm in ("forward", "large"):
        acc = m[arm] if m[arm].ndim == 3 else np.nanmean(m[arm], axis=3)
        tot = np.nansum(np.nan_to_num(acc) * gen) / gen.sum()
        print("%-8s detected fraction of the generated %s: %.4f" % (arm, a.species, tot))
    print("%d particles, %.0f per (theta, p, z) cell on average; wrote %s" % (sel.sum(), gen.mean(), a.output))
    if a.root:
        maps.write_gemc_root(a.root, m, a.title)
        print("wrote", a.root)
    return 0


if __name__ == "__main__":
    sys.exit(main())
