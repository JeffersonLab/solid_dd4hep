#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
"""Statistical projections for SIDIS on polarized 3He in four-dimensional bins (x, Q2, z, PhT).

usage:
    sidis_projection.py --neutron N.root [...] --proton P.root [...] --emap E.npz --hmap H.npz
                        --target transverse|longitudinal --days D [--lumi 1e36] [options] -o BINS.csv

Events: SIDIS-RC EvGen files (event.root with momenta) for the neutron and the proton, one hadron, one beam energy.
3He is one neutron and two protons: neutron events count once, proton events twice. Each event is folded with
the acceptance maps (acceptance_maps.py) of the electron (forward or large angle) and of the hadron (forward), at
a vertex drawn along the cell, and carries its expected number of counts:

    n = luminosity x time x efficiency x cross section x P(electron detected) x P(hadron detected)

with the luminosity in 3He nuclei per cm2 and second (15 uA on a 40 cm cell at 10 amg is 1e36).

Bins (the binning of the 2010 proposals): 6 bins in Q2, 8 in z from 0.3 to 0.7, PhT in steps of 0.2 GeV, and in
each (Q2, z, PhT) cell x is divided by statistics: as many bins as the cell has --x-counts expected counts, at most
--x-max, with equal counts. Bins with fewer than --min-counts counts are dropped.

Statistical errors of the neutron asymmetries: in every bin the azimuthal moments are fitted together; the
information matrix M = <f_i f_j> is taken over the events of the bin with their expected counts, and over the
target spin directions of the run (transverse: vertical and horizontal, equal time; longitudinal: along the
beam), so the error of moment i is

    dA_i = sqrt((M^-1)_ii / N) / (P_target x p_n x f [x P_beam])

with N the 3He counts, f the neutron's share of them (dilution), p_n = 0.865 the neutron's effective polarization
in 3He, P_beam for the double-spin moments. Moments: transverse target, single spin: Sivers sin(h-S), Collins
sin(h+S), pretzelosity sin(3h-S), sin(S), sin(2h-S); double spin: cos(h-S), cos(S), cos(2h-S). Longitudinal
target: sin(2h), sin(h); double spin: 1, cos(h).

Cuts: Q2 > 1 GeV2, W > 2.3 GeV, W' > 1.6 GeV, 0.3 < z < 0.7, electron above --pe-fa (forward) or --pe-la (large
angle) GeV, PhT below the last PhT edge.
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))

from solid_ana import maps, sidis  # noqa: E402

UT = (("Sivers", lambda h, s: np.sin(h - s)), ("Collins", lambda h, s: np.sin(h + s)),
      ("pretzelosity", lambda h, s: np.sin(3 * h - s)), ("sinS", lambda h, s: np.sin(s)), ("sin2hmS", lambda h, s: np.sin(2 * h - s)))
LT = (("LT_cos_hmS", lambda h, s: np.cos(h - s)), ("LT_cosS", lambda h, s: np.cos(s)), ("LT_cos2hmS", lambda h, s: np.cos(2 * h - s)))
UL = (("UL_sin2h", lambda h, s: np.sin(2 * h)), ("UL_sinh", lambda h, s: np.sin(h)))
LL = (("LL_const", lambda h, s: np.ones_like(h)), ("LL_cosh", lambda h, s: np.cos(h)))


def edges(text):
    if ":" in text:
        lo, hi, st = (float(v) for v in text.split(":"))
        return lo + st * np.arange(int(round((hi - lo) / st)) + 1)
    return np.array([float(v) for v in text.split(",")])


def rotate(ev, R, rng):
    """every event R times, turned about the beam axis by 2 pi / R steps from a random start; each copy carries
    1/R of the cross section. The unpolarized cross section does not depend on the azimuth, so the copies are a
    larger sample of it: more simulated events per bin where segments accept a small part of the azimuth."""
    n = len(ev["sigma_nb"])
    a = (rng.uniform(0.0, 2.0 * np.pi, n)[None, :] + 2.0 * np.pi * np.arange(R)[:, None] / R).ravel()
    c, s = np.cos(a), np.sin(a)
    out = dict(ev)
    for k in ("k1", "k2", "ph"):
        v = np.tile(ev[k], (R, 1))
        x, y = v[:, 0].copy(), v[:, 1].copy()
        v[:, 0], v[:, 1] = c * x - s * y, s * x + c * y
        out[k] = v
    out["type"] = np.tile(ev["type"], R)
    out["sigma_nb"] = np.tile(ev["sigma_nb"], R) / R
    return out


def load_events(files, scale, rng, args, emap, hmap):
    out = []
    for f in files:
        ev = sidis.read(f)
        n0 = len(ev["sigma_nb"])
        uid = np.arange(n0) + args._uid      # simulated event of each entry (rotated copies share it)
        args._uid += n0
        if args.rotations > 1:
            ev = rotate(ev, args.rotations, rng)
            uid = np.tile(uid, args.rotations)
        kin = sidis.kinematics(ev)
        n = len(ev["sigma_nb"])
        z_v = rng.uniform(args.zmin, args.zmax, n)
        te, pe, fe = sidis.theta_p_phi(ev["k2"])
        th, phh, fh = sidis.theta_p_phi(ev["ph"])
        pfa = maps.lookup(emap, "forward", te, pe, z_v, fe) * (pe > args.pe_fa)
        pla = maps.lookup(emap, "large", te, pe, z_v, fe) * (pe > args.pe_la)
        p_e = np.clip(pfa + pla, 0, 1)
        p_h = maps.lookup(hmap, "forward", th, phh, z_v, fh)
        counts = (args.lumi * args.days * 86400.0 * args.eff * ev["sigma_nb"] * 1e-33 * scale / len(files)) * p_e * p_h
        cut = ((kin["Q2"] > 1.0) & (kin["W"] > 2.3) & (kin["Wp"] > 1.6) & (kin["z"] > 0.3) & (kin["z"] < 0.7))
        out.append({"ev": ev, "kin": kin, "counts": np.where(cut, counts, 0.0), "neutron": ev["target"] == "n", "uid": uid,
                    "beam_energy": ev["beam_energy"], "hadron": ev["hadron"]})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--neutron", nargs="+", required=True)
    ap.add_argument("--proton", nargs="+", required=True)
    ap.add_argument("--emap", required=True)
    ap.add_argument("--hmap", required=True)
    ap.add_argument("--target", required=True, choices=("transverse", "longitudinal"))
    ap.add_argument("--days", type=float, required=True)
    ap.add_argument("--lumi", type=float, default=1.0e36, help="3He nuclei per cm2 per s (default 1e36)")
    ap.add_argument("--eff", type=float, default=0.85, help="overall efficiency (default 0.85, the proposals')")
    ap.add_argument("--pol", type=float, default=0.60, help="3He polarization (default 0.60)")
    ap.add_argument("--pn", type=float, default=0.865, help="effective neutron polarization in 3He (default 0.865)")
    ap.add_argument("--pbeam", type=float, default=0.85)
    ap.add_argument("--pe-fa", type=float, default=1.0, help="electron momentum threshold, forward (GeV)")
    ap.add_argument("--pe-la", type=float, default=3.0, help="electron momentum threshold, large angle (GeV)")
    ap.add_argument("--zmin", type=float, default=-370.0)
    ap.add_argument("--zmax", type=float, default=-330.0)
    ap.add_argument("--q2-edges", default="1,1.5,2,2.5,3.5,5,8")
    ap.add_argument("--z-edges", default="0.3:0.7:0.05")
    ap.add_argument("--pt-edges", default="0:1.6:0.2")
    ap.add_argument("--x-counts", type=float, default=2.0e5, help="expected counts per x bin (default 2e5)")
    ap.add_argument("--x-max", type=int, default=12)
    ap.add_argument("--min-counts", type=float, default=1.0e3)
    ap.add_argument("--min-mc", type=int, default=25, help="fewest simulated events per bin, rotated copies counted once (default 25)")
    ap.add_argument("--rotations", type=int, default=1,
                    help="use every event this many times, turned about the beam axis (default 1; see rotate())")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--label", default="")
    ap.add_argument("-o", "--output", required=True)
    a = ap.parse_args()

    rng = np.random.default_rng(a.seed)
    a._uid = 0
    emap, hmap = maps.load(a.emap), maps.load(a.hmap)
    parts = load_events(a.neutron, 1.0, rng, a, emap, hmap) + load_events(a.proton, 2.0, rng, a, emap, hmap)
    cat = lambda k: np.concatenate([p["kin"][k] for p in parts])
    x, Q2, z, pt = cat("x"), cat("Q2"), cat("z"), cat("PhT")
    counts = np.concatenate([p["counts"] for p in parts])
    is_n = np.concatenate([np.full(len(p["counts"]), p["neutron"]) for p in parts])
    uid = np.concatenate([p["uid"] for p in parts])
    nsim = lambda idx: len(np.unique(uid[idx]))   # distinct simulated events
    k1 = np.concatenate([p["ev"]["k1"] for p in parts]); k2 = np.concatenate([p["ev"]["k2"] for p in parts])
    ph = np.concatenate([p["ev"]["ph"] for p in parts])
    allev = {"k1": k1, "k2": k2, "ph": ph}
    if a.target == "transverse":
        spins = ((0.0, 1.0, 0.0), (1.0, 0.0, 0.0))
        groups = (("UT", UT, a.pol * a.pn), ("LT", LT, a.pol * a.pn * a.pbeam))
    else:
        spins = ((0.0, 0.0, 1.0),)
        groups = (("UL", UL, a.pol * a.pn), ("LL", LL, a.pol * a.pn * a.pbeam))
    ang = [sidis.angles(allev, s) for s in spins]

    qe, ze, te = edges(a.q2_edges), edges(a.z_edges), edges(a.pt_edges)
    iq, iz, it = np.digitize(Q2, qe) - 1, np.digitize(z, ze) - 1, np.digitize(pt, te) - 1
    ok = (counts > 0) & (iq >= 0) & (iq < len(qe) - 1) & (iz >= 0) & (iz < len(ze) - 1) & (it >= 0) & (it < len(te) - 1)
    rows = []
    for cq in range(len(qe) - 1):
        for cz in range(len(ze) - 1):
            for ct in range(len(te) - 1):
                sel = np.nonzero(ok & (iq == cq) & (iz == cz) & (it == ct))[0]
                if nsim(sel) < a.min_mc:
                    continue
                ncell = counts[sel].sum()
                nx = int(np.clip(np.floor(ncell / a.x_counts), 1, a.x_max))
                nx = max(1, min(nx, nsim(sel) // a.min_mc))
                order = sel[np.argsort(x[sel])]
                cum = np.cumsum(counts[order]) / ncell
                cuts = np.searchsorted(cum, np.arange(1, nx) / nx)
                for b, idx in enumerate(np.split(order, cuts)):
                    if nsim(idx) < a.min_mc:
                        continue
                    w = counts[idx]
                    N = w.sum()
                    if N < a.min_counts:
                        continue
                    f = w[is_n[idx]].sum() / N
                    row = {"E": parts[0]["beam_energy"], "hadron": parts[0]["hadron"], "iQ2": cq, "iz": cz, "iPhT": ct, "ix": b,
                           "x_lo": float(x[idx].min()), "x_hi": float(x[idx].max()), "x": float(np.average(x[idx], weights=w)),
                           "Q2": float(np.average(Q2[idx], weights=w)), "z": float(np.average(z[idx], weights=w)),
                           "PhT": float(np.average(pt[idx], weights=w)), "counts": float(N), "dilution": float(f), "mc": nsim(idx)}
                    for gname, funcs, P in groups:
                        M = 0.0
                        for phih, phis in ang:
                            F = np.stack([fn(phih[idx], phis[idx]) for _, fn in funcs], axis=1)
                            M = M + (F * w[:, None]).T @ F / N / len(ang)
                        try:
                            V = np.linalg.inv(M)
                            for k, (name, _) in enumerate(funcs):
                                row["d" + name] = float(np.sqrt(V[k, k] / N) / (P * f))
                        except np.linalg.LinAlgError:
                            for name, _ in funcs:
                                row["d" + name] = float("nan")
                    rows.append(row)
    with open(a.output, "w", newline="") as fo:
        wr = csv.DictWriter(fo, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    total = counts[ok].sum()
    fN = counts[ok & is_n].sum() / max(total, 1)
    summary = {"label": a.label, "bins": len(rows), "counts": float(total), "dilution": float(fN),
               "rate_Hz": float(total / (a.days * 86400.0)), "days": a.days, "lumi": a.lumi, "target": a.target}
    print("%s: %d bins, %.3g counts (%.0f Hz after efficiency), neutron share %.3f" % (a.label or a.output, len(rows), total, summary["rate_Hz"], fN))
    for gname, funcs, P in groups:
        for name, _ in funcs:
            d = np.array([r["d" + name] for r in rows])
            d = d[np.isfinite(d)]
            summary["median_d" + name] = float(np.median(d))
            summary["fom_" + name] = float((1.0 / d ** 2).sum())
            print("   %-14s median error %.4f, sum of 1/error^2 %.3g" % (name, np.median(d), (1.0 / d ** 2).sum()))
    with open(os.path.splitext(a.output)[0] + ".json", "w") as fo:
        json.dump(summary, fo, indent=1)
        fo.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
