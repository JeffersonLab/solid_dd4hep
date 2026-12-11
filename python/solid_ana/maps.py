# SPDX-License-Identifier: LGPL-3.0-or-later
"""Acceptance maps: the probability that a particle is detected, as a function of its momentum, polar angle,
vertex position along the target and, for a detector in azimuthal segments, its azimuth.

Maps are made from particle tables of single particles generated flat in p, theta, phi and z
(scripts/analysis/gun_events.py, particle_table.py) and are used to fold generator events with the detector
(scripts/analysis/sidis_projection.py). The method is that of the GEMC acceptance studies, with two additions:

* the vertex position is an axis: the collimators of the 3He target block the two ends of the cell differently;
* azimuthal segments are not simulated separately. The simulation is made with the detector over the full
  azimuth, and each detected particle is turned about the beam axis to every angle of a grid: it is detected at
  that angle when its hits (GEM planes, scintillator pad, calorimeter cell), turned by the same angle, lie in the
  segments as the detection rule asks. Every particle thus serves every azimuth, and one simulation serves every
  segment layout. This assumes the full-azimuth detector itself does not depend on azimuth (its 30 sectors and the
  octagonal yoke are averaged over).

A map holds, per arm (forward, large angle), the detected fraction in cells of (theta, p, z[, phi]) and the number
of generated particles per (theta, p, z) cell. `lookup` returns the value of the cell a particle falls in.
"""
from __future__ import annotations

import json

import numpy as np

from solid_ana.accept import Segments


def default_edges(species):
    """cell edges: theta (deg), p (GeV), z (cm), phi (deg)"""
    hadron = species not in ("e-", "e+")
    theta = np.arange(6.0, 18.01 if hadron else 28.01, 0.5)
    return {"theta": theta, "p": np.arange(0.5, 8.51, 0.5), "z": np.array([-370.0, -360.0, -350.0, -340.0, -330.0]),
            "phi": np.arange(0.0, 360.01, 4.0)}


def _cell(edges, theta, p, z):
    it = np.digitize(theta, edges["theta"]) - 1
    ip = np.digitize(p, edges["p"]) - 1
    iz = np.digitize(z, edges["z"]) - 1
    ok = ((it >= 0) & (it < len(edges["theta"]) - 1) & (ip >= 0) & (ip < len(edges["p"]) - 1)
          & (iz >= 0) & (iz < len(edges["z"]) - 1))
    return it, ip, iz, ok


def _element_phis(t, arm):
    """azimuths (deg) of the particle's hits that the detection rule uses: GEM planes of the arm (nan = no hit),
    the scintillator pad, the calorimeter cell"""
    lay = [l for l in arm.gem_layers if l < t[arm.gem + "_hit"].shape[1]]
    hit = t[arm.gem + "_hit"][:, lay]
    gphi = np.degrees(np.arctan2(t[arm.gem + "_y"][:, lay], t[arm.gem + "_x"][:, lay]))
    gphi = np.where(hit, gphi, np.nan)
    pphi = np.full(len(hit), np.nan)
    if arm.spd:
        h = t[arm.spd + "_hit"]
        # the pad of the particle's last hit layer (the pads are one layer; ddsim layer numbering starts at 1)
        k = h.shape[1] - 1
        pphi = np.where(h[:, k], np.degrees(np.arctan2(t[arm.spd + "_y"][:, k], t[arm.spd + "_x"][:, k])), np.nan)
    cx, cy = t[arm.ec + "_x"], t[arm.ec + "_y"]
    if arm.ps and arm.ps + "_x" in t:
        miss = ~np.isfinite(cx)
        cx, cy = np.where(miss, t[arm.ps + "_x"], cx), np.where(miss, t[arm.ps + "_y"], cy)
    cphi = np.degrees(np.arctan2(cy, cx))
    return gphi, pphi, cphi


def build(t, arms, edges, segments=None, p_loss_max=0.0, chunk=4000):
    """Map of one species from a particle table t (single particles, one per event).

    arms: {"forward": Arm, "large": Arm}; segments: {"forward": Segments or None, "large": ...}.
    Returns dict: edges, generated[theta,p,z], and per arm acc[theta,p,z] (full azimuth) or acc[theta,p,z,phi]."""
    segments = segments or {}
    th, p, z = np.degrees(t["theta"]), t["p"], t["vz"] / 10.0
    phi0 = np.degrees(t["phi"])
    it, ip, iz, ok = _cell(edges, th, p, z)
    shape = (len(edges["theta"]) - 1, len(edges["p"]) - 1, len(edges["z"]) - 1)
    gen = np.zeros(shape)
    np.add.at(gen, (it[ok], ip[ok], iz[ok]), 1.0)
    out = {"edges": edges, "generated": gen}
    for name, arm in arms.items():
        arm.p_loss_max = p_loss_max
        det = arm.detected(t) & ok
        seg = segments.get(name)
        if seg is None or not seg.centers:
            acc = np.zeros(shape)
            np.add.at(acc, (it[det], ip[det], iz[det]), 1.0)
            out[name] = np.where(gen > 0, acc / np.maximum(gen, 1), np.nan)
            continue
        # turn every detected particle to every azimuth of the grid
        pc = 0.5 * (edges["phi"][:-1] + edges["phi"][1:])
        nphi = len(pc)
        acc = np.zeros(shape + (nphi,))
        gphi, pphi, cphi = _element_phis(t, arm)
        idx = np.nonzero(det)[0]
        for s in range(0, len(idx), chunk):
            k = idx[s:s + chunk]
            alpha = pc[None, :] - phi0[k, None]                                   # turn that brings phi0 to pc
            g = gphi[k][:, :, None] + alpha[:, None, :]                            # (n, planes, nphi)
            ng = (np.isfinite(g) & seg.contains(np.nan_to_num(g, nan=1e9))).sum(axis=1)
            good = ng >= arm.gem_min
            if arm.spd:
                pp = pphi[k][:, None] + alpha
                good &= np.isfinite(pp) & seg.contains(np.nan_to_num(pp, nan=1e9))
            cc = cphi[k][:, None] + alpha
            good &= np.isfinite(cc) & seg.contains(np.nan_to_num(cc, nan=1e9))
            np.add.at(acc, (it[k], ip[k], iz[k]), good.astype(float))
        out[name] = np.where(gen[..., None] > 0, acc / np.maximum(gen, 1)[..., None], np.nan)
    return out


def save(path, m, meta):
    arrays = {"edge_" + k: v for k, v in m["edges"].items()}
    arrays["generated"] = m["generated"]
    for k in ("forward", "large"):
        if k in m:
            arrays[k] = m[k]
    np.savez_compressed(path, __meta__=np.array(json.dumps(meta)), **arrays)


def load(path):
    with np.load(path, allow_pickle=False) as f:
        m = {"edges": {k[5:]: f[k] for k in f.files if k.startswith("edge_")}, "generated": f["generated"],
             "meta": json.loads(str(f["__meta__"]))}
        for k in ("forward", "large"):
            if k in f.files:
                m[k] = f[k]
    return m


def lookup(m, arm, theta_deg, p, z_cm, phi_deg=None):
    """detection probability of particles in one arm; 0 outside the map, nan cells as 0"""
    it, ip, iz, ok = _cell(m["edges"], theta_deg, p, z_cm)
    a = m[arm]
    out = np.zeros(len(theta_deg))
    if a.ndim == 3:
        out[ok] = a[it[ok], ip[ok], iz[ok]]
    else:
        pe = m["edges"]["phi"]
        iph = np.clip(np.digitize(np.mod(phi_deg, 360.0), pe) - 1, 0, len(pe) - 2)
        out[ok] = a[it[ok], ip[ok], iz[ok], iph[ok]]
    return np.nan_to_num(out)


def write_gemc_root(path, m, title=""):
    """the (theta, p) maps averaged over the target and the azimuth, in the histogram names of the GEMC studies
    (acceptance_ThetaP_forwardangle, acceptance_ThetaP_largeangle; theta in deg, p in GeV)"""
    import uproot
    gen = m["generated"]
    e = m["edges"]
    with uproot.recreate(path) as f:
        for arm, name in (("forward", "acceptance_ThetaP_forwardangle"), ("large", "acceptance_ThetaP_largeangle")):
            if arm not in m:
                continue
            a = m[arm] if m[arm].ndim == 3 else np.nanmean(m[arm], axis=3)
            num = np.nansum(np.nan_to_num(a) * gen, axis=2)
            den = gen.sum(axis=2)
            h = np.where(den > 0, num / np.maximum(den, 1), 0.0)
            f[name] = (h, e["theta"], e["p"])
