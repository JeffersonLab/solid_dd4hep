# SPDX-License-Identifier: LGPL-3.0-or-later
"""SIDIS events of SIDIS-RC EvGen (sidisgen) for projections: lab momenta, cross section per event, kinematics
and Trento angles.

Units: GeV, nb, degrees for lab angles, radians for the Trento angles. The beam is along +z, the target at rest.
"""
from __future__ import annotations

import numpy as np

GEV2_TO_NB = 0.3893793721e6
M_N = 0.938272
M_PI = 0.13957
TARGET = {0: "p", 1: "n", 2: "d"}
HADRON = {0: "pi0", 1: "pi+", 2: "pi-", 3: "K0", 4: "K+", 5: "K-"}


def _vec(tree, name):
    import awkward as ak
    a = tree[name].array(library="ak")
    return np.stack([ak.to_numpy(a["fP"]["fX"]), ak.to_numpy(a["fP"]["fY"]), ak.to_numpy(a["fP"]["fZ"]),
                     ak.to_numpy(a["fE"])], axis=1)


def read(path):
    """events of one sidisgen file: lab four-vectors (k1 beam, k2 scattered lepton, ph hadron), the cross section
    each event carries (nb; they add up to the cross section inside the generator's cuts), and parameters"""
    import uproot
    f = uproot.open(path)
    tree = f["events"]
    if "k2" not in tree.keys():
        raise ValueError("%s has no momenta: generate with 'file.write_momenta on'" % path)
    par = {}
    for k in f.keys():
        if k.startswith("params/"):
            o, name = f[k], k.split("/")[1].split(";")[0]
            cls = getattr(o, "classname", "")
            par[name] = (o.member("fVal") if "TParameter" in cls else [float(v) for v in o] if "TArray" in cls else str(o))
    norm = np.array([float(v) for v in f["stats/norm"]])
    typ = tree["type"].array(library="np")
    w = tree["weight"].array(library="np")
    ev = {"k1": _vec(tree, "k1"), "k2": _vec(tree, "k2"), "ph": _vec(tree, "ph"), "type": typ,
          "sigma_nb": w / norm[typ] * GEV2_TO_NB,
          "target": TARGET[int(par["setup.target"])], "hadron": HADRON[int(par["setup.hadron"])],
          "beam_energy": float(par["setup.beam_energy"]), "params": par}
    return ev


def theta_p_phi(v):
    p = np.linalg.norm(v[:, :3], axis=1)
    return np.degrees(np.arccos(np.clip(v[:, 2] / np.maximum(p, 1e-12), -1, 1))), p, np.degrees(np.arctan2(v[:, 1], v[:, 0]))


def kinematics(ev):
    """x, Q2, y, W, W' (missing mass of e and h), z, PhT (GeV) from the lab momenta of the scattered lepton and
    the hadron: the quantities a measurement reconstructs, also for radiative events"""
    k1, k2, ph = ev["k1"], ev["k2"], ev["ph"]
    q = k1 - k2
    P = np.array([0.0, 0.0, 0.0, M_N])
    dot = lambda a, b: a[:, 3] * b[..., 3] - (a[:, :3] * b[..., :3]).sum(axis=1)
    Q2 = -dot(q, q)
    Pq = q[:, 3] * M_N
    x = Q2 / (2 * Pq)
    y = Pq / (k1[:, 3] * M_N)
    W2 = M_N ** 2 + 2 * Pq - Q2
    z = (ph[:, 3] * M_N) / Pq
    miss = q + P[None, :] - ph
    Wp2 = dot(miss, miss)
    qv = q[:, :3]
    qh = qv / np.linalg.norm(qv, axis=1)[:, None]
    pt = ph[:, :3] - (ph[:, :3] * qh).sum(axis=1)[:, None] * qh
    return {"x": x, "Q2": Q2, "y": y, "W": np.sqrt(np.maximum(W2, 0)), "Wp": np.sqrt(np.maximum(Wp2, 0)), "z": z,
            "PhT": np.linalg.norm(pt, axis=1)}


def trento(q3, l3, v3):
    """azimuth (rad) of v about q, measured from the lepton plane (Trento convention)"""
    qh = q3 / np.linalg.norm(q3, axis=1)[:, None]
    a = np.cross(qh, l3)
    b = np.cross(qh, v3)
    na, nb = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
    cosv = (a * b).sum(1) / np.maximum(na * nb, 1e-30)
    sinv = (np.cross(l3, v3) * qh).sum(1) / np.maximum(na * nb, 1e-30)
    return np.arctan2(sinv, cosv)


def angles(ev, spin):
    """phi_h and phi_S (rad) for a target spin direction given as a lab 3-vector"""
    k1, k2, ph = ev["k1"], ev["k2"], ev["ph"]
    q3 = (k1 - k2)[:, :3]
    l3 = k1[:, :3]
    phih = trento(q3, l3, ph[:, :3])
    s = np.broadcast_to(np.asarray(spin, float), q3.shape)
    phis = trento(q3, l3, s)
    return phih, phis
