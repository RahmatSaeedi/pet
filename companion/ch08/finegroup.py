"""Fine-group constants of the HRR-like mixture from the ultra-fine spectrum.

The "toy" fine-group library of WE 8-3, 8-4 and 8-9: groups with
fine_groups_per_decade edges per decade (A-144) plus the four-group edges
(A-143), from 20 MeV down to the cut-off 0.625 eV, and one Maxwellian
thermal group below it. Constants are reaction-rate weighted with the
ultra-fine flux of the same mixture, so the fine-group problem reproduces
the ultra-fine k-infinity exactly (a check printed by WE 8-3).
"""
from __future__ import annotations

import math

import numpy as np

from common import data, model, spectrum, thermal_constants, nu_bar


def fine_edges() -> np.ndarray:
    """Group edges in eV, decreasing, from 20 MeV to the cut-off."""
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    npd = int(data.reg("slowing08.fine_groups_per_decade"))
    top = 2.0e7
    e = {top, Ec}
    k = int(math.floor(npd * math.log10(top)))
    while 10 ** (k / npd) > Ec * 1.0001:
        if 10 ** (k / npd) < top * 0.9999:
            e.add(10 ** (k / npd))
        k -= 1
    for b in data.reg("slowing08.four_group_bounds_eV"):
        if Ec <= b <= top:
            e.add(float(b))
    return np.array(sorted(e, reverse=True))


def build(mix: dict, T: float, sp=None) -> dict:
    """Fine-group constants (macroscopic) + thermal group (last index)."""
    if sp is None:
        sp = spectrum(mix, T)
    edges = fine_edges()
    E = sp["E"]
    # group index of each ultra-fine bin (by its mid energy)
    gob = np.searchsorted(-edges, -E, side="right") - 1
    gob = np.clip(gob, 0, len(edges) - 2)
    G = len(edges) - 1
    w = sp["phi"] * sp["du"]                         # flux integrated per bin
    phi = np.bincount(gob, weights=w, minlength=G)
    sig_a = np.bincount(gob, weights=sp["sig_a"] * w, minlength=G) / phi
    nu_f = nu_bar() * np.bincount(gob, weights=sp["sig_f"] * w, minlength=G) / phi
    tr = np.zeros(len(E))
    for A, s in sp["sc"]:
        tr += s * (1.0 - model.mu0_lab(A))
    sig_tr = np.bincount(gob, weights=(tr + sp["sig_a"]) * w, minlength=G) / phi
    inv_tr = np.bincount(gob, weights=w / (tr + sp["sig_a"]), minlength=G) / phi
    chi = np.bincount(gob, weights=sp["src"], minlength=G)
    M = model.transfer_matrix(sp["u"], sp["sc"], sp["rate"], gob, G)
    S = np.zeros((G + 1, G + 1))
    S[:G, :G] = M[:, :G] / phi[:, None]
    S[:G, G] = M[:, G] / phi
    th = thermal_constants(mix, T)
    q_th = float(M[:, G].sum())
    phi_th = q_th / th["sig_a"]
    sig_t = np.concatenate([sig_a + S[:G, :].sum(axis=1), [th["sig_a"]]])
    k_fine_direct = float(np.dot(nu_f, phi)) + th["nu_sig_f"] * phi_th
    return dict(edges=edges, G=G + 1, phi=np.append(phi, phi_th),
                sig_a=np.append(sig_a, th["sig_a"]), nu_sig_f=np.append(nu_f, th["nu_sig_f"]),
                sig_t=sig_t, S=S, chi=np.append(chi, 0.0),
                sig_tr=np.append(sig_tr, np.nan), inv_tr=np.append(inv_tr, np.nan),
                k_direct=k_fine_direct, q_th=q_th, sp=sp, gob=gob, thermal=th)


def broad_map(edges_fine: np.ndarray, broad_bounds) -> list[list[int]]:
    """Fine-group indices of each broad group; the thermal group is last.

    broad_bounds: decreasing energies whose interior values are fine edges
    (the cut-off closes the last fast group)."""
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    inner = [b for b in broad_bounds if Ec < b < 2.0e7]
    cuts = [0]
    for b in inner:
        cuts.append(int(np.argmin(np.abs(edges_fine - b))))
    nf = len(edges_fine) - 1
    cuts.append(nf)
    groups = [list(range(a, b)) for a, b in zip(cuts[:-1], cuts[1:])]
    groups.append([nf])                              # thermal group
    return groups


def collapse_all(fg: dict, groups, weights=None) -> dict:
    """Collapse fine-group constants to broad groups.

    weights: fine-group fluxes used for weighting (default: the true ones)."""
    w = fg["phi"] if weights is None else np.asarray(weights, float)
    names = {"sig_a": fg["sig_a"], "nu_sig_f": fg["nu_sig_f"], "sig_t": fg["sig_t"],
             "sig_tr": np.nan_to_num(fg["sig_tr"]), "inv_tr": np.nan_to_num(fg["inv_tr"])}
    flux, c = model.collapse(w, names, groups)
    S = model.collapse_transfer(w, fg["S"], groups)
    chi = np.array([fg["chi"][g].sum() for g in groups])
    return dict(flux=flux, S=S, chi=chi, **c)


def k_of(c: dict):
    return model.infinite_medium(c["sig_t"], c["S"], c["nu_sig_f"], c["chi"])
