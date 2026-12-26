"""Chapter 33 extension (lesson f4): layer order in a neutron-gamma shield.

Own module.  Layers are described by teaching constants; the fast group is
the removal exponential of the book, the slow group a finite-difference
removal-diffusion solution (two vanishing faces), and the capture photons
reach the back face uncollided (plane source, E1 kernel)."""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import exp1


def slow_flux(layers, phi0=1.0, dx=0.1, front="vacuum"):
    """layers: list of dicts(t, sig_r, D, sig_a).  Returns x (cell centres),
    layer index per cell, fast flux, slow flux, slow current out of the
    front face and of the back face (neutrons per cm2 s per unit phi0).
    Equation: -(D phi')' + sig_a phi = sig_r phi_fast, phi = 0 at both
    outer faces, D phi' continuous inside.  front="reflect" replaces the
    front face by a zero-current (mirror) face."""
    xs, lay, sr, dd, sa = [], [], [], [], []
    for i, L in enumerate(layers):
        n = max(2, int(round(L["t"] / dx)))
        h = L["t"] / n
        x0 = sum(q["t"] for q in layers[:i])
        for k in range(n):
            xs.append(x0 + (k + 0.5) * h)
            lay.append(i)
            sr.append(L["sig_r"]); dd.append(L["D"]); sa.append(L["sig_a"])
    xs, lay = np.array(xs), np.array(lay)
    sr, dd, sa = np.array(sr), np.array(dd), np.array(sa)
    n = xs.size
    # cell widths: uniform inside each layer
    h = np.array([layers[i]["t"] / max(2, int(round(layers[i]["t"] / dx)))
                  for i in lay])
    # fast flux: exp(-integral sigma_R dx) at cell centres
    fast = np.empty(n)
    tau = 0.0
    for j in range(n):
        fast[j] = phi0 * math.exp(-(tau + 0.5 * sr[j] * h[j]))
        tau += sr[j] * h[j]
    # conductances between cells (harmonic) and to the faces (half cell)
    g = np.empty(n + 1)
    g[0] = dd[0] / (0.5 * h[0]) if front == "vacuum" else 0.0
    g[n] = dd[-1] / (0.5 * h[-1])
    for j in range(1, n):
        g[j] = 1.0 / (0.5 * h[j - 1] / dd[j - 1] + 0.5 * h[j] / dd[j])
    ab = np.zeros((3, n))
    ab[1] = g[:-1] + g[1:] + sa * h
    ab[0, 1:] = -g[1:n]
    ab[2, :-1] = -g[1:n]
    rhs = sr * fast * h
    phi = solve_banded((1, 1), ab, rhs)
    j_front = g[0] * phi[0]
    j_back = g[n] * phi[-1]
    return {"x": xs, "lay": lay, "h": h, "fast": fast, "slow": phi,
            "j_front": j_front, "j_back": j_back}


def escape(layers, sol, yields, mu_of, k_of):
    """Uncollided capture-photon flux at the back face per unit phi0.
    yields[i] = list of (E_MeV, photons per capture, capture rate share) is
    folded into a list of (E, photons per unit slow flux per cm) per layer.
    mu_of(E, i) linear coefficient of layer i; k_of(E) kerma response.
    Returns dict with plane-source (E1) and normal-path flux, photon count
    emitted per phi0, and the E1 kerma index."""
    x, lay, h, ph = sol["x"], sol["lay"], sol["h"], sol["slow"]
    ends = np.cumsum([L["t"] for L in layers])
    starts = ends - np.array([L["t"] for L in layers])
    out = {"emit": 0.0, "e1": 0.0, "normal": 0.0, "kerma_e1": 0.0}
    for i, ylist in enumerate(yields):
        sel = lay == i
        for E, per_cm in ylist:        # photons per cm3 per unit slow flux
            s = per_cm * ph[sel] * h[sel]     # photons per cm2 s per cell
            tau = np.zeros(sel.sum())
            xi = x[sel]
            tau = mu_of(E, i) * (ends[i] - xi)
            for k in range(i + 1, len(layers)):
                tau = tau + mu_of(E, k) * layers[k]["t"]
            e1 = 0.5 * float(np.sum(s * exp1(tau)))
            out["emit"] += float(s.sum())
            out["e1"] += e1
            out["normal"] += float(np.sum(s * np.exp(-tau)))
            out["kerma_e1"] += e1 * k_of(E)
    return out
