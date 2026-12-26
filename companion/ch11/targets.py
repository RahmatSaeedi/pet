"""Chapter 11 targets and irradiation positions (A-206, A-207, A-208).

Absorption strength of a target in each group, s_g = sum_i N_i sigma_g,i
(cm^2): thermal group with the Maxwellian average of a 1/v cross section
times the Westcott factor, sigma_2 = g sigma_0 (sqrt(pi)/2) sqrt(T0/T);
fast group from the resonance integral over a 1/E spectrum,
sigma_1 = I / ln(E_top / E_cut) (eq-ch11-group-xs). Elements without a
resonance integral in the data get no fast-group absorption (flagged);
for tellurium the size of what is left out is te_resonance().
"""
from __future__ import annotations

import math

from common import R, data, xs, xs_element, lattice_centre, find, PITCH_X

NA = 6.02214076e23
BARN = 1e-24
E_CUT = 0.625          # eV, two-group boundary (Ch 10 register)


def thermal_factor() -> float:
    """(sqrt(pi)/2) sqrt(T0/T) for a 1/v absorber in a Maxwellian at T."""
    T0 = float(data.nuclear()["neutron_xs"]["conventions"]["T0_K"]["value"])
    return math.sqrt(math.pi) / 2 * math.sqrt(T0 / R("ch11.neutron_temperature_K"))


def lethargy_width() -> float:
    return math.log(R("ch11.epithermal_top_eV") / E_CUT)


def atomic_mass(nuclide: str) -> float:
    """Atomic mass in u from the AME2020 mass excess."""
    a = int(nuclide.split("-")[1])
    return a + data.mass_excess(nuclide) / data.constant("u_c2_MeV")


def aw(el: str) -> float:
    return float(data.nuclear()["atomic_weight"][el]["value"])


def target(name: str) -> dict:
    """Atoms and group strengths (cm^2) of a teaching target."""
    t = R("ch11.targets")[name]
    ft, du = thermal_factor(), lethargy_width()
    parts = []                     # (label, atoms, sigma2 b, sigma1 b or None)
    if name == "Lu":
        th = t["enrichment_Lu176"]
        m_lu = th * atomic_mass("Lu-176") + (1 - th) * atomic_mass("Lu-175")
        mol = t["mass_g"] / (2 * m_lu + 3 * aw("O"))
        for nuc, frac in (("Lu-176", th), ("Lu-175", 1 - th)):
            s2 = xs(nuc, "g_g") * xs(nuc, "sigma_g") * ft
            parts.append((nuc, 2 * mol * NA * frac, s2, xs(nuc, "I_g") / du))
        parts.append(("O", 3 * mol * NA, xs_element("O") * ft, None))
    elif name == "Cu":
        n = t["mass_g"] / aw("Cu") * NA
        th63 = data.abundance("Cu-63")
        parts.append(("Cu (nat)", n, xs_element("Cu") * ft, None))
        parts.append(("Cu-63 RI", n * th63, 0.0, xs("Cu-63", "I_g") / du))
    elif name == "Te":
        mol = t["mass_g"] / (aw("Te") + 2 * aw("O"))
        parts.append(("Te (nat)", mol * NA, xs_element("Te") * ft, None))
        parts.append(("O", 2 * mol * NA, xs_element("O") * ft, None))
    else:
        raise KeyError(name)
    s1 = sum(n * (s1 or 0.0) for _, n, _, s1 in parts) * BARN
    s2 = sum(n * s2 for _, n, s2, _ in parts) * BARN
    missing_ri = [lab for lab, _, _, s in parts if s is None and lab != "O"]
    return {"name": name, "mass_g": t["mass_g"], "parts": parts,
            "s": (s1, s2), "missing_ri": missing_ri}


def te_resonance() -> dict:
    """Resonance capture of natural tellurium (JENDL-4.0): the natural
    resonance integral, the share of Te-123 in it and in the thermal capture,
    and what eq-ch11-fast-xs would give for sigma_1 and s_1 of the Te target.
    NOT used in any worth: see the text of WE 11-3 (self-shielding)."""
    d = data.nuclear()["tellurium_jendl40"]
    I = {n: data.abundance(n) * float(v["I_g"]) for n, v in d.items()}
    th = {n: data.abundance(n) * float(v["sigma_g"]) for n, v in d.items()}
    nat = sum(I.values())
    atoms = target("Te")["parts"][0][1]
    s1b = nat / lethargy_width()
    return {"I_nat": nat, "share_123": I["Te-123"] / nat,
            "thermal_share_123": th["Te-123"] / sum(th.values()),
            "sigma1": s1b, "s1": atoms * s1b * BARN}


def positions(mesh) -> dict:
    """(x, y) of the teaching positions P1 ... P5 (A-206)."""
    xt, yt = lattice_centre(mesh, *find("T")[0])
    cmap_cols = len(R("ch11.core_map")[0].split())
    x_face = mesh.x0 + (mesh.tags["nwx"] + cmap_cols) * PITCH_X
    return {"P1": (xt, yt),
            "P2": lattice_centre(mesh, 1, cmap_cols - 1),
            "P3": lattice_centre(mesh, 0, 3),
            "P4": (x_face + 0.5 * PITCH_X, yt),
            "P5": (x_face + 1.5 * PITCH_X, yt)}
