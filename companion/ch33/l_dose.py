"""Lesson e3: from fluence to kerma to absorbed dose.  Energy-absorption
ratios water/air and concrete/air from the NIST compound tables (data a);
lead/air as a bracket built from the XCOM partial cross sections, compared
with the NIST mu_en of lead that Chapter 34 reads (Hubbell and Seltzer)."""
import math
import os

import numpy as np

import common as C
from common import m
from homayoun.report import ROOT

ENERGIES = [0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.4, 0.511, 0.6, 0.8, 1.0,
            1.25, 1.5, 2.0]
LEAD_E = [0.15, 0.2, 0.3, 0.511, 1.0, 1.25, 2.0]
TWO_ME = 2.0 * m.ME_C2


# [start: solve]
def kn_transfer_fraction(E, n=20001):
    """Mean fraction of E handed to the Compton electron (Klein-Nishina)."""
    c = np.linspace(-1.0, 1.0, n)
    a = E / m.ME_C2
    e_ratio = 1.0 / (1.0 + a * (1.0 - c))
    pdf = 2.0 * math.pi * m.kn_pdf_solid_angle(E, c)
    return float(np.trapezoid((1.0 - e_ratio) * pdf, c))


def ratios(E):
    """(mu_en/rho) of water and concrete, and k_air, at energy E."""
    air = float(m.mu_en_rho("air", E))
    return (E * air, float(m.mu_en_rho("water", E)) / air,
            float(m.mu_en_rho("concrete", E)) / air)


def mu_tr_estimate(med, E, e_k=None):
    """mu_tr/rho from the partial coefficients: photo-electron takes all of E
    (e_k None) or E - e_k; Compton takes the Klein-Nishina share; pair takes
    E - 2 m c2.  Radiative loss of the electrons is NOT included."""
    pe = float(med.mu(E, "pe")) / med.rho
    if e_k is not None:
        pe *= max(0.0, (E - e_k) / E)
    cp = float(med.mu(E, "incoh")) / med.rho * kn_transfer_fraction(E)
    pr = float(med.mu(E, "pair")) / med.rho * max(0.0, 1.0 - TWO_ME / E)
    return pe + cp + pr
# [end: solve]


def k_edge():
    """Energy of the lead K edge: the repeated-energy row above 50 keV."""
    rows = m.xs_data()["elements"]["Pb"]["rows"]
    return next(r[0] for i, r in enumerate(rows) if i and r[0] > 0.05
                and r[0] == rows[i - 1][0])


def nist_lead_mu_en(E):
    """NIST mu_en/rho of lead (cm2/g) read by name from the Chapter 34 data,
    log-log interpolated; None outside its 0.1 to 1.0 MeV table."""
    import yaml
    path = os.path.join(ROOT, "data", "nuclear.d", "ch34.yml")
    with open(path, encoding="utf-8") as fh:
        sa = yaml.safe_load(fh)["shield_attenuation"]
    xs = np.array(sa["energies_MeV"]["Pb"], dtype=float)
    ys = np.array(sa["mu_en_rho"]["Pb"], dtype=float)
    if E < xs[0] - 1e-12 or E > xs[-1] + 1e-12:
        return None
    return float(np.exp(np.interp(np.log(E), np.log(xs), np.log(ys))))


def lead_bracket():
    pb = m.Medium("lead", {"Pb": 1.0}, 11.35, e_min=0.03)
    ek = k_edge()
    out = []
    for E in LEAD_E:
        hi = mu_tr_estimate(pb, E)
        lo = mu_tr_estimate(pb, E, ek)
        air = float(m.mu_en_rho("air", E))
        out.append((E, lo, hi, lo / air, hi / air, hi / lo - 1.0))
    return ek, out


def lead_against_nist():
    """For each bracket energy with a NIST value: (E, low, high, NIST,
    NIST/low - 1, inside).  The bracket must contain the NIST value to be
    a bracket; the lesson reports where it does not."""
    ek, rows = lead_bracket()
    out = []
    for E, lo, hi, _, _, _ in rows:
        nist = nist_lead_mu_en(E)
        if nist is None:
            continue
        out.append((E, lo, hi, nist, nist / lo - 1.0, lo <= nist <= hi))
    return out


def water_check():
    w = m.make_medium("water")
    out = []
    for E in (0.1, 0.511, 1.0, 2.0):
        est = mu_tr_estimate(w, E)
        nist = float(m.mu_en_rho("water", E))
        out.append((E, kn_transfer_fraction(E), est, nist, est / nist - 1.0))
    return out


def kerma_air_mgy_h():
    for ln in open(os.path.join(ROOT, "companion/ch33/expected/l_kernel.txt")):
        if ln.startswith("unshielded kerma mGy/h"):
            return float(ln.split()[-1])
    raise RuntimeError("l_kernel.txt line not found")


def main():
    r = C.Report()
    rows = [(E,) + ratios(E) for E in ENERGIES]
    r.line("Air kerma response k = E mu_en/rho (air), water/air, concrete/air")
    r.table(["E MeV", "k air", "mu_en air", "water/air", "conc/air"],
            [[E, k, k / E, rw, rc] for E, k, rw, rc in rows],
            [".3f", ".5f", ".5f", ".4f", ".4f"])
    rw = np.array([x[2] for x in rows])
    i_lo, i_hi = int(np.argmin(rw)), int(np.argmax(rw))
    r.line()
    r.line(f"water/air - 1: from {rw[i_lo] - 1:+.2%} at {ENERGIES[i_lo]} MeV "
           f"to {rw[i_hi] - 1:+.2%} at {ENERGIES[i_hi]} MeV")
    r1 = float(rw[ENERGIES.index(1.0)])
    r.line("response ratio r = k_w/k_air; scattered photons from 0.06 MeV")
    r.line(f"  give (B_w-1)/(B_air-1) >= {rw.min() / r1:.4f}")
    r.line(f"  from 0.1 MeV: >= {rw[ENERGIES.index(0.1)] / r1:.4f}; r(1 MeV) "
           f"= {r1:.4f}")
    r.line()
    r.line("Klein-Nishina mean energy fraction to the electron, and the")
    r.line("water check: mu_tr estimate (no radiative loss) vs NIST mu_en")
    r.table(["E MeV", "KN frac", "est water", "NIST water", "est/NIST-1"],
            [list(x) for x in water_check()],
            [".3f", ".4f", ".5f", ".5f", "+.2%"])
    ek, lead = lead_bracket()
    r.line()
    r.line(f"Lead: K edge read from the table: {ek:.5f} MeV")
    r.table(["E MeV", "low", "high", "low/air", "high/air", "high/low-1"],
            [list(x) for x in lead],
            [".3f", ".4f", ".4f", ".2f", ".2f", "+.1%"])
    r.line()
    r.line("Lead: NIST mu_en/rho of Chapter 34 against the bracket (cm2/g)")
    r.table(["E MeV", "low", "high", "NIST", "NIST/low-1", "inside"],
            [[a, b, c, d, e, "yes" if f else "NO"]
             for a, b, c, d, e, f in lead_against_nist()],
            [".3f", ".4f", ".4f", ".5f", "+.1%", "s"])
    r.line()
    r.line("NIST lead/air mu_en ratio (both read from Chapter 34's table) and")
    r.line("the bracket edges' ratio to it; 1 + g would need the radiative g")
    r.table(["E MeV", "Pb/air NIST", "low/NIST", "high/NIST"],
            [[E, nist / float(m.mu_en_rho("air", E)), lo / nist, hi / nist]
             for E, lo, hi, nist, _, _ in lead_against_nist()],
            [".3f", ".3f", ".4f", ".4f"])
    k0 = kerma_air_mgy_h()
    _, rw5, rc5 = ratios(0.511)
    r.line()
    r.line(f"F-18 10 GBq at 1 m, air kerma {k0:.4f} mGy/h (l_kernel.txt)")
    r.line(f"x water/air at 0.511 MeV ({rw5:.4f}) = {k0 * rw5:.4f} mGy/h "
           "in water")
    tmax = 0.511 * 2 * (0.511 / m.ME_C2) / (1 + 2 * 0.511 / m.ME_C2)
    r.line(f"Compton edge, 0.511 MeV photon: {tmax:.4f} MeV; 1 MeV: "
           f"{1.0 * 2 / m.ME_C2 / (1 + 2 / m.ME_C2):.4f} MeV")
    r.save("companion/ch33/expected/l_dose.txt")


if __name__ == "__main__":
    main()
