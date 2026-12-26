r"""Chapter 68 inventory assembly: the activation inventory of the five component types and of the pool-wall
concrete, built from the register (A-1340 ... A-1352) and from the owner chapters by name.  No quantity owned
elsewhere is recomputed (see common.py for the list).  Raw strings only."""
import math

import common as c
import model as m

COMP = c.A("components")
IMP = c.A("impurities")
XS = c.A("xs_recalled")
CON = c.A("concrete")
FAST = "fast"

TC_S = c.FPD_CYCLE * m.DAY                 # irradiation length of one cycle (full-power days; Ch 14)
TOFF_S = c.OUTAGE_D * m.DAY                # outage between cycles (Ch 14)
K_CYCLES = int(round(c.CYCLES_PER_YEAR * c.LIFE_A))
LIFE_S = K_CYCLES * (TC_S + TOFF_S)       # life covered by the K cycles (s)
LIFE_A_EXACT = LIFE_S / m.YEAR
DUTY_EXACT = TC_S / (TC_S + TOFF_S)        # fraction of time at power inside the cycle pattern

NI58_AB = c.NUC["abundance"]["Ni-58"]["value"] / 100.0
NI62_AB = c.NUC["abundance"]["Ni-62"]["value"] / 100.0
FE54_AB = c.NUC["abundance"]["Fe-54"]["value"] / 100.0
C13_AB = c.NUC["abundance"]["C-13"]["value"] / 100.0
N14_AB = c.NUC["abundance"]["N-14"]["value"] / 100.0
AWT = {e: float(c.NUC["atomic_weight"][e]["value"]) for e in ("Co", "N", "Al", "C", "Fe", "Ni", "Be")}
NI = c.NI_XS


def pos_of(name):
    p = COMP[name]
    ph = float(c.PHI_TH[p["position"]]) * p["flux_factor"]
    return {"phi_th": ph, "f": float(c.F_RATIO[p["position"]]), "name": c.POS_NAMES[p["position"]]}


def steel_mass_fractions():
    """304L mass fractions: Chapter 24 nominal (Cr, Ni, Mn, Si, C, weight percent), Co from A-1342, Fe balance."""
    w = {k: v / 100.0 for k, v in c.STEEL.items()}
    w["Co"] = IMP["co_wppm_304L"] * 1e-6
    w["Fe"] = 1.0 - sum(w.values())
    return w


def growth_chain(nuc, rate, t_decay_a, *, cycles=True, use=None, burn=0.0):
    """Activity per INITIAL target atom (Bq per atom) of product `nuc`, K cycles, then decay t_decay_a.
    `use` is the rate at which the target is used up (default: the rate of this very reaction), `burn` the rate
    at which the product itself is burnt."""
    lam = c.lam_s(nuc)
    use = rate if use is None else use
    n = (m.cycles_growth_used(rate, lam, TC_S, TOFF_S, K_CYCLES, use, burn) if cycles
         else m.duty_growth_used(rate, lam, DUTY_EXACT, LIFE_S, use, burn))
    return m.activity(n, lam, t_decay_a * m.YEAR)


def component(name, t_decay_a=0.0, cycles=True):
    """Bq per gram of the component, mass-averaged, for each activation product."""
    comp = COMP[name]
    pos = pos_of(name)
    out = {}
    phi = pos["phi_th"]
    f = pos["f"]
    rc = lambda sig, i0: c.M25.rate_capture(sig, i0, 1.0, {"phi_th": phi, "f": f})
    mat = comp["material"]
    if mat == "304L":
        w = steel_mass_fractions()
        n_co = m.atoms_per_kg(w["Co"], AWT["Co"]) / 1000.0
        out["Co-60"] = n_co * growth_chain("Co-60", rc(c.SIG_CO, c.I0_CO), t_decay_a, cycles=cycles)
        n_f = m.atoms_per_kg(w["Fe"], AWT["Fe"], FE54_AB) / 1000.0
        out["Fe-55"] = n_f * growth_chain("Fe-55", m.rate_per_atom(XS["fe54_ng_b"], phi), t_decay_a, cycles=cycles)
        phi_fast = c.PHI_FAST_EDGE * comp["flux_factor"]
        out["Mn-54"] = n_f * growth_chain("Mn-54", m.rate_per_atom(c.SIG_FE54P_MB * 1e-3, phi_fast), t_decay_a, cycles=cycles,
                                          use=m.rate_per_atom(XS["fe54_ng_b"], phi))
        n_ni = m.atoms_per_kg(w["Ni"], AWT["Ni"]) / 1000.0
        out["Ni-63"] = n_ni * NI62_AB * growth_chain("Ni-63", m.rate_per_atom(XS["ni62_ng_b"], phi), t_decay_a, cycles=cycles,
                                                         burn=m.rate_per_atom(XS["ni63_ng_b"], phi))
        lam59 = c.lam_s("Ni-59")
        p58 = m.rate_per_atom(NI["Ni58_g"], phi) * DUTY_EXACT
        burn = m.rate_per_atom(NI["Ni59_g"] + NI["Ni59_a"] + NI["Ni59_p"], phi) * DUTY_EXACT
        n59 = m.two_step_ni59(n_ni * NI58_AB, p58, lam59, burn, LIFE_S)
        out["Ni-59"] = m.activity(n59, lam59, t_decay_a * m.YEAR)
    elif mat == "Al6061":
        n_co = m.atoms_per_kg(IMP["co_wppm_Al6061"] * 1e-6, AWT["Co"]) / 1000.0
        out["Co-60"] = n_co * growth_chain("Co-60", rc(c.SIG_CO, c.I0_CO), t_decay_a, cycles=cycles)
    elif mat == "graphite":
        n_n = m.atoms_per_kg(IMP["n_wppm_graphite"] * 1e-6, AWT["N"], N14_AB) / 1000.0
        n_c = m.atoms_per_kg(1.0, AWT["C"], C13_AB) / 1000.0
        out["C-14"] = (n_n * growth_chain("C-14", m.rate_per_atom(XS["n14_np_b"], phi), t_decay_a, cycles=cycles)
                       + n_c * growth_chain("C-14", m.rate_per_atom(XS["c13_ng_b"], phi), t_decay_a, cycles=cycles))
    elif mat == "Be":
        row = c.read_row(c.C24_BE, "10.00")
        n_t_cm3 = float(row[2])                       # H-3 atoms per cm3 after 10 a in the reflector (Chapter 24)
        lam_t = c.lam_s("H-3")
        out["H-3"] = m.activity(n_t_cm3 / c.RHO_BE, lam_t, t_decay_a * m.YEAR)
    return out


def be_tritium_extension():
    """How far the beryllium tritium LOWER BOUND falls short of a 40 a life, from Chapter 24's OWN table rows.

    That table (companion/ch24/expected/l_be_chain.txt) stops at 10 a, so this chapter's Be H-3 is the 10 a
    row and is a lower bound.  Its 5 a and 10 a rows fix a constant production rate P after Li-6 reaches
    equilibrium, P = (dN + lam N_bar dt) / dt, hence the saturation level P/lam and
    N(40) = P/lam - (P/lam - N(10)) e^{-lam (40 - 10)}.  Returns (N10, N40, N40/N10).
    A closed-form estimate on two READ rows, not a Chapter 24 run: it assumes production constant after year 5.
    """
    n5 = float(c.read_row(c.C24_BE, "5.00")[2])
    n10 = float(c.read_row(c.C24_BE, "10.00")[2])
    lam = c.lam_a("H-3")
    dt = 5.0
    p = ((n10 - n5) + lam * 0.5 * (n10 + n5) * dt) / dt
    sat = p / lam
    n40 = sat - (sat - n10) * math.exp(-lam * (c.LIFE_A - 10.0))
    return n10, n40, n40 / n10


def concrete_face(gap_cm, kappa, t_decay_a=0.0, trace="co_ordinary", eu_trace="eu_ordinary", relax_cm=None):
    """Bq/g at the wall face (x = 0): Co-60 from the Co trace and Eu-152 from the Eu trace, Chapter 59 functions."""
    phi_fast = c.M24.attenuated(c.PHI_FAST_EDGE, gap_cm, c.WATER_RELAX_CM)
    phi = kappa * phi_fast
    f = float(c.C59.REG_F[1]) if hasattr(c.C59, "REG_F") else float(c.EU["f_epi_grid"][1])
    t_s = c.LIFE_A * m.YEAR
    lam_co, lam_eu = c.lam_s("Co-60"), m.lam_of(c.C59.library_half_life_s("Eu-152"))
    n_co = c.M59.atoms_per_g(c.TRC[trace], AWT["Co"])
    n_eu = c.M59.atoms_per_g(c.TRC[eu_trace], c.EU["atomic_weight"], c.EU["abundance_Eu151"])
    a_co = c.M59.activity_after(n_co, c.SIG_CO, phi, lam_co, t_s, c.DUTY, c.I0_CO / (c.SIG_CO * f))
    a_eu = c.M59.activity_after(n_eu, c.EU["sigma_b"], phi, lam_eu, t_s, c.DUTY, c.EU["I0_over_sigma0"] / f)
    dec = lambda a, lam: a * math.exp(-lam * t_decay_a * m.YEAR)
    return {"Co-60": dec(a_co, lam_co), "Eu-152": dec(a_eu, lam_eu), "phi_fast": phi_fast, "phi_th": phi}
