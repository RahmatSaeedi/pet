"""WE 3-11 (A): a route to I-124 with the campus cyclotron. Te-124(p,n)I-124:
Q, threshold, Coulomb barrier and penetration, the decay of the product
(positron fraction and energies, the strongest gamma line) and the natural
abundance of the target isotope. All from the data files.

Output: expected/we13_i124.txt
"""
from __future__ import annotations

import common  # noqa: F401
from common import data, model, Report, R

RX = R("Te-124", "p", ["n"], "I-124")


# [start: solve]
def route():
    m_p, m_x = model.mass_mev("p"), model.mass_mev(RX.target)
    r0 = data.reg("nuclear_models.r0_charge_fm")
    v_c = model.coulomb_barrier(1, 1, 52, 124, r0)
    mu = m_p * m_x / (m_p + m_x)
    pen = {e: model.wkb_penetration(1, 52, model.e_cm(e, m_p, m_x), mu, v_c)
           for e in (6.0, 8.0, 10.0, 12.0)}
    return (RX.q(), RX.q_unc(), model.reaction_threshold(RX), v_c,
            model.barrier_lab(v_c, m_p, m_x), pen)
# [end: solve]


def main() -> None:
    q, dq, t_th, v_c, v_lab, pen = route()
    r = Report()
    r.line("Te-124(p,n)I-124 with an 18 MeV cyclotron")
    r.kv("Q", q * 1000, ".2f", "keV")
    r.kv("1-sigma of Q", dq * 1000, ".2f", "keV")
    r.kv("threshold (exact)", t_th, ".4f", "MeV")
    r.kv("Coulomb barrier (r0 1.2 fm), CM", v_c, ".3f", "MeV")
    r.kv("Coulomb barrier, lab", v_lab, ".3f", "MeV")
    for e, p in pen.items():
        r.kv(f"WKB penetration at {e:g} MeV (lab)", p, ".3e")
    r.kv("natural abundance of Te-124", data.abundance("Te-124"), ".4f")
    r.line()
    n = data.nuc("I-124")
    bp = n["beta_plus"]
    g = max(n["gammas"], key=lambda x: x["I_pct"])
    r.kv("I-124 half-life", n["half_life"]["value"], "g", "d")
    r.kv("Q_EC (I-124 -> Te-124)", model.q_ec("I-124", "Te-124") * 1000,
         ".1f", "keV")
    r.kv("positrons per decay", bp["intensity"] / 100, ".3f")
    r.kv("mean / end-point positron energy", f"{bp['mean_keV']:g} / "
         f"{bp['endpoint_keV']:g}", "", "keV")
    r.kv("strongest gamma line", f"{g['E_keV']:g} keV, {g['I_pct']:g} %")
    f18 = data.nuc("F-18")["beta_plus"]
    r.kv("mean positron energy, I-124 / F-18",
         bp["mean_keV"] / f18["mean_keV"], ".2f")
    r.save("companion/ch03/expected/we13_i124.txt")


if __name__ == "__main__":
    main()
