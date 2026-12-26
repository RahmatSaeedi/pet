"""WE 3-9 (A): Zn-64(n,p)Cu-64 has a positive Q-value, yet thermal
neutrons do not make Cu-64 this way. The outgoing proton must leave
through the Coulomb barrier of Cu-64; the TENDL-2019 excitation function
shows the resulting effective threshold.

Output: expected/we9_zn64np.txt, diagrams/data/ch03-zn64np.csv
"""
from __future__ import annotations

import common
from common import data, model, Report, write_csv, R

RX = R("Zn-64", "n", ["p"], "Cu-64")
RX58 = R("Ni-58", "n", ["p"], "Co-58")
R0 = data.reg("nuclear_models.r0_charge_fm")


# [start: solve]
def exit_penetration(rx: model.Reaction, e_n: float) -> tuple[float, float]:
    """Proton CM energy in the exit channel and its WKB penetration.

    E_cm(exit) = E_cm(entrance) + Q, shared by p and the product."""
    m_n, m_x = model.mass_mev("n"), model.mass_mev(rx.target)
    e_out = model.e_cm(e_n, m_n, m_x) + rx.q()
    z2, a2 = model.za(rx.product)
    v = model.coulomb_barrier(1, 1, z2, a2, R0)
    m_p, m_y = model.mass_mev("p"), model.mass_mev(rx.product)
    mu = m_p * m_y / (m_p + m_y)
    return e_out, model.wkb_penetration(1, z2, e_out, mu, v)


def effective_threshold(key: str, frac: float = 0.1) -> float:
    """Energy where sigma first reaches frac of its peak (linear
    interpolation between the two table points that bracket it)."""
    e, s = model.xs_table(key)
    lev = frac * max(s)
    i = next(k for k, y in enumerate(s) if y >= lev)
    return e[i - 1] + (lev - s[i - 1]) * (e[i] - e[i - 1]) / (s[i] - s[i - 1])
# [end: solve]


def main() -> None:
    r = Report()
    for rx, key in ((RX, "Zn-64(n,p)Cu-64"), (RX58, "Ni-58(n,p)Co-58")):
        z2, a2 = model.za(rx.product)
        v = model.coulomb_barrier(1, 1, z2, a2, R0)
        r.line(f"{rx.label()}: Q = {rx.q() * 1000:+.1f} keV, exit barrier "
               f"{v:.2f} MeV (CM, r0 {R0} fm)")
        rows = []
        e, s = model.xs_table(key)
        for en in (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 14.0):
            ep, pen = exit_penetration(rx, en)
            rows.append([en, ep, pen, model.interp(en, e, s)])
        r.table(["E_n MeV", "E_p,cm MeV", "WKB exit", "TENDL mb"], rows,
                [".1f", ".3f", ".2e", ".3e"])
        epk, spk = model.peak(e, s)
        r.kv("peak of the TENDL table", f"{spk:.1f} mb at {epk:g} MeV")
        r.kv("energy where sigma reaches 10 % of peak",
             effective_threshold(key), ".2f", "MeV")
        ep0, pen0 = exit_penetration(rx, 0.0)
        r.kv("thermal neutron: E_p,cm", ep0 * 1000, ".1f", "keV")
        r.kv("thermal neutron: WKB exit", pen0, ".2e")
        z2, a2 = model.za(rx.product)
        m_p, m_y = model.mass_mev("p"), model.mass_mev(rx.product)
        mu = m_p * m_y / (m_p + m_y)
        r.kv("thermal neutron: exp(-2 pi eta)",
             model.gamow_factor(1, z2, ep0, mu), ".2e")
        r.line()
    r.save("companion/ch03/expected/we9_zn64np.txt")
    e, s = model.xs_table("Zn-64(n,p)Cu-64")
    e2, s2 = model.xs_table("Ni-58(n,p)Co-58")
    write_csv("diagrams/data/ch03-zn64np.csv", ["E", "zn64", "ni58"],
              [[x, y, model.interp(x, e2, s2)] for x, y in zip(e, s)])


if __name__ == "__main__":
    main()
