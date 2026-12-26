"""Plot data for the Chapter 28 figures (diagrams/data/ch28-*.csv)."""
from __future__ import annotations

import math

import common  # noqa: F401
from common import data, model as m, write_csv
import p_yield as y

B0 = data.reg("cyclotron28.b0_centre_T")


def main() -> None:
    rows = []
    for k in range(0, 41):
        r = 0.0125 * k
        rows.append([r, m.b_isochronous(r, B0, m.MHM) / B0,
                     m.t_at_radius(r, B0, m.MHM)])
    write_csv("diagrams/data/ch28-iso.csv", ["r", "B_ratio", "T"], rows)
    rows = []
    ew, sw, _ = m.pstar("water")
    ec, sc, _ = m.pstar("copper")
    for k in range(len(ew)):
        t = ew[k]
        rows.append([t, sw[k], m.bethe(t, "water"), sc[k],
                     m.bethe(t, "copper")])
    write_csv("diagrams/data/ch28-bethe.csv",
              ["T", "water_pstar", "water_bethe", "cu_pstar", "cu_bethe"],
              rows)
    rows = []
    for i in range(0, 101, 5):
        rows.append([i] + [m.beam_power(i * 1e-6, t) for t in (12.0, 16.0,
                                                               18.0)])
    write_csv("diagrams/data/ch28-power.csv", ["I", "P12", "P16", "P18"],
              rows)
    rows = []
    sig = 2.5                                  # mm (= d/4)
    pk = 900.0 / (2 * math.pi * (sig / 10.0) ** 2)
    for k in range(-60, 61, 2):
        x = k * 0.1 * 1.0                     # mm
        rows.append([x, pk * math.exp(-x * x / (2 * sig * sig)),
                     1146.0 if abs(x) <= 5.0 else 0.0])
    write_csv("diagrams/data/ch28-heat.csv", ["x_mm", "gauss", "uniform"],
              rows)
    rows = []
    sat = m.sat_activity(y.y_per_proton("O18", 18.0, 3.0), 50e-6) / 1e9
    for k in range(0, 61):
        t = 0.1 * k
        rows.append([t] + [1 - 2 ** (-t / (m_half(n) / 3600.0))
                           for n in ("O18", "Ni64", "Zn68", "Y89")]
                    + [sat * (1 - 2 ** (-t / (m_half("O18") / 3600.0)))])
    write_csv("diagrams/data/ch28-growth.csv",
              ["t_h", "F18", "Cu64", "Ga68", "Zr89", "F18_GBq"], rows)
    rows = []
    for i, n in enumerate(("O18", "Ni64", "Zn68", "Y89")):
        win = y.TARGETS[n][5]
        y0 = y.y_per_proton(n, *win)
        rows.append([i, (y.y_per_proton(n, *win, xs="tendl") / y0 - 1) * 100,
                     (y.y_per_proton(n, *win, "bethe") / y0 - 1) * 100,
                     (y.y_per_proton(n, *win, "copper") / y0 - 1) * 100])
    write_csv("diagrams/data/ch28-budget.csv",
              ["i", "tendl", "bethe", "copper"], rows)


def m_half(n: str) -> float:
    return data.half_life(y.TARGETS[n][3], "s")


if __name__ == "__main__":
    main()
