"""WE 42-6 (A): extreme wind: a 10,000-year gust from a 40-year record, with its uncertainty."""
from __future__ import annotations

import math

import common as c
import model as m

Report = c.Report


def main():
    r = Report()
    p = c.pub_load()
    n = p["wind_n"]
    loc, sc = p["wind_loc"], p["wind_sc"]
    r.line(f"ML Gumbel from {n} annual maxima: loc = {loc:.3f}, scale = {sc:.3f} m/s")
    I, Ti = c.WIND["turb_int"], c.WIND["length_scale_m"] / c.WIND["mean_ms"]
    r.line(f"gust factor G(3 s) with I = {I}, T_i = {Ti:.1f} s = {p['wind_G3']:.4f}")
    r.line()
    rows = []
    for T in (50.0, 475.0, 10000.0):
        y = m.y_of_T(T)
        v = loc + sc * y
        se = sc * math.sqrt(m.var_factor(y) / n)
        g = p["wind_G3"]
        rows.append([T, y, v, se, v * g, (v + 1.96 * se) * g, 0.5 * 1.2 * (v * g) ** 2])
    r.table(["T [a]", "y_T", "V10min", "se", "gust 3 s", "gust @ +1.96 se", "q [Pa]"], rows, [".0f", ".3f", ".2f", ".2f", ".1f", ".1f", ".0f"])
    r.line()
    r.line("same level written as a ratio to the 50-year value")
    r.line(f"  V(1e4)/V(50) = {rows[2][2] / rows[0][2]:.4f}; q ratio = {(rows[2][2] / rows[0][2]) ** 2:.4f}")
    r.line(f"  an error of +1 se in V(1e4) changes q by x{((rows[2][2] + rows[2][3]) / rows[2][2]) ** 2:.3f}")
    c.publish(we6_rows=[[float(v) for v in row] for row in rows])
    r.save(c.out("we6"))


if __name__ == "__main__":
    main()
