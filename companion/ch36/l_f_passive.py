"""Lesson sec-ch36-f-passive: passive heat removal by natural circulation.
Chapter 22's natural-circulation table of the HRR core (read by name) set
against the nominal flow of the benchmark; the temperature rise is rebuilt
from P / (W cp) as a consistency check of the table. Output:
expected/l_f_passive.txt"""
import common as c
from common import Report, data, m


# [start: solve]
def rows():
    c22 = c.load(22, "common")
    cp = c22.water(40.0, "cp")
    rho = c22.water(40.0, "rho")
    Q = float(data.reg("hrr.coolant_flow")) / 3600.0
    W_nom = Q * c22.water(float(data.reg("hrr.inlet_temperature")), "rho")
    dT_nom = c.P_NOM / (W_nom * cp)
    out = []
    for lab in ("1 min", "10 min", "1 h", "10 h", "1 d", "1 week"):
        P = c.text_number(22, "l_nccore_a.txt", lab, 0) * 1e3
        W = c.text_number(22, "l_nccore_a.txt", lab, 1)
        dT = c.text_number(22, "l_nccore_a.txt", lab, 3)
        out.append((lab, P, W, dT, P / (W * cp)))
    return W_nom, dT_nom, out
# [end: solve]


def main():
    W_nom, dT_nom, rs = rows()
    r = Report()
    r.kv("nominal coolant flow", W_nom, ".1f", "kg/s")
    r.kv("nominal coolant rise P/(W cp)", dT_nom, ".2f", "K")
    r.line()
    r.table(["t", "P (kW)", "W (kg/s)", "rise Ch 22", "rise P/(W cp)",
             "W / W_nom", "P / P_nom"],
            [[a, p / 1e3, w, d, e, w / W_nom, p / c.P_NOM]
             for a, p, w, d, e in rs],
            ["s", ".1f", ".3f", ".2f", ".2f", ".4f", ".4f"])
    r.line()
    a = rs[2]
    r.kv("at 1 h: P/P_nom over W/W_nom", (a[1] / c.P_NOM) / (a[2] / W_nom),
         ".3f")
    r.save(c.out("l_f_passive"))


if __name__ == "__main__":
    main()
