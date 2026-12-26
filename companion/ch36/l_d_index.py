"""Lesson sec-ch36-d-index: a transparent hazard comparison of the
cyclotron hot cell and the reactor core, on three yardsticks. The yardsticks
are the book's own; they rank sources, they do not rank risks (Ch 32).
Output: expected/l_d_index.txt"""
import math
import common as c
from common import Report, data, m
import l_c_hazard as hz


# [start: solve]
def compare():
    A_cyc = c.hv(32, "hotcell.peak_activity.teaching_week") * 1e9      # Bq
    K_cyc = c.hv(32, "hotcell.peak_kerma_yardstick.teaching_week")     # Gy/h
    F, inv = hz.inventories(c.ch22().T1)
    A_I = inv["I-131"][2]
    G_I = c.hv(32, "gammaK.I-131")           # uGy m2/(MBq h)
    K_I = A_I / 1e6 * G_I * 1e-6             # Gy/h at 1 m, unshielded
    A_Mo = inv["Mo-99"][2]
    G_Mo = c.hv(32, "gammaK.Mo-99")
    K_Mo = A_Mo / 1e6 * G_Mo * 1e-6
    return dict(A_cyc=A_cyc, K_cyc=K_cyc, A_I=A_I, K_I=K_I, A_Mo=A_Mo,
                K_Mo=K_Mo)
# [end: solve]


def main():
    d = compare()
    r = Report()
    r.kv("cyclotron hot cell, peak activity", d["A_cyc"], ".3e", "Bq")
    r.kv("cyclotron hot cell, yardstick at 1 m", d["K_cyc"], ".3e", "Gy/h")
    r.kv("reactor I-131 inventory", d["A_I"], ".3e", "Bq")
    r.kv("I-131 yardstick at 1 m", d["K_I"], ".3e", "Gy/h")
    r.kv("reactor Mo-99 inventory", d["A_Mo"], ".3e", "Bq")
    r.kv("Mo-99 yardstick at 1 m", d["K_Mo"], ".3e", "Gy/h")
    r.line()
    r.kv("activity: I-131 over cyclotron", d["A_I"] / d["A_cyc"], ".3e")
    r.kv("yardstick: I-131 over cyclotron", d["K_I"] / d["K_cyc"], ".3e")
    r.kv("log10 activity ratio", math.log10(d["A_I"] / d["A_cyc"]), ".2f")
    r.kv("log10 yardstick ratio", math.log10(d["K_I"] / d["K_cyc"]), ".2f")
    r.line()
    # The hot cell has no single effective Gamma: its peak kerma (hour 7.33,
    # pure F-18) and its peak activity (hour 57, Lu-177-dominated) fall at
    # different hours, so K_peak / A_peak belongs to no hour (Ch 32 table).
    r.kv("I-131: Gy/h per Bq", d["K_I"] / d["A_I"], ".3e")
    r.kv("Gamma F-18 over Gamma I-131 (per Bq)",
         c.hv(32, "gammaK.F-18") / c.hv(32, "gammaK.I-131"), ".2f")
    r.line()
    for nuc in ("F-18", "I-131", "Mo-99"):
        r.kv(f"Gamma {nuc} (Ch 32, uGy m2/(MBq h))",
             c.hv(32, f"gammaK.{nuc}"), ".4f")
    r.line()
    E = c.a36("f18_energy")["E_dep_MeV"] * m.MEV_J
    P = d["A_cyc"] * E
    r.kv("heat if all hot-cell activity were F-18", P * 1e3, ".1f", "mW")
    r.kv("core decay heat one hour after shutdown",
         float(c.ch22().ratio([3600.0])[0]) * c.P_NOM / 1e3, ".1f", "kW")
    lam = math.log(2) / data.half_life("F-18", "s")
    r.kv("F-18 left after 10 h", math.exp(-lam * 36000.0), ".3f")
    r.kv("F-18 left after 24 h", math.exp(-lam * 86400.0), ".1e")
    r.kv("I-131 left after 24 h", math.exp(
        -math.log(2) / data.half_life("I-131", "s") * 86400.0), ".3f")
    r.save(c.out("l_d_index"))


if __name__ == "__main__":
    main()
