"""Lesson sec-ch36-e-states: plant states and the book's own transients.
The frequency bins belong to Chapter 37 (register ch37.freq_bins); the
benchmark powers are ANL values read from the register (tag b).
Output: expected/l_e_states.txt"""
import common as c
from common import Report, data


# [start: solve]
def rows():
    P0 = c.P_NOM / 1e6
    a150 = data.reg("hrr_kin12.anl_fast_leu_150")
    a135 = data.reg("hrr_kin12.anl_fast_leu_135")
    sl = data.reg("hrr_safety13.anl_selflimited_leu")
    return [
        ("ramp 1.35 $, benchmark scram", a135["p_peak_MW"], a135["e_peak_MJ"]),
        ("ramp 1.50 $, benchmark scram", a150["p_peak_MW"], a150["e_peak_MJ"]),
        ("ramp 1.50 $, no scram (self-limited)", sl["p_peak_MW"],
         sl["e_peak_MJ"]),
    ], P0
# [end: solve]


def main():
    rs, P0 = rows()
    r = Report()
    bins = data.reg("ch37.freq_bins")
    r.kv("Ch 37 bin: AOO at or above", bins["aoo_min_per_a"], ".0e", "1/a")
    r.kv("Ch 37 bin: DBA at or above", bins["dba_min_per_a"], ".0e", "1/a")
    r.line()
    r.table(["ANL result", "peak MW", "peak / P0", "energy MJ"],
            [[a, b, b / P0, e] for a, b, e in rs],
            ["s", ".1f", ".2f", ".2f"])
    r.line()
    r.kv("no-scram peak over scram peak (base: scram, 1.50 $)",
         rs[2][1] / rs[1][1], ".3f")
    r.kv("no-scram energy over scram energy (base: scram)",
         rs[2][2] / rs[1][2], ".3f")
    r.save(c.out("l_e_states"))


if __name__ == "__main__":
    main()
