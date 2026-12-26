"""Chapter 1 lessons sec-ch01-e-chain and sec-ch01-g-overfill: what the beam
does before the end of bombardment, and how two cyclotron runs serve the
campus centre and three hospitals on the rehearsal day.

Growth in the target (derived in Chapter 3, quoted here):
  A(t) = A_sat (1 - 2^(-t/T)); A_sat follows from the IAEA figure of 166.5 GBq
  of F-18 per target after one hour of beam (cyclotron.f18_max_eob_GBq is the
  sum of two targets).
The day: run 1 ends when campus patients 1-8 need it; run 2 irradiates the
campus target (patients 9-15) and the hospital target, each emptied at its own
end of bombardment.

Outputs: companion/ch01/expected/beam_day.txt
         diagrams/data/ch01-beam.csv, ch01-run.csv
"""
from __future__ import annotations

import math

import inputs
from inputs import data, T_HALF_F18 as TH
from homayoun.report import Report, write_csv
import we2_batches
import we4_overfill

TARGETS = 2                                       # IAEA RRS-3 sec. 4.2.6
ONE_TARGET = data.reg("cyclotron.f18_max_eob_GBq") / TARGETS
A_SAT = ONE_TARGET / (1 - 2 ** (-60 / TH))


# [start: grow]
def grown(minutes: float) -> float:
    """Activity in one target after this much beam, as a share of the ceiling."""
    return 1 - 2 ** (-minutes / TH)


def beam_minutes(a_eob: float) -> float:
    """Beam time one target needs for a_eob (GBq) at the same current."""
    return -TH * math.log2(1 - a_eob / A_SAT)
# [end: grow]


def day():
    """(name, beam start, end of bombardment, end of synthesis, released,
    first use, last use) in minutes after midnight, and the activity (GBq)."""
    _, times, _, _, _, two = we2_batches.solve()
    a_eob_h = we4_overfill.solve()[-1]
    rows = []
    for name, (g, t_eob, t_eos, _, a_eob) in zip(("campus 1-8", "campus 9-15"), two):
        rows.append((name, t_eob - beam_minutes(a_eob), t_eob, t_eos,
                     t_eos + data.reg("fdg.qc_min"), times[g[0]], times[g[-1]], a_eob))
    # hospitals: the chain of the 14:00 patient of hospital B
    inj = inputs.hhmm(data.reg("ch01_teaching.we3_injection_time"))
    depart = inj - data.reg("ch01_teaching.we3_wait_min") - data.reg("hospitals.h_b")[1]
    t_eos = depart - data.reg("fdg.dispatch_min") - data.reg("fdg.qc_min")
    t_eob = t_eos - data.reg("fdg.synthesis_min") - data.reg("fdg.transfer_min")
    first = data.reg("hospitals.first_injection_after_arrival_min")
    step = data.reg("hospitals.injection_interval_min")
    stops = [(t + first, t + first + (n - 1) * step) for _, t, n in
             (data.reg(f"hospitals.{k}") for k in we4_overfill.KEYS)]
    rows.append(("hospitals", t_eob - beam_minutes(a_eob_h), t_eob, t_eos,
                 t_eos + data.reg("fdg.qc_min"), depart + min(s[0] for s in stops),
                 depart + max(s[1] for s in stops), a_eob_h))
    return rows, depart, [(depart + t, depart + t + first, depart + t + first + (n - 1) * step)
                          for _, t, n in (data.reg(f"hospitals.{k}") for k in we4_overfill.KEYS)]


def main():
    r = Report()
    r.line("Activity in one target during the beam: A_sat (1 - 2^(-t/T))")
    r.kv("after 1 h of beam (IAEA)", ONE_TARGET, ".1f", "GBq")
    r.kv("ceiling A_sat", A_SAT, ".0f", "GBq")
    r.table(["beam h", "share of the ceiling", "GBq"],
            [[h, grown(60 * h), A_SAT * grown(60 * h)] for h in (1, 2, 4, 8)],
            ["d", ".2f", ".0f"])
    r.kv("2 h instead of 1 h gives", grown(120) / grown(60), ".2f", "times as much")
    r.line()
    rows, depart, stops = day()
    r.line("The rehearsal day: two runs, the second one on two targets")
    r.table(["batch", "GBq", "beam min", "beam from", "EOB", "EOS", "released", "last use"],
            [[n, a, e - b, inputs.clock(b), inputs.clock(e), inputs.clock(s),
              inputs.clock(q), inputs.clock(z)] for n, b, e, s, q, f, z, a in rows],
            ["s", ".1f", ".1f", "s", "s", "s", "s", "s"])
    r.kv("departure to the hospitals", inputs.clock(depart), "s")
    for k, (arr, f, z) in zip("ABC", stops):
        r.line(f"  hospital {k}: arrival {inputs.clock(arr)}, injections "
               f"{inputs.clock(f)} to {inputs.clock(z)}")
    r.line()
    gap = rows[2][2] - rows[1][2]
    up = 2 ** (gap / TH)
    r.line("If the hospital target had to stop together with the campus target")
    r.kv("earlier by", gap, ".0f", "min")
    r.kv("factor", up, ".3f")
    r.kv("hospital batch", rows[2][7], ".1f", "GBq")
    r.kv("hospital batch, earlier stop", rows[2][7] * up, ".1f", "GBq")
    r.kv("largest target load of the day / one target in 1 h",
         100 * rows[2][7] / ONE_TARGET, ".0f", "%")
    r.save("companion/ch01/expected/beam_day.txt")

    rows_b = []
    for k in range(0, 181):                       # 0 to 9 h, beam off at 2 h
        h = k / 20
        rows_b.append([h, 100 * grown(60 * h),
                       100 * (grown(60 * h) if h <= 2 else grown(120) * 2 ** (-60 * (h - 2) / TH))])
    write_csv("diagrams/data/ch01-beam.csv", ["h", "on", "real"], rows_b)
    write_csv("diagrams/data/ch01-run.csv",
              ["k", "b", "eob", "eos", "qc", "first", "last"],
              [[k, *(x / 60 for x in row[1:7])] for k, row in enumerate(rows)])


if __name__ == "__main__":
    main()
