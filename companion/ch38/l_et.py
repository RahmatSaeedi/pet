"""Lesson g-et: an event tree with two functional events (shutdown, heat
removal) for the loss-of-power initiator; every path with its frequency and
end-state class. Success branches carry 1 - q, not 1."""
import common as c
import model as m
from homayoun.report import Report

rows_all, psd, pd = c.end_states()
f = c.IE["loop_per_a"]
r = Report()
r.line(f"initiator: loss of power, f = {f} /a; q(SD) = {psd:.4e}")
r.line(f"q(DHR | SD ok, loss of power) = {pd['LOOP']:.4e}")
r.line()
# DHR is asked only if shutdown succeeded
seqs = []


def q_dhr(prefix):
    return pd["LOOP"] if prefix[0] == 0 else 0.0


for path, fr in m.sequence_frequencies(f, [psd, q_dhr]):
    sd_fail, dhr_fail = path
    if sd_fail and dhr_fail:
        continue                       # DHR not asked after shutdown failure
    state = "UT" if sd_fail else ("LH" if dhr_fail else "OK")
    seqs.append([f"{'SD fails' if sd_fail else 'SD ok'}"
                 f"{', DHR fails' if dhr_fail else (', DHR ok' if not sd_fail else '')}",
                 state, fr])
r.table(["sequence", "end", "frequency /a"], seqs, ["s", "s", ".4e"])
r.line()
tot = sum(x[2] for x in seqs)
r.kv("sum of the frequencies", tot, ".10f", "/a")
r.kv("initiator frequency", f, ".10f", "/a")
r.kv("difference", tot - f, ".1e")
r.line()
ok_naive = f
r.line("what 'success = 1' would give for the OK sequence")
ok = [x for x in seqs if x[1] == "OK"][0][2]
r.kv("OK with (1-q) factors", ok, ".6f")
r.kv("OK with success set to 1", f, ".6f")
r.kv("relative difference", (f - ok) / ok, ".2e")
r.save(c.out("l_et"))
