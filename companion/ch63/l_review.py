r"""Lessons c-escape, c-kind and c-closure of Chapter 63.  Raw strings only."""
import common as c
import l_puzzle as pz
import model as m
from homayoun.report import Report

E, CL, CAP = c.ESC, c.CLO, c.CAP
p, q, pb = E["p_check"], E["q_common"], E["p_blind"]


def escape():
    r = Report()
    r.line("c-escape: a hundred faults through checks of one kind (A-1240)")
    rec = m.mean_catch(p, pb, q)
    rows = []
    for n in range(0, E["n_max"] + 1):
        i, b = (1 - q) * (1 - p) ** n, q * (1 - pb) ** n
        rows.append([n, 100 * i, 100 * b, 100 * (i + b), 100 * (1 - rec) ** n])
    r.table(["checks", "in", "between", "all", "records multiplied"], rows, [".0f", ".2f", ".2f", ".2f", ".2f"])
    r.kv("record of one check", rec, ".3f")
    r.kv("ratio at five checks", rows[5][3] / rows[5][4], ".2f")
    r.line("found by check 1, 2, ...: " + ", ".join(f"{rows[k][3] - rows[k + 1][3]:.1f}" for k in range(7)))
    n_mix = m.n_for_target(E["target"], lambda n: m.escape_mix(p, pb, q, n))
    n_ind = m.n_for_target(E["target"], lambda n: m.escape_indep(p, n))
    r.kv("checks until 2 of 100 are left", n_mix, ".0f")
    r.kv("  the same with the product of records", m.n_for_target(E["target"], lambda n: (1 - rec) ** n), ".0f")
    r.kv("left with nothing seen between, 5 checks", 100 * m.escape_beta(p, q, 5), ".2f")
    r.line("other shares: left after 5 and after 10 checks, of 100")
    r.table(["q", "p_between", "5", "10"], [[a, b, 100 * m.escape_mix(p, b, a, 5), 100 * m.escape_mix(p, b, a, 10)]
            for a in (0.05, 0.10, 0.20) for b in (0.0, 0.1, 0.2)], [".2f", ".1f", ".2f", ".2f"])
    r.save(c.out("l_escape"))
    c.publish(esc_mix5=m.escape_mix(p, pb, q, 5), esc_ind5=m.escape_indep(p, 5), esc_n_mix=n_mix, esc_n_ind=n_ind,
              esc_rho=m.catch_corr(p, pb, q))


def kind():
    r = Report()
    r.line("c-kind: what one more check finds of what is left (A-1257)")
    rows = []
    for n in range(0, 9):
        L, L1 = m.escape_mix(p, pb, q, n), m.escape_mix(p, pb, q, n + 1)
        rows.append([n + 1, 100 * L, 100 * (L - L1), 1 - L1 / L, q * (1 - pb) ** n / L])
    r.table(["check no.", "left before", "finds", "finds/left", "between/left"], rows, [".0f", ".2f", ".2f", ".3f", ".3f"])
    r.line("five checks in all, k of them of the other kind: left of 100")
    o, i = c.OPN["other_between"], c.OPN["other_in"]
    r.table(["k", "left"], [[k, 100 * (q * (1 - pb) ** (5 - k) * (1 - o) ** k + (1 - q) * (1 - p) ** (5 - k) * (1 - i) ** k)]
                            for k in range(6)], [".0f", ".2f"])
    n1 = 100 * m.mean_catch(p, pb, q)
    mm = 100 * (q * pb ** 2 + (1 - q) * p ** 2)
    N, seen = n1 * n1 / mm, 2 * n1 - mm
    r.kv("two readers: each, both", f"{n1:.1f}, {mm:.1f}")
    r.kv("  estimate of all, seen, estimated left", f"{N:.1f}, {seen:.1f}, {N - seen:.1f}")
    r.kv("  really left", 100 - seen, ".1f")
    r.save(c.out("l_kind"))
    c.publish(cap_se=m.se_delta(CAP["n1"], CAP["n2"], CAP["m"]),
              cap_exact_sd=m.chapman_moments(CAP["N_true"], CAP["e1"], CAP["e2"])[1])


def closure():
    r = Report()
    r.line("c-closure: rounds of review and correction (A-1243)")
    pf, qf, R0 = CL["p_find"], CL["q_fix"], CL["R0"]
    th = m.closing_factor(pf, qf)
    rows = []
    for k in range(7):
        Rk = m.burndown(R0, pf, qf, k)
        rows.append([k, Rk, pf * Rk, pf * Rk * (1 - qf), m.burndown(R0, pf, 0.0, k)])
    r.table(["rounds done", "open", "next finds", "next net", "open, no new"], rows, [".0f", ".2f", ".2f", ".2f", ".2f"])
    r.kv("factor per round", th, ".4f")
    r.kv("rounds to at most 2", m.rounds_to(R0, CL["target_open"], pf, qf), ".0f")
    r.kv("  without new faults", m.rounds_to(R0, CL["target_open"], pf, 0.0), ".0f")
    r.kv("found in all per first fault", m.total_finds(1.0, qf), ".4f")
    r.kv("p that gives the same factor without new faults", 1 - th, ".4f")
    r.line("new faults all between drawings, seen with 0.1 per round: open after k")
    a, b, out = R0, 0.0, []
    for k in range(9):
        out.append([k, a, b, a + b])
        fa, fb = pf * a, pb * b
        a, b = a - fa, b - fb + qf * (fa + fb)
    r.table(["k", "in", "between", "all"], out, [".0f", ".2f", ".2f", ".2f"])
    r.save(c.out("l_closure"))
    c.publish(clo_factor=th, clo_blind5=out[5][3])


if __name__ == "__main__":
    escape()
    kind()
    closure()
