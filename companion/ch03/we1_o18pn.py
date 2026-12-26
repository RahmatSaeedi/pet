"""WE 3-1 (A): Q-value and threshold of O-18(p,n)F-18 from AME2020 mass
excesses; the three threshold formulas; the Coulomb barrier of p + O-18
for comparison; the published threshold of the IAEA evaluation.

Output: expected/we1_o18pn.txt
"""
from __future__ import annotations

import common
from common import data, model, Report, R, write_csv

RX = R("O-18", "p", ["n"], "F-18")
IAEA_THRESHOLD = data.reg("iaea_thresholds.O-18_p_n_F-18")   # tag (b)


# [start: solve]
def solve():
    d = {x: model.delta(x) for x in ("O-18", "p", "F-18", "n")}
    q = d["O-18"] + d["p"] - d["F-18"] - d["n"]          # MeV
    m_p, m_o = model.mass_mev("p"), model.mass_mev("O-18")
    t_nr = model.threshold_nonrel(q, m_p, m_o)
    t_ex = model.threshold_exact(q, m_p, m_o)
    e_cm_th = model.e_cm(t_ex, m_p, m_o)     # CM energy at threshold
    return d, q, RX.q_unc(), t_nr, t_ex, e_cm_th
# [end: solve]


def main() -> None:
    d, q, dq, t_nr, t_ex, e_cm_th = solve()
    r = Report()
    r.line("O-18(p,n)F-18 from AME2020 atomic mass excesses")
    r.line()
    r.table(["particle", "Delta keV", "unc keV"],
            [[k, v * 1000, model.delta_unc(k) * 1000] for k, v in d.items()],
            ["s", ".5f", ".5f"])
    r.line()
    r.kv("Q = D(O18)+D(H1)-D(F18)-D(n)", q * 1000, ".3f", "keV")
    r.kv("1-sigma of Q (independent)", dq * 1000, ".3f", "keV")
    r.kv("T_th non-relativistic", t_nr, ".5f", "MeV")
    r.kv("T_th exact (relativistic)", t_ex, ".5f", "MeV")
    r.kv("difference exact - nonrel", (t_ex - t_nr) * 1000, ".3f", "keV")
    r.kv("CM energy at threshold", e_cm_th, ".5f", "MeV")
    r.kv("|Q| check: E_cm(threshold)+Q", (e_cm_th + q) * 1000, ".2f",
         "keV")
    r.kv("published threshold (IAEA)", IAEA_THRESHOLD, ".3f", "MeV")
    r.kv("ours - published", (t_ex - IAEA_THRESHOLD) * 1000, ".1f", "keV")
    z, a = model.za("O-18")
    r0 = data.reg("nuclear_models.r0_charge_fm")
    v = model.coulomb_barrier(1, 1, z, a, r0)
    r.kv(f"Coulomb barrier p+O-18 (r0 {r0} fm)", v, ".3f", "MeV (CM)")
    r.kv("barrier in the lab", model.barrier_lab(
        v, model.mass_mev("p"), model.mass_mev("O-18")), ".3f", "MeV")
    t = data.nuclear()["cross_sections"]["O-18(p,n)F-18"]
    r.kv("TENDL-2019 header threshold", t["tendl_threshold_MeV"], ".3f",
         "MeV")
    r.save("companion/ch03/expected/we1_o18pn.txt")
    # figure ch03-ledger: mass excesses before and after (keV); the
    # kinetic energy the reaction must take from the projectile is -Q
    write_csv("diagrams/data/ch03-ledger.csv",
              ["k", "heavy", "light", "ke"],
              [[1, 0.0, d["O-18"] * 1000 + d["p"] * 1000, -q * 1000],
               [2, d["F-18"] * 1000, d["n"] * 1000, 0.0]])


if __name__ == "__main__":
    main()
