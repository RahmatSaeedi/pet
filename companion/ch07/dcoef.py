"""Lesson c-dcoef: mu_bar = 2/(3A) and the diffusion coefficient from
cross sections (Lamarsh Table II.3) compared with the measured thermal
values of Table 5.2; light water shows where the free-atom model fails."""
from __future__ import annotations

from common import derived_from_table_ii3, element, model, moderator
from homayoun.report import Report
import lib_d

NUCLEI = ["H", "Be", "C", "O", "Al", "U"]   # A = atomic mass / m_n


# [start: solve]
def solve():
    mub = [(n, lib_d.awr(n), model.mu_bar(lib_d.awr(n))) for n in NUCLEI]
    rows = []
    for name, table in (("Be", "Be"), ("C", "graphite")):
        d, sa, ell, s_tr = derived_from_table_ii3(name, lib_d.awr(name))
        t = moderator(table)
        l52 = (t["D_cm"] / t["sigma_a_cm"]) ** 0.5   # sqrt(D/Sa) of 5.2
        rows.append((table, d, t["D_cm"], sa, t["sigma_a_cm"], ell, l52))
    d_al, sa_al, l_al, str_al = derived_from_table_ii3("Al", lib_d.awr("Al"))
    w, o = element("H2O"), element("O")
    s_h = (w["sigma_s"] - o["sigma_s"]) / 2.0      # per H atom, bound
    mh, mo = model.mu_bar(lib_d.awr("H")), model.mu_bar(lib_d.awr("O"))
    s_tr_w = w["N"] * (w["sigma_a"] + 2 * s_h * (1 - mh)
                       + o["sigma_s"] * (1 - mo))
    d_w = model.diffusion_coefficient(s_tr_w)
    return mub, rows, (d_al, sa_al, l_al, str_al), (s_h, d_w)
# [end: solve]


def water_and_mixture():
    """Effective mean cosine of water backed out of the measured D, and the
    D of a 50/50 water-aluminium mixture (transport cross sections add)."""
    w = element("H2O")
    s_tr = 1.0 / (3.0 * moderator("H2O")["D_cm"])
    s_s = w["N"] * w["sigma_s"]
    mu_eff = 1.0 - (s_tr - w["N"] * w["sigma_a"]) / s_s
    o = element("O")
    s_h = (w["sigma_s"] - o["sigma_s"]) / 2.0
    mu_free = (2 * s_h * model.mu_bar(lib_d.awr("H"))
               + o["sigma_s"] * model.mu_bar(lib_d.awr("O")))         / w["sigma_s"]
    d_al, _, _, str_al = derived_from_table_ii3("Al", lib_d.awr("Al"))
    s_mix = 0.5 * (s_tr + str_al)
    d_w = moderator("H2O")["D_cm"]
    return (s_tr, s_s, mu_eff, mu_free), (s_mix, 1.0 / (3.0 * s_mix),
                                          0.5 * (d_w + d_al))


def main():
    mub, rows, al, (s_h, d_w) = solve()
    r = Report()
    r.line("Mean cosine of the lab scattering angle, mu_bar = 2/(3A)")
    r.table(["nucleus", "A = M/m_n", "mu_bar", "1-mu_bar"],
            [[n, a, m, 1 - m] for n, a, m in mub],
            ["s", ".4f", ".5f", ".5f"])
    r.line()
    r.line("Derived from Table II.3 vs measured (Table 5.2), 20 C")
    r.table(["medium", "D der", "D 5.2", "Sa der", "Sa 5.2", "L der",
             "L 5.2"], [list(x) for x in rows],
            ["s", ".3f", ".2f", ".2e", ".2e", ".1f", ".1f"])
    r.line()
    r.line("Aluminium (no Table 5.2 row): derived only")
    r.kv("Sigma_tr", al[3], ".4f", "1/cm")
    r.kv("D", al[0], ".2f", "cm")
    r.kv("Sigma_a (thermal average)", al[1], ".4f", "1/cm")
    r.kv("L", al[2], ".1f", "cm")
    r.line()
    r.line("Light water with free-atom mu_bar for H (fails)")
    r.kv("bound sigma_s per H atom", s_h, ".2f", "b")
    r.kv("D from free-atom model", d_w, ".3f", "cm")
    r.kv("D measured (Table 5.2)", moderator("H2O")["D_cm"], ".2f", "cm")
    mu_w, mix = water_and_mixture()
    r.kv("Sigma_tr from measured D", mu_w[0], ".3f", "1/cm")
    r.kv("Sigma_s per molecule x N", mu_w[1], ".3f", "1/cm")
    r.kv("effective mu_bar of water", mu_w[2], ".3f")
    r.kv("free-atom mu_bar (molecule)", mu_w[3], ".3f")
    r.line()
    r.line("Half water, half aluminium by volume (homogenized)")
    r.kv("Sigma_tr = 0.5 (St_w + St_Al)", mix[0], ".3f", "1/cm")
    r.kv("D = 1/(3 Sigma_tr)", mix[1], ".3f", "cm")
    r.kv("wrong: average of the two D", mix[2], ".2f", "cm")
    r.save("companion/ch07/expected/dcoef.txt")


if __name__ == "__main__":
    main()
