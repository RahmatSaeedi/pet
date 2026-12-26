"""Lesson sec-ch18-b-reactions: Q-values and energy sharing of the four
converter reactions (eq-ch18-q, eq-ch18-share).

    python companion/ch18/l_reactions.py
"""
from common import Report, data, delta_kev, mass_u, model, nx, save, sigma_a, sigma_f235, t18


def main() -> None:
    rep = Report()
    dn = delta_kev("n")
    li7x = float(data.nuclear()["levels_ch18"]["Li-7_first_excited"]["value"])
    rows = []
    # B-10(n,alpha)Li-7 : ground state and first excited state
    q0 = model.q_value([dn, delta_kev("B-10")], [delta_kev("He-4"), delta_kev("Li-7")])
    q1 = q0 - li7x
    ma, mli = mass_u("He-4"), mass_u("Li-7")
    for name, q in (("B-10(n,a0) Li-7 g.s.", q0), ("B-10(n,a1) Li-7*", q1)):
        ea, eli = model.two_body_share(q, ma, mli)
        rows.append([name, q, ea, eli])
    qhe = model.q_value([dn, delta_kev("He-3")], [delta_kev("H-1"), delta_kev("H-3")])
    ep, et = model.two_body_share(qhe, mass_u("H-1"), mass_u("H-3"))
    rows.append(["He-3(n,p)H-3", qhe, ep, et])
    qli = model.q_value([dn, delta_kev("Li-6")], [delta_kev("H-3"), delta_kev("He-4")])
    e_t, e_a = model.two_body_share(qli, mass_u("H-3"), mass_u("He-4"))
    rows.append(["Li-6(n,t)He-4", qli, e_t, e_a])
    rep.line("Q-values from AME2020 mass excesses and two-body sharing at rest")
    rep.line("(columns: Q, energy of the first and of the second product, keV)")
    rep.table(["reaction", "Q keV", "E1 keV", "E2 keV"], rows,
              ["s", ".1f", ".1f", ".1f"])
    rep.kv("Li-7 first excited level (ENSDF)", li7x, ".3f", "keV")
    b = nx("B-10")["std2017"]
    rep.kv("B-10 alpha1 branch (2017 std)", b["n_alpha1"] / b["n_alpha_total"], ".4f")
    rep.line()
    # fission fragments
    efr = float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["energy_release_MeV"]["EFR"]["value"])
    pair = t18("fission_pair")
    el, eh = model.two_body_share(efr, pair["A_light"], pair["A_heavy"])
    rep.line("U-235 fission: fragment kinetic energy (ENDF/B-VIII.0 EFR) split")
    rep.line("by momentum for a teaching pair of mass numbers")
    rep.kv("EFR (both fragments)", efr, ".2f", "MeV")
    rep.kv(f"light fragment A = {pair['A_light']}", el, ".1f", "MeV")
    rep.kv(f"heavy fragment A = {pair['A_heavy']}", eh, ".1f", "MeV")
    rep.line()
    rep.line("Thermal (2200 m/s) cross sections of the converter reactions, b")
    rep.table(["reaction", "sigma b", "source"],
              [["B-10(n,a) absorption", sigma_a("B-10"), "Sears 1992"],
               ["B-10(n,a) 2017 standard", b["n_alpha_total"], "Carlson 2018"],
               ["He-3(n,p) absorption", sigma_a("He-3"), "Sears 1992"],
               ["Li-6(n,t) absorption", sigma_a("Li-6"), "Sears 1992"],
               ["Li-6(n,t) 2017 standard", nx("Li-6")["std2017"]["n_t"], "Carlson 2018"],
               ["U-235(n,f)", sigma_f235(), "ENDF/B-VIII.0"]],
              ["s", ".1f", "s"])
    rep.line()
    # how far a thermal neutron goes in an ordinary gas (oxygen, 1 atm)
    from common import K_B_J
    el = data.nuclear()["neutron_xs"]["elements"]["O"]
    a = mass_u("O-16") / (1.0 + data.mass_excess("n") / 931.49410242)
    s_free = el["sigma_s_bound"] * (a / (a + 1.0)) ** 2
    n_atoms = 2 * model.gas_density(101325.0, 293.15, K_B_J)
    sig = n_atoms * (s_free + el["sigma_a"]) * 1e-24
    rep.kv("O2 gas 1 atm: atoms per cm3", n_atoms, ".4e")
    rep.kv("O free-atom sigma_s (Sears bound)", s_free, ".3f", "b")
    rep.kv("thermal mean free path in O2", 1.0 / sig / 100.0, ".1f", "m")
    save(rep, "l_reactions")


if __name__ == "__main__":
    main()
