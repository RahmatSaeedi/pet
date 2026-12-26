"""Lessons of section g (excitation functions): the four PET (p,n)
excitation functions of TENDL-2019 with their AME2020 thresholds, peak
positions, the (p,2n) competitors, and energy-integrated cross sections
over windows of an 18 MeV cyclotron.

For O-18 the recommended table of the IAEA (TECDOC-1211), fitted to
measurements, is set beside the model table.

Outputs: expected/excitation.txt, diagrams/data/ch03-excitation.csv,
diagrams/data/ch03-excitation-o18.csv, diagrams/data/ch03-excitation-marks.csv
"""
from __future__ import annotations

import common
from common import data, model, Report, write_csv, R

PN = [("O-18(p,n)F-18", R("O-18", "p", ["n"], "F-18")),
      ("Ni-64(p,n)Cu-64", R("Ni-64", "p", ["n"], "Cu-64")),
      ("Zn-68(p,n)Ga-68", R("Zn-68", "p", ["n"], "Ga-68")),
      ("Y-89(p,n)Zr-89", R("Y-89", "p", ["n"], "Zr-89"))]
P2N = [("Ni-64(p,2n)Cu-63", R("Ni-64", "p", ["n", "n"], "Cu-63")),
       ("Zn-68(p,2n)Ga-67", R("Zn-68", "p", ["n", "n"], "Ga-67")),
       ("Y-89(p,2n)Zr-88", R("Y-89", "p", ["n", "n"], "Zr-88"))]


# [start: solve]
def anatomy(key: str, rx: model.Reaction) -> list:
    """Threshold (AME2020), first non-zero TENDL energy, peak, value."""
    e, s = model.xs_table(key)
    first = next(x for x, y in zip(e, s) if y > 0)
    e_pk, s_pk = model.peak(e, s)
    return [key, model.reaction_threshold(rx), first, e_pk, s_pk]


def window(key: str, rx: model.Reaction, e_out: float,
           e_in: float) -> float:
    """Energy-integrated cross section over a window, mb MeV; the
    table is set to zero below the AME2020 threshold."""
    e, s = model.xs_table(key)
    e, s = model.with_threshold(e, s, model.reaction_threshold(rx))
    return model.integral_xs(e_out, e_in, e, s)
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Excitation functions, TENDL-2019 (1 MeV grid); thresholds from")
    r.line("AME2020 masses (exact kinematics)")
    r.line()
    rows = [anatomy(k, rx) for k, rx in PN + P2N]
    r.table(["reaction", "T_th MeV", "1st >0", "peak MeV", "peak mb"],
            rows, ["s", ".3f", ".0f", ".0f", ".1f"])
    r.line()
    e_beam = data.reg("cyclotron.energy")
    r.line(f"Energy-integrated cross section, mb MeV (beam {e_beam} MeV)")
    wins = [(e_beam, 4.0), (14.0, 9.0), (12.0, 9.0), (e_beam, 14.0)]
    rows = []
    for k, _ in PN + P2N:
        rx = dict(PN + P2N)[k]
        rows.append([k] + [window(k, rx, lo, hi) for hi, lo in wins])
    r.table(["reaction"] + [f"{hi:g}->{lo:g}" for hi, lo in wins], rows,
            ["s", ".0f", ".0f", ".0f", ".0f"])
    r.line()
    r.line("O-18(p,n)F-18: IAEA recommended table against the model table")
    e_r, s_r = model.xs_recommended("O-18(p,n)F-18")
    e_m, s_m = model.xs_table("O-18(p,n)F-18")
    r.table(["E MeV", "IAEA mb", "TENDL mb"],
            [[x, model.interp(x, e_r, s_r), model.interp(x, e_m, s_m)]
             for x in (3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 14.0, 18.0)],
            [".0f", ".0f", ".0f"])
    e_pk, s_pk = model.peak(e_r, s_r)
    r.line(f"highest point of the IAEA table: {s_pk:.0f} mb at {e_pk:.1f} MeV")
    d17 = data.nuclear()["cross_sections_recommended"]["O-18(p,n)F-18"][
        "p2n_product"]["mass_excess_keV"] / 1000
    q2 = (model.delta("p") + model.delta("O-18")
          - 2 * model.delta("n") - d17)
    r.line(f"O-18(p,2n)F-17: Q = {q2:.2f} MeV, threshold "
           f"{-q2 * (1 + model.mass_mev('H-1') / model.mass_mev('O-18')):.2f}"
           " MeV")
    r.line()
    r.line("Header Q-values printed in the TENDL-2019 tables vs AME2020")
    rows = []
    for k, rx in PN:
        t = data.nuclear()["cross_sections"][k]
        rows.append([k, t["tendl_q_MeV"], rx.q(),
                     (t["tendl_q_MeV"] - rx.q()) * 1000])
    r.table(["reaction", "TENDL Q", "AME2020 Q", "diff keV"], rows,
            ["s", ".5f", ".5f", "+.1f"])
    r.save("companion/ch03/expected/excitation.txt")

    e0, _ = model.xs_table(PN[0][0])
    grid = [x for x in e0 if x <= 20.0]
    cols = []
    for k, rx in PN:
        e, s = model.xs_table(k)
        e, s = model.with_threshold(e, s, model.reaction_threshold(rx))
        cols.append([model.interp(x, e, s) for x in grid])
    write_csv("diagrams/data/ch03-excitation.csv",
              ["E", "o18", "ni64", "zn68", "y89"],
              [[x] + [c[i] for c in cols] for i, x in enumerate(grid)])
    e_r, s_r = model.with_threshold(e_r, s_r,
                                    model.reaction_threshold(PN[0][1]))
    write_csv("diagrams/data/ch03-excitation-o18.csv", ["E", "iaea"],
              [[x, y] for x, y in zip(e_r, s_r)])
    # competition on Ni-64: (p,n) falls where (p,2n) rises
    comp = [("Ni-64(p,n)Cu-64", R("Ni-64", "p", ["n"], "Cu-64")),
            ("Ni-64(p,2n)Cu-63", R("Ni-64", "p", ["n", "n"], "Cu-63"))]
    e1, _ = model.xs_table(comp[0][0])
    tabs = []
    for k, rx in comp:
        e, s = model.xs_table(k)
        tabs.append(model.with_threshold(e, s, model.reaction_threshold(rx)))
    rows = []
    for x in e1:
        a, b = (model.interp(x, *t) for t in tabs)
        rows.append([x, a, b, a + b])
    write_csv("diagrams/data/ch03-competition.csv",
              ["E", "pn", "p2n", "sum"], rows)
    write_csv("diagrams/data/ch03-excitation-marks.csv", ["thr"],
              [[model.reaction_threshold(rx)] for _, rx in PN])


if __name__ == "__main__":
    main()
