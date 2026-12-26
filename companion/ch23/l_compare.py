"""Lesson sec-ch23-c-trap (comparison): published gamma heating of three
research reactors scaled to the HRR by the core-average power density, beside
the chapter's photon Monte Carlo.

    python companion/ch23/l_compare.py
"""
from common import Report, core_geometry, data, save
from l_photon_mc import heating, kept, with_error


def main() -> None:
    g = core_geometry()
    pd_hrr = float(data.reg("hrr.power")) * 1e6 / g["volume"]
    qt = heating()["thin"]
    qc = {m: with_error(kept(), "cylinder0", m)[0] for m in ("water", "Al")}
    o = data.reg("compare23.osiris")
    m = data.reg("compare23.mnr")
    r = data.reg("compare23.rsg_gas")
    v_o = o["core_cm"][0] * o["core_cm"][1] * o["core_cm"][2]
    pd_o = o["power_MW"] * 1e6 / v_o
    v_m = m["n_assemblies"] * m["cell_cm"][0] * m["cell_cm"][1] * m["cell_cm"][2]
    pd_m = m["power_MW"] * 1e6 / v_m
    v_r = r["n_positions"] * r["cell_cm"][0] * r["cell_cm"][1] * r["cell_cm"][2]
    pd_r = r["power_MW"] * 1e6 / v_r
    rep = Report()
    rep.line("Published gamma heating scaled to HRR power density (106.9 W/cm3)")
    rows = [["OSIRIS core max", o["power_MW"], pd_o, o["q_max_W_g"], o["q_max_W_g"] * pd_hrr / pd_o],
            ["MNR reflector lo", m["power_MW"], pd_m, m["q_W_g"][0], m["q_W_g"][0] * pd_hrr / pd_m],
            ["MNR reflector hi", m["power_MW"], pd_m, m["q_W_g"][1], m["q_W_g"][1] * pd_hrr / pd_m],
            ["RSG-GAS CIP (Al)", r["power_MW"], pd_r, r["q_Al_W_g"], r["q_Al_W_g"] * pd_hrr / pd_r]]
    rep.table(["source / position", "MW", "W/cm3", "q W/g", "scaled W/g"], rows,
              ["", ".0f", ".1f", ".2f", ".2f"])
    rep.kv("HRR power density", pd_hrr, ".1f", "W/cm3")
    rep.line()
    rep.line("Photon Monte Carlo of the chapter (midplane)")
    rep.kv("uniform core without a trap, centre, water", qc["water"], ".3f", "W/g")
    rep.kv("uniform core without a trap, centre, Al", qc["Al"], ".3f", "W/g")
    rep.kv("trap centre, Al", qt["Al"], ".3f", "W/g")
    rep.kv("model trap Al / scaled RSG-GAS", qt["Al"] / (r["q_Al_W_g"] * pd_hrr / pd_r), ".3f")
    rep.kv("model core water / scaled OSIRIS max", qc["water"] / (o["q_max_W_g"] * pd_hrr / pd_o), ".3f")
    save(rep, "l_compare")


if __name__ == "__main__":
    main()
