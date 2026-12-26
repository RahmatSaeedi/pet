"""Lesson sec-ch23-b-delayed: prompt and delayed gamma heating in time.
Way-Wigner decay power (quoted form, eq-ch23-ww), its gamma part, the
build-up during operation and the fall after shutdown, against the
ENDF/B-VIII.0 equilibrium delayed energy (EGD + EB).

    python companion/ch23/l_delayed.py
"""
import numpy as np

from common import Report, fission_energy, model, save, t23, write_csv
from l_capture import budget


def main() -> None:
    e = fission_energy()
    er = e["ER"]
    g_share = e["EGD"] / (e["EGD"] + e["EB"])
    h = t23("history")
    t_op = h["t_operate_d"] * 86400.0
    rep = Report()
    rep.line("Delayed energy at equilibrium (ENDF/B-VIII.0 MT458)")
    rep.kv("(EGD + EB)/ER", (e["EGD"] + e["EB"]) / er, ".4f")
    rep.kv("EGD/ER (delayed gammas)", e["EGD"] / er, ".4f")
    rep.kv("EGP/ER (prompt gammas)", e["EGP"] / er, ".4f")
    rep.kv("gamma part of delayed energy", g_share, ".4f")
    rep.line()
    rep.line("Way-Wigner: P_d/P_0 = 0.0622 [t^-0.2 - (t+T)^-0.2], T = "
             f"{h['t_operate_d']:.0f} d")
    b = budget()
    s_ph = b["photons"] / b["total"]
    rows = []
    for t in h["t_after_s"]:
        pd = model.way_wigner(t, t_op)
        rows.append([t, pd, pd * g_share, pd * g_share / s_ph])
    rep.table(["t after s", "P_d/P_0", "gamma part", "of power-on photons"], rows,
              [".0f", ".5f", ".5f", ".4f"])
    rep.kv("photon share at power (l_capture)", s_ph, ".4f")
    rep.line()
    rep.line("Build-up during operation (delayed power, short cut-off 1 s)")
    rows = []
    for t_on, lab in [(60.0, "1 min"), (3600.0, "1 h"), (86400.0, "1 d"),
                      (7 * 86400.0, "7 d"), (t_op, "30 d")]:
        b = model.delayed_buildup(t_on)
        rows.append([lab, b, b / model.delayed_buildup(1e12)])
    rep.table(["after start", "P_d/P_0", "of equilibrium"], rows, ["", ".5f", ".4f"])
    rep.kv("after 1e12 s of operation", model.delayed_buildup(1e12), ".4f")
    rep.line()
    rep.line("Burst response 0.2 c t^-1.2 (per unit fission energy, 1/s)")
    for t in (1.0, 10.0, 100.0):
        rep.kv(f"t = {t:.0f} s", model.way_wigner_rate(t), ".5f", "1/s")
    tt = np.logspace(0, 6, 61)
    write_csv("delayed", ["t", "pd", "gamma"],
              [[float(t), model.way_wigner(t, t_op), model.way_wigner(t, t_op) * g_share]
               for t in tt])
    save(rep, "l_delayed")


if __name__ == "__main__":
    main()
