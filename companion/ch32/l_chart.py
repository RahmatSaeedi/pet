"""The time chart: air-kerma rate at 1 m of every photon source of the chapter
against the time since the source stopped being fed. Writes the curves
(diagrams/data/ch32-chart.csv, ch32-chart-spent.csv comes from l_g_spent) and
the table 'who is first when'."""
import math

import numpy as np

import common as c
import l_e_struct as st
import l_puzzle as pz
import model as m

d = "companion/ch32/expected/"
B_TC = c.printed("companion/ch04/expected/lesson_twomember.txt", "b (total feeding of Tc-99m)")


def dec(n, A_MBq):
    lam, G = c.lam(n), c.gamma_K(n)
    return lambda t: A_MBq * G * math.exp(-lam * t)


def moly(A_MBq, washed=False):
    """Mo-99 with Tc-99m. The capsule keeps the daughter made during the
    irradiation (Chapter 25: seven days); a washed column starts without it."""
    lm, lt = c.lam("Mo-99"), c.lam("Tc-99m")
    T = c.ho(25, "mo_ng.Mo-99.phi_th_trap.basis.t_irr_d") * 86400.0
    R = 0.0 if washed else m.daughter_ratio(lm, lt, B_TC, T)

    def f(t):
        a1, a2 = m.pair(A_MBq, R * A_MBq, lm, lt, B_TC, t)
        return a1 * c.gamma_K("Mo-99") + a2 * c.gamma_K("Tc-99m")
    return f


sp = np.loadtxt(c.ROOT + "/diagrams/data/ch32-chart-spent.csv", delimiter=",", skiprows=1)


def spent(t):
    if t < sp[0, 0]:
        return float("nan")
    return float(np.exp(np.interp(math.log(t), np.log(sp[:, 0]), np.log(sp[:, 1]))))


tgt = c.ho(28, "yield.O18.F-18.after_foil.EOB_1h_50uA_per_target") * 1e3
eob = lambda k: c.ho(25, k) * 1e3
co58, co57 = (dec(n, c.ho(29, f"activation.Havar.{n.replace('-', '')}_after_year")) for n in ("Co-58", "Co-57"))
mc = c.load(32, "l_patient_mc").result()["12"]["near_all"]
A_up = c.printed_col(d + "l_j_patient.txt", "end of uptake", 2)
A_LU = eob("lu_direct.Lu-177.phi_th_trap.eob.A_GBq")
LUM = c.data.nuclear()["lu177m_iaea"]                  # the 160 d isomer, ENSDF lines
G_LUM = c.m.air_kerma_constant(LUM["lines"], *c.air())
L_LUM = math.log(2) / (LUM["half_life_d"] * 86400)
A_LUM = A_LU * c.ho(25, "lu_direct.Lu-177.phi_th_trap.eob.ratio_177m_177")
g_lu = dec("Lu-177", A_LU)


def g_lum(t):
    return A_LUM * G_LUM * math.exp(-L_LUM * t)


def lutetium(t):
    """Lu-177 and its long-lived isomer Lu-177m (Chapter 25)."""
    return g_lu(t) + g_lum(t)


SRC = {
    "spent": ("one spent fuel assembly", spent),
    "pipe": ("outlet pipe, N-16", pz.pipe),
    "lu": ("Lu-177 capsule", lutetium),
    "cu": ("Cu-64 capsule", dec("Cu-64", eob("cu_ng.Cu-64.phi_th_trap.eob.A_GBq"))),
    "mo": ("Mo-99 capsule with its Tc-99m", moly(eob("mo_ng.Mo-99.phi_th_trap.eob.A_GBq"))),
    "f18": ("two cyclotron targets, F-18", dec("F-18", 2 * tgt)),
    "foil": ("window foil, Co-58, Co-57", lambda t: co58(t) + co57(t)),
    "argon": ("Ar-41 of the beam tube", dec("Ar-41", c.printed(d + "l_d4_offaxis.txt", "Ar-41 per s, cross-section integrated") / 1e6)),
    "patient": ("one PET patient", lambda t: dec("F-18", A_up)(t) * mc),
    "bolt": ("bolt, just out", lambda t: sum(st.bolt_kerma(t).values())),
    "boltold": ("bolt, out for a year", pz.bolt),
}


def main():
    ts = np.geomspace(1.0, 9.46728e8, 181)
    np.savetxt(c.ROOT + "/diagrams/data/ch32-chart.csv",
               np.column_stack([ts] + [[max(f(t), 1e-9) if t >= 86400 or k != "spent" else float("nan") for t in ts]
                                       for k, (_, f) in SRC.items()]),
               delimiter=",", header="s," + ",".join(SRC), comments="", fmt="%.5g")
    q = c.reg("chart_times")
    r = c.Report()
    r.line("uGy/h at 1 m, bare point source (pipe: line source at its maximum)")
    for a, b in ((0, 4), (4, 8)):
        r.table(["source"] + q["label"][a:b], [[k] + [f(t) for t in q["seconds"][a:b]] for k, (_, f) in SRC.items()],
                [""] + [".2e"] * 4)
        r.line()
    r.line()
    for lab, t in zip(q["label"], q["seconds"]):
        o = sorted(((f(t), k) for k, (_, f) in SRC.items() if k != "boltold" and f(t) > 1e-3), reverse=True)
        r.line(f"{lab:>5}: " + " > ".join(k for _, k in o))
    yr = 31557600.0
    r.line()
    r.kv("Lu-177m in the capsule, end of irradiation", A_LUM / 1e3, ".3f", "GBq")
    r.kv("Gamma_K of Lu-177m, 160 d isomer", G_LUM, ".4f", "uGy m2/(MBq h)")
    r.kv("Lu-177m, uGy/h at 1 m, end of irradiation", g_lum(0.0), ".1f")
    r.kv("Lu-177m, uGy/h at 1 m, a year later", g_lum(yr), ".1f")
    r.kv("Lu-177 equals Lu-177m after", math.log(g_lu(0.0) / g_lum(0.0)) / (c.lam("Lu-177") - L_LUM) / 86400, ".0f", "d")
    r.line("order of strength; sources below 1e-3 uGy/h are left out")
    r.save(c.out("l_chart"))


if __name__ == "__main__":
    main()
