r"""Lessons g (water): consumption, cycles of concentration, scale and fouling.

The 100 and 400 mg/L of A-964 are CLASSROOM numbers for a single imagined dissolved species;
no water-quality limit of any standard appears here."""
from __future__ import annotations

import common as c
import s49_d
import s49_h
import model as m
from homayoun.report import Report

A = c.AIR


def out(name):
    return f"companion/ch49/expected/{name}.txt"


# [start: water]
@c.memo
def water(save=False):
    # the run with the duty held at ten megawatts (range 7.21 K), not the run with the hot water held
    E = s49_d.base()["E"]
    E_latent = s49_d.cost()["E_latent"]
    Dd = s49_h.drift()["D"]
    rho = c.water(c.T_SEC_IN, "rho")
    res = {"E": E, "E_latent": E_latent, "E_over_L": E / c.M_SEC, "E_m3h": E * 3600 / rho,
           "E_m3_day": E * 86400 / rho, "per_MWh": E * 3600 / (c.Q_DUTY / 1e6), "D": Dd,
           "sens_share": 1 - E / E_latent}
    if save:
        r = Report()
        r.line("Chapter 49, lesson g: how much water the tower evaporates")
        r.kv("circulating water L", c.M_SEC, ".2f", "kg/s")
        r.kv("evaporation E (marching model)", E, ".4f", "kg/s")
        r.kv("E if all heat were latent", E_latent, ".4f", "kg/s")
        r.kv("share of heat leaving as sensible", res["sens_share"] * 100, ".2f", "% of latent-only E")
        r.kv("E / L", res["E_over_L"] * 100, ".3f", "%")
        r.kv("E", res["E_m3h"], ".3f", "m3/h")
        r.kv("E at full duty over a day", res["E_m3_day"], ".1f", "m3/day")
        r.kv("E per MWh of heat rejected", res["per_MWh"] / rho, ".3f", "m3/MWh")   # same rho as E_m3h
        r.kv("drift D (lesson h2)", Dd, ".5f", "kg/s")
        r.kv("D / E", Dd / E * 100, ".3f", "%")
        r.save(out("l_g_water"))
    return res
# [end: water]


# [start: cycles]
@c.memo
def cycles(save=False):
    w = water()
    E, Dd = w["E"], w["D"]
    rows = []
    for C in c.WAT["cycles_list"]:
        b = m.cycles_balance(E, Dd, C)
        rows.append([C, b["B"], b["M"], b["M"] / E, b["B"] / E, c.WAT["c_makeup_mg_L"] * C,
                     c.WAT["c_makeup_mg_L"] * C / c.WAT["c_saturation_classroom_mg_L"]])
    rho = c.water(c.T_SEC_IN, "rho")
    Cmax = c.WAT["c_saturation_classroom_mg_L"] / c.WAT["c_makeup_mg_L"]
    # check the solute balance for the reference row: M c_m = (B + D) c_circuit
    C_ref = c.WAT["cycles_list"][2]
    b = m.cycles_balance(E, Dd, C_ref)
    solute_in = b["M"] * c.WAT["c_makeup_mg_L"]
    solute_out = (b["B"] + Dd) * C_ref * c.WAT["c_makeup_mg_L"]
    res = {"rows": rows, "Cmax": Cmax, "E": E, "D": Dd, "solute_in": solute_in, "solute_out": solute_out,
           "M_over_E_limit": None}
    if save:
        r = Report()
        r.line("Chapter 49, lesson g2: the make-up, blowdown, evaporation balance")
        r.kv("E", E, ".4f", "kg/s")
        r.kv("D", Dd, ".5f", "kg/s")
        r.line()
        r.table(["C", "B kg/s", "M kg/s", "M/E", "B/E", "c mg/L", "c/c_sat"], rows,
                [".1f", ".4f", ".4f", ".4f", ".4f", ".0f", ".3f"])
        r.line("(c_sat = classroom 400 mg/L of one imagined species; not a limit)")
        r.line()
        r.kv("classroom C_max = c_sat/c_make", Cmax, ".2f", "")
        r.kv("solute in, C = 4: M c_make", solute_in, ".2f", "(kg/s)(mg/L)")
        r.kv("solute out, C = 4: (B+D) c_circuit", solute_out, ".2f", "(kg/s)(mg/L)")
        r.save(out("l_g_cycles"))
    return res
# [end: cycles]


# [start: scale]
@c.memo
def scale(save=False):
    UA0 = c.ch48("exchanger.UA_required")
    plates = c.ch48("exchanger.plates_required")
    area = plates * float(c.HX48["plate_width_m"]) * float(c.HX48["plate_length_m"])
    U0 = UA0 / area
    Ch = c.ch48("balance.loop_mass_flow") * c.CP_PRIM
    Cc = c.M_SEC * c.CW_SEC
    Cmin = min(Ch, Cc)
    dTp = c.ch48("balance.loop_temperature_rise")

    def closed_loop(UA):
        ntu = UA / Cmin
        eps = c.m48.eff_counter(ntu, Cmin / max(Ch, Cc))
        kappa = eps * Cmin / Ch
        T_out = c.T_SEC_IN + (1 - kappa) * dTp / kappa
        return T_out, eps
    T0, e0 = closed_loop(UA0)
    rows = []
    k = c.SCALE["k_scale_W_mK"]
    for mm in c.SCALE["thickness_mm_list"]:
        Rs = mm * 1e-3 / k
        U = 1.0 / (1.0 / U0 + Rs)
        UA = U * area
        T, e = closed_loop(UA)
        rows.append([mm, Rs, U, UA / UA0, T, T - T0])
    Rfoul_allow = 2 * float(c.HX48["R_foul_each_side_m2K_W"])
    res = {"U0": U0, "area": area, "T0": T0, "rows": rows, "Rfoul_allow": Rfoul_allow, "e0": e0}
    if save:
        r = Report()
        r.line("Chapter 49, lesson g3: scale on the exchanger plates and the primary loop")
        r.kv("UA (Chapter 48 key)", UA0 / 1e6, ".5f", "MW/K")
        r.kv("plates (key) x plate area", area, ".2f", "m2")
        r.kv("design U = UA/area (has allowance)", U0, ".1f", "W/(m2 K)")
        r.kv("fouling allowance both sides (A-940)", Rfoul_allow, ".1e", "m2 K/W")
        r.kv("loop return T at design (closed loop)", T0, ".4f", "degC")
        r.line()
        r.table(["scale mm", "R_s m2K/W", "U", "UA/UA0", "return T C", "rise K"], rows,
                [".2f", ".2e", ".0f", ".4f", ".3f", ".3f"])
        r.line("(scale of conductivity 1 W/(m K) on the secondary side only)")
        r.save(out("l_g_scale"))
    return res
# [end: scale]


if __name__ == "__main__":
    water(True)
    cycles(True)
    scale(True)
    print("l_g: ok")
