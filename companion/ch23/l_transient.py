"""Lesson sec-ch23-h-transient and WE 23-6: transients of the TeO2 capsule.
Lumped heat capacity and time constant (Ch 13 lump), Biot number, a radial
implicit finite-volume transient for comparison, loss of forced cooling at
power and with a simultaneous shutdown. The delayed gamma after shutdown is
Chapter 22's ENDF/B-VIII.0 summation, read by name (summation.py); the
Way-Wigner law of eq-ch23-ww is run once more for comparison only.

    python companion/ch23/l_transient.py
"""
import contextlib
import io
import math
import os

import numpy as np

from common import Report, data, fission_energy, model, prop, save, t23, write_csv
import capsule
import summation
import l_photon_mc
from l_capture import budget
from l_source import sources


def lumped_params(src: dict, c: dict) -> dict:
    tg = src["targets"]["TeO2"]
    cp_t = float(data.reg("ch23.target_props")["TeO2"]["cp_J_gK"])
    length = tg["L"] / 100.0
    m_t = 20.0
    m_w = prop("Al6061", "density") * 1e3 * math.pi * (c["r_o"] ** 2 - c["r_i"] ** 2) * length * 1e3
    cap = m_t * cp_t + m_w * prop("Al6061", "cp")          # J/K
    p = c["q1"] * length + c["q1_w"] * length               # W
    ua = p / (0.5 * (c["t_c"] + c["t_s"]) - c["t_b"])       # mean target T to bulk
    return {"m_t": m_t, "m_w": m_w, "C": cap, "P": p, "UA": ua, "tau": cap / ua, "cp_t": cp_t,
            "L": length}


def implicit_fv(r: float, k: float, rho_cp: float, q3: float, h: float, t_b: float,
                n: int, dt: float, t_end: float, q3_of_t=None, h_of_t=None, h_init=None):
    """Radial implicit-Euler finite volumes, constant k, Robin boundary. If
    h_init is given the start is the steady profile with that h (otherwise
    the target starts at the coolant temperature)."""
    edges = np.linspace(0.0, r, n + 1)
    rc = 0.5 * (edges[1:] + edges[:-1])
    vol = 0.5 * (edges[1:] ** 2 - edges[:-1] ** 2)
    if h_init is None:
        t = np.full(n, t_b)
    else:
        t = t_b + q3 * r / (2 * h_init) + q3 * (r ** 2 - rc ** 2) / (4 * k)
    times, centre = [0.0], [t[0] + (q3 * rc[0] ** 2 / (4 * k) if h_init else 0.0)]
    steps = int(round(t_end / dt))
    for s in range(1, steps + 1):
        tt = s * dt
        qq = q3 if q3_of_t is None else q3_of_t(tt)
        hh = h if h_of_t is None else h_of_t(tt)
        a, b, c, d = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
        cap = rho_cp * vol / dt
        b += cap
        d += cap * t + qq * vol
        for i in range(n - 1):
            g = k / math.log(rc[i + 1] / rc[i])
            b[i] += g
            c[i] -= g
            b[i + 1] += g
            a[i + 1] -= g
        res = math.log(r / rc[-1]) / k + (1.0 / (hh * r) if hh > 0 else 1e30)
        b[-1] += 1.0 / res
        d[-1] += t_b / res
        t = model.thomas(a, b, c, d)
        times.append(tt)
        centre.append(t[0] + qq * rc[0] ** 2 / (4 * k))
    return np.array(times), np.array(centre)


def main() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    c = capsule.chain("TeO2", src=src)
    lp = lumped_params(src, c)
    rep = Report()
    rep.line("Lumped model of the TeO2 capsule (target + Al wall)")
    rep.kv("target mass, cp (Dulong-Petit)", f"{lp['m_t']:.1f} g, {lp['cp_t']:.3f}", "", "J/(g K)")
    rep.kv("Al wall mass", lp["m_w"], ".2f", "g")
    rep.kv("heat capacity C", lp["C"], ".2f", "J/K")
    rep.kv("power P (target + wall)", lp["P"], ".2f", "W")
    rep.kv("mean target T - bulk (steady)", lp["P"] / lp["UA"], ".2f", "K")
    rep.kv("UA = P / (T_mean - T_b)", lp["UA"], ".4f", "W/K")
    rep.kv("time constant tau = C/UA", lp["tau"], ".2f", "s")
    k_eff = c["q1"] / (4 * math.pi * (c["t_c"] - c["t_s"]))    # uniform source, same steady centre
    h_r = 1.0 / (2 * math.pi * c["r_t"] * ((c["t_s"] - c["t_b"]) / (c["q1"] + 0.0)))
    rep.kv("outside conductance on R", h_r, ".1f", "W/(m2 K)")
    rep.kv("kappa for the radial model (uniform source, same centre)", k_eff, ".4f", "W/(m K)")
    rep.kv("Biot number h R / kappa", model.biot(h_r, c["r_t"], k_eff), ".2f")
    rep.kv("inside / outside resistance = Bi/2", 0.5 * model.biot(h_r, c["r_t"], k_eff), ".2f")
    q_ad = c["q"]
    rep.kv("adiabatic rate q/c_p (target)", model.adiabatic_rate(q_ad, lp["cp_t"]), ".3f", "K/s")
    c_t = lp["m_t"] * lp["cp_t"]
    ua_t = c["q1"] * lp["L"] / (0.5 * (c["t_c"] + c["t_s"]) - c["t_b"])
    rep.kv("target-only capacity", c_t, ".2f", "J/K")
    rep.kv("target-only tau (target power only)", c_t / ua_t, ".2f", "s")
    save(rep, "l_lumped")
    rep = Report()
    rho_cp = 4.13e3 * lp["cp_t"] * 1e3       # J/(m3 K)
    times, tc = implicit_fv(c["r_t"], k_eff, rho_cp, c["q3"], h_r, c["t_b"], 40, 0.5, 600.0)
    tc_inf = c["t_b"] + c["q3"] * c["r_t"] / (2 * h_r) + c["q3"] * c["r_t"] ** 2 / (4 * k_eff)
    rise = tc - c["t_b"]
    t63 = float(np.interp(0.632 * (tc_inf - c["t_b"]), rise, times))
    rep.line("Start-up step: radial finite volumes against the lumped model")
    rep.kv("centre steady (this model)", tc_inf, ".2f", "C")
    rep.kv("time to 63.2 % of the centre rise", t63, ".1f", "s")
    rep.kv("lumped tau", lp["tau"], ".1f", "s")
    rep.kv("diffusion time R^2 rho cp / kappa", c["r_t"] ** 2 * rho_cp / k_eff, ".1f", "s")
    for tt in (10, 30, 60, 120, 300):
        rep.kv(f"centre at {tt} s", float(np.interp(tt, times, tc)), ".2f", "C")
    save(rep, "l_startup")
    # loss of forced flow (h -> f h) at power, and with shutdown at t = 0
    rep = Report()
    e = fission_energy()
    b = budget()
    s_ph = b["photons"] / b["total"]
    g_share = e["EGD"] / (e["EGD"] + e["EB"])
    t_op = float(t23("history")["t_operate_d"]) * 86400.0
    qg_all = src["targets"]["TeO2"]["q_g"]
    ph = l_photon_mc.heating()
    q_trap_h = qg_all * ph["add"]["TeO2"] / (ph["main"]["TeO2"] + ph["add"]["TeO2"])
    qg = qg_all - q_trap_h          # trap-water capture photons stop with the neutrons

    def q_scram_ww(tt):
        frac = model.way_wigner(max(tt, 1.0), t_op) * g_share / s_ph
        return qg * frac * 4.13e6            # W/m3, gamma only (teaching law)

    def q_scram(tt):
        return qg * summation.of_photons(tt) * 4.13e6   # W/m3, Ch 22 summation

    rep.line("Loss of forced cooling (outside conductance x f) at t = 0")
    rows = []
    out = []
    for f in t23("transient")["h_residual_fraction"]:
        for scram in (False, True):
            hfun = (lambda tt, f=f: h_r * f)
            qfun = q_scram if scram else None
            hh = h_r * f
            tm, tcc = implicit_fv(c["r_t"], k_eff, rho_cp, c["q3"], max(hh, 1e-9), c["t_b"], 30, 1.0,
                                  600.0, q3_of_t=qfun, h_of_t=None, h_init=h_r)
            vals = [float(np.interp(x, tm, tcc)) for x in (10, 60, 300)]
            vals = [f"{v:.1f}" if v < 733.0 else "> 733" for v in vals]
            rows.append([f, "yes" if scram else "no"] + vals)
            out.append((f, scram, tm, tcc))
    rep.table(["h factor", "shutdown", "T_c 10 s", "T_c 60 s", "T_c 300 s"], rows,
              [".1f", "", "", "", ""])
    tm, tcc = out[4][2], out[4][3]
    t_melt = float(__import__("common").prop("TeO2", "melting_C"))
    rep.kv("h = 0 at power: centre reaches 733 C at", float(np.interp(t_melt, tcc, tm)), ".1f", "s")
    rep.line("(melting temperature of TeO2 is a material property, not a limit;")
    rep.line(" the constant-kappa model is meaningless above it)")
    rep.kv("delayed gamma fraction at 60 s (Ch 22)", q_scram(60) / (qg * 4.13e6), ".4f")
    rep.kv("trap-water capture photons in the TeO2 heating (stop at shutdown)", q_trap_h, ".3f", "W/g")
    rep.kv("photon heating that decays after shutdown", qg, ".3f", "W/g")
    q3, r, k = c["q3"], c["r_t"], k_eff
    t_mean0 = c["t_b"] + q3 * r / (2 * h_r) + q3 * r ** 2 / (8 * k)      # area mean of the start profile
    rate = model.adiabatic_rate(c["q"], lp["cp_t"])
    rep.kv("mean target temperature at the start", t_mean0, ".1f", "C")
    rep.kv("centre at the start", c["t_c"], ".1f", "C")
    rep.kv("hand count from the mean: (733 - mean)/rate", (t_melt - t_mean0) / rate, ".1f", "s")
    rep.kv("hand count from the centre: (733 - centre)/rate", (t_melt - c["t_c"]) / rate, ".1f", "s")
    rep.kv("diffusion time R^2 rho cp / kappa", r ** 2 * rho_cp / k, ".1f", "s")
    frac60 = q_scram(60) / (src["targets"]["TeO2"]["q"] * 4.13e6)
    rep.kv("shutdown, full cooling: heating at 60 s / heating at power", frac60, ".4f")
    rep.kv("  quasi-steady centre at 60 s", c["t_b"] + (c["t_c"] - c["t_b"]) * frac60, ".1f", "C")
    ts = np.linspace(1.0, 60.0, 237)
    avg = (summation.of_photons(1.0) * 1.0 + np.trapezoid([summation.of_photons(x) for x in ts], ts)) / 60.0
    rep.kv("no cooling, shutdown: mean delayed fraction over 0-60 s", avg, ".3f")
    rep.kv("  hand: mean target T at 60 s = mean + qg avg 60/cp", t_mean0 + qg * avg * 60.0 / lp["cp_t"], ".1f", "C")
    tm, tcc = implicit_fv(c["r_t"], k_eff, rho_cp, c["q3"], 1e-9, c["t_b"], 30, 1.0,
                          600.0, q3_of_t=q_scram_ww, h_of_t=None, h_init=h_r)
    rep.kv("h = 0 with shutdown, Way-Wigner: T_c 300 s", float(np.interp(300, tm, tcc)), ".1f", "C")
    cool = c["cool"]
    re10 = cool["Re"] / 10.0
    import importlib.util as _iu
    _sp = _iu.spec_from_file_location("model21", os.path.join(os.path.dirname(__file__), "..", "ch21", "model.py"))
    m21 = _iu.module_from_spec(_sp)
    _sp.loader.exec_module(m21)
    nu_lam = m21.NU_LAM_UHF_1SIDE                       # flat channel, one wall heated (Ch 21)
    h_lam = nu_lam * cool["props"]["k"] / cool["D_h"]
    q2 = (c["q1"] + c["q1_w"]) / (2 * math.pi * c["r_o"])
    film = q2 / h_lam
    rise1 = (c["q1"] + c["q1_w"]) * lp["L"] / (cool["mdot"] * cool["props"]["cp"])
    rise10 = rise1 * 10.0
    t_sat = float(data.reg("water13.t_sat_C"))
    rep.line("Flow only to 1/10 of its value: laminar, outside Dittus-Boelter")
    rep.kv("Re at 1/10 of the flow", re10, ".0f")
    rep.kv("laminar Nu, flat channel heated on one side (Ch 21)", nu_lam, ".3f")
    rep.kv("laminar h = Nu k / D_h", h_lam, ".0f", "W/(m2 K)")
    rep.kv("film dT, laminar", film, ".1f", "K")
    rep.kv("outer wall, laminar (bulk + rise + film)", c["t_b"] + rise10 + film, ".1f", "C")
    rep.kv("saturation temperature at 1.7 bar", t_sat, ".2f", "C")
    h_star = q2 / (t_sat - c["t_b"] - rise1)
    rep.kv("inverse: h that brings the outer wall to saturation", h_star, ".0f", "W/(m2 K)")
    rep.kv("  that is h at full flow divided by", c["h"] / h_star, ".1f")
    sc = data.reg("ch21_water.sat_curve")
    i = sc["p_bar"].index(1.7)
    slope = (sc["T_C"][i + 1] - sc["T_C"][i - 1]) / (sc["p_bar"][i + 1] - sc["p_bar"][i - 1])
    rep.kv("saturation slope near 1.7 bar (NIST, Ch 21)", slope * 0.1, ".2f", "K per 0.1 bar")
    save(rep, "l_loss")
    sel = [o for o in out if (o[0] in (0.0, 1.0))]
    rows = []
    for i, tt in enumerate(sel[0][2][::10]):
        rows.append([float(tt)] + [float(o[3][::10][i]) for o in sel])
    write_csv("transient", ["t", "f1_power", "f1_scram", "f0_power", "f0_scram"], rows)


if __name__ == "__main__":
    main()
