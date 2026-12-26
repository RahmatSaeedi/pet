"""Lessons 21-b: Newton's law of cooling and the film, the hydraulic
diameter, and the dimensionless groups (outputs l_film.txt, l_hydraulic.txt,
l_groups.txt). Benchmark geometry and flow (TECDOC-233/643), NIST water at
1.7 bar (water13). Teaching results - not design values."""
from __future__ import annotations

import common as c
import model
from common import Report, R


def mean_state():
    """Mean channel at 10 MW: coolant at the mean of inlet and outlet."""
    g = c.geometry()
    s = c.reference()
    v = c.v551()                  # 551-channel estimate (Ch 13 basis)
    rho_in = c.props(s["T_in"], "rho")
    mdot_core = rho_in * s["Q"]
    cp_in = c.props(s["T_in"] + 5.0, "cp")
    dT_core = s["P"] / (mdot_core * cp_in)
    Tm = s["T_in"] + 0.5 * dT_core
    rho, mu, k, cp = (c.props(Tm, x) for x in ("rho", "mu", "k", "cp"))
    re = model.reynolds(rho, v, g["Dh"], mu)
    pr = model.prandtl(cp, mu, k)
    nu = model.nu_dittus_boelter(re, pr)
    h = model.h_from_nu(nu, k, g["Dh"])
    A_heat = g["n_plates"] * 2 * g["meat_width"] * g["H"]
    q_all = s["P"] / A_heat
    q_clad = s["fuel_fraction"] * q_all
    return {"g": g, "s": s, "v": v, "dT_core": dT_core, "Tm": Tm, "rho": rho,
            "mu": mu, "k": k, "cp": cp, "re": re, "pr": pr, "nu": nu, "h": h,
            "q_all": q_all, "q_clad": q_clad, "A_heat": A_heat}


def film():
    m = mean_state()
    rep = Report()
    rep.line("Film picture of the HRR mean channel at 10 MW (teaching model)")
    rep.kv("mean coolant temperature", m["Tm"], ".2f", "C")
    rep.kv("h, Dittus-Boelter at the mean", m["h"], ".0f", "W/(m2 K)")
    rep.kv("water conductivity k", m["k"], ".4f", "W/(m K)")
    rep.kv("mean heat flux, all of P", m["q_all"] / 1e3, ".1f", "kW/m2")
    rep.kv("mean heat flux through the clad", m["q_clad"] / 1e3, ".1f", "kW/m2")
    dT = m["q_clad"] / m["h"]
    rep.kv("film drop q''/h (clad flux)", dT, ".2f", "K")
    delta = m["k"] / m["h"]
    rep.kv("equivalent still film k/h", delta * 1e6, ".1f", "micrometre")
    rep.kv("  as a fraction of the gap", delta / m["g"]["gap"], ".4f")
    q_hot = m["q_clad"] * R("hrr.hcf_radial_local") * R("hrr.hcf_axial") \
        * R("hrr.hcf_engineering")
    rep.kv("hot-spot heat flux (x 2.520)", q_hot / 1e3, ".1f", "kW/m2")
    rep.kv("hot-spot film drop with the mean h", q_hot / m["h"], ".2f", "K")
    h_still = m["k"] / (m["g"]["gap"] / 2)
    rep.kv("still water to the mid-plane, k/(g/2)", h_still, ".0f", "W/(m2 K)")
    rep.kv("  film drop at the hot spot", q_hot / h_still, ".0f", "K")
    rep.line()
    rep.line("two velocity bases of the mean channel (same T, Dittus-Boelter):")
    g = m["g"]
    v20 = c.ch20()["v"]
    re20 = model.reynolds(m["rho"], v20, g["Dh"], m["mu"])
    h20 = model.h_from_nu(model.nu_dittus_boelter(re20, m["pr"]), m["k"], g["Dh"])
    rep.kv("  Ch 20 channel velocity: v, Re, h", f"{v20:.3f}  {re20:.0f}  {h20:.0f}")
    rep.kv("  551 channels, no bypass: v, Re, h", f"{m['v']:.3f}  {m['re']:.0f}  {m['h']:.0f}")
    rep.kv("  film drop and k/h at the Ch 20 velocity",
           f"{m['q_clad'] / h20:.2f} K  {m['k'] / h20 * 1e6:.1f} um")
    rep.line()
    rep.line("h at other velocities, Ch 20 base (same temperature): DB ~ v^0.8, and")
    rep.line("the rule of lesson c-limits (min(DB, Gnielinski) below Re 1e4)")
    nu_lam = model.NU_LAM_UHF_2SIDES * g["Dh"] / g["Dh_slit"]
    rows = []
    for f in (0.25, 0.5, 0.75, 1.0, 1.25):
        v = v20 * f
        re = model.reynolds(m["rho"], v, g["Dh"], m["mu"])
        h = h20 * f ** 0.8
        hr = model.h_from_nu(model.nu_rule(re, m["pr"], nu_lam), m["k"], g["Dh"])
        rows.append([f, v, re, h, m["q_clad"] / h, hr, m["q_clad"] / hr])
    rep.table(["v/v_nom", "v m/s", "Re", "h DB", "film K", "h rule", "film K"], rows,
              [".2f", ".3f", ".0f", ".0f", ".2f", ".0f", ".2f"])
    rep.save("companion/ch21/expected/l_film.txt")
    return m


def hydraulic():
    m = mean_state()
    g = m["g"]
    rep = Report()
    rep.line("Hydraulic diameter of the HRR plate channel (benchmark geometry)")
    rep.kv("gap g", g["gap"] * 1e3, ".2f", "mm")
    rep.kv("width between side plates w", g["width"] * 1e3, ".1f", "mm")
    rep.kv("meat (heated) width per face", g["meat_width"] * 1e3, ".1f", "mm")
    rep.kv("flow area A = g w", g["A"] * 1e6, ".2f", "mm2")
    rep.kv("wetted perimeter 2 (g + w)", g["Pw"] * 1e3, ".2f", "mm")
    rep.kv("hydraulic diameter 4A/Pw", g["Dh"] * 1e3, ".3f", "mm")
    rep.kv("thin-slit limit 2g", g["Dh_slit"] * 1e3, ".3f", "mm")
    rep.kv("  ratio D_h / 2g", g["Dh"] / g["Dh_slit"], ".4f")
    rep.kv("heated perimeter 2 x meat width", g["Ph"] * 1e3, ".1f", "mm")
    rep.kv("heated diameter 4A/Ph", g["Dhe"] * 1e3, ".3f", "mm")
    rep.kv("length / D_h", g["H"] / g["Dh"], ".1f")
    rep.line()
    s = m["s"]
    rep.kv("channels (one per plate)", g["n_plates"], "d")
    rep.kv("total flow", s["Q"] * 3600, ".0f", "m3/h")
    rep.kv("mean channel velocity (551 channels)", m["v"], ".3f", "m/s")
    h20 = c.ch20()
    rep.kv("Ch 20: inner channel, standard element", h20["v"], ".3f", "m/s")
    if h20["v_outer"]:
        rep.kv("Ch 20: outer channel / control element", f"{h20['v_outer']:.3f} / {h20['v_ctl']:.3f}", unit="m/s")
        rep.kv("Ch 20: bypass fraction", h20["bypass"], ".4f")
    rows = []
    G = m["rho"] * m["v"]          # mass flux (velocity given at the mean temperature), constant
    for name, T in (("inlet", s["T_in"]), ("mean", m["Tm"]),
                    ("outlet", s["T_in"] + m["dT_core"])):
        rho, mu = c.props(T, "rho"), c.props(T, "mu")
        rows.append([name, T, G, G / rho, G * g["Dh"] / mu])
    rep.table(["where", "T C", "G kg/m2s", "v m/s", "Re"], rows,
              ["", ".2f", ".0f", ".4f", ".0f"])
    # force balance illustration: wall shear from the Blasius friction factor
    f = model.f_blasius(m["re"])
    dyn = 0.5 * m["rho"] * m["v"] ** 2
    tau = f / 4.0 * dyn
    dp = 4.0 * tau * g["H"] / g["Dh"]
    rep.line()
    rep.line("force balance with a smooth-channel friction factor (illustration;")
    rep.line("the channel pressure drop itself is Chapter 20's result)")
    rep.kv("Blasius f at the mean Re", f, ".5f")
    rep.kv("dynamic pressure rho v^2/2", dyn, ".0f", "Pa")
    rep.kv("wall shear tau_w = (f/4) rho v^2/2", tau, ".2f", "Pa")
    rep.kv("friction drop 4 tau_w H / D_h", dp / 1e3, ".2f", "kPa")
    rep.save("companion/ch21/expected/l_hydraulic.txt")


def groups():
    m = mean_state()
    g = m["g"]
    rep = Report()
    rep.line("Dimensionless groups of the mean channel and a scaled test")
    rep.kv("Re = rho v D_h / mu", m["re"], ".0f")
    rep.kv("Pr = cp mu / k", m["pr"], ".3f")
    rep.kv("Nu (Dittus-Boelter)", m["nu"], ".2f")
    rep.kv("h = Nu k / D_h", m["h"], ".0f", "W/(m2 K)")
    # a 3x larger test channel with water at the same temperature:
    scale = 3.0
    v_t = m["v"] / scale              # same Re
    h_t = m["nu"] * m["k"] / (g["Dh"] * scale)
    rep.line()
    rep.line("test channel 3 x larger, same water and temperature, same Re:")
    rep.kv("velocity needed", v_t, ".3f", "m/s")
    rep.kv("same Nu -> h in the test", h_t, ".0f", "W/(m2 K)")
    rep.kv("h ratio reactor / test", m["h"] / h_t, ".3f")
    rep.save("companion/ch21/expected/l_groups.txt")


if __name__ == "__main__":
    film()
    hydraulic()
    groups()
