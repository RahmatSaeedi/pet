"""Lessons 15-21: the tilted solid target and its chain of temperature
differences. Worked example 4 (expected/we4.txt)."""
from __future__ import annotations

import math

import setup29 as s
import t29chan as ch
import thermal as T
from setup29 import GEO, Report, m

SIN = math.sin(math.radians(GEO["grazing_deg"]))
WCH = GEO["channel_width_mm"] / 1e3          # m, plate and channel width
T_IN = GEO["t_water_in_C"]
T_PROP = 30.0       # C, water properties: a little above the inlet, because
#                     the water next to the wall is warmer (as Chapter 21)
MAT = {"Ni": "Ni", "Zn": "Zn", "Y": "Y"}


def zn_case(i_uA: float | None = None, el: str = "Zn", tilt: bool = True,
            w=None) -> dict:
    """Beam, geometry and fluxes of one solid target in its band."""
    i = s.I_SOLID if i_uA is None else i_uA
    ei, eo = w or s.windows()[el]
    sn = SIN if tilt else 1.0
    rt = m.rho_t(ei, eo, el) * ch.mass_factor(el, s.THETA[el])
    rho = s.RHO_EL[el] * ch.mass_factor(el, s.THETA[el])   # same atoms/cm3
    path = rt / rho                                         # cm along beam
    foot = s.AREA / sn                                      # cm2
    p, ptot = i * (ei - eo), i * ei
    wt = T.water_h(GEO["channel_v_m_s"], GEO["channel_gap_mm"] / 1e3, WCH, T_PROP)
    return {"i": i, "ei": ei, "eo": eo, "rt": rt, "path_mm": path * 10,
            "t_layer": path / 100 * sn, "foot": foot * 1e-4, "P": p,
            "P_tot": ptot, "q_mean": p / (foot * 1e-4),
            "q_peak": s.FB * p / (foot * 1e-4),
            "q_tot_peak": s.FB * ptot / (foot * 1e-4), "h": wt["h"],
            "w": wt, "k": s.K[MAT[el]], "el": el,
            "t_back": GEO["backing_mm"] / 1e3, "tin": T_IN,
            "tm": s.TMELT[el] - 273.15}


def steps(z: dict, whole_beam: bool = True, contact: float | None = None,
          k_back: float | None = None) -> dict:
    """The four temperature differences on the axis (K), one dimension:
    layer, contact, backing, water. The protons that leave the layer stop in
    the first tenths of a millimetre of copper, below the contact: layer and
    contact carry the layer's heat only, copper and water the whole beam."""
    rc = GEO["contact_R_m2K_W"] if contact is None else contact
    qb = z["q_tot_peak"] if whole_beam else z["q_peak"]
    return {"layer": m.layer_drop(z["q_peak"], z["t_layer"], z["k"]),
            "contact": z["q_peak"] * rc,
            "backing": qb * z["t_back"] / (k_back or s.K["Cu"]),
            "water": qb / z["h"]}


def chain(z: dict | None = None, whole_beam: bool = True, **kw) -> dict:
    z = z or zn_case()
    st = steps(z, whole_beam, **kw)
    ts = z["tin"] + sum(st.values())
    tw = z["tin"] + st["water"]
    qb = z["q_tot_peak"] if whole_beam else z["q_peak"]
    qo = T.onb_flux(z["h"], z["tin"], GEO["loop_bar"])
    ratio = qo / qb
    melt = (z["tm"] - z["tin"]) / (ts - z["tin"])
    return {"steps": st, "ts": ts, "tw": tw, "onb_ratio": ratio,
            "q_onb": qo, "melt_ratio": melt, "i_onb": z["i"] * ratio,
            "i_melt": z["i"] * melt}


def spread_chain(z: dict | None = None) -> dict:
    """The same chain with the copper and the water replaced by the
    two-dimensional answer (Gaussian across the plate)."""
    z = z or zn_case()
    st = steps(z)
    d = s.SPOT_MM / 1e3
    p2 = T.plate_2d(z["q_tot_peak"], d, WCH, z["t_back"], s.K["Cu"], z["h"],
                    sigma=d / 4)
    return {"2d": p2["max"], "1d": st["backing"] + st["water"],
            "ts": z["tin"] + st["layer"] + st["contact"] + p2["max"],
            "qw_max": float(p2["q_water"].max())}


def cooling() -> dict:
    o = {}
    for v in (1, 2, 3, 5, 8, 10):
        w = T.water_h(v, GEO["channel_gap_mm"] / 1e3, WCH, T_PROP)
        o[v] = (w["Re"], w["Nu"], w["h"], T.onb_flux(w["h"], T_IN,
                                                     GEO["loop_bar"]))
    return o


def transient() -> dict:
    z = zn_case()
    rc = s.RHO_EL["Cu"] * 1e3 * s.Rg("target29.specific_heat")["Cu"]
    tb, k = z["t_back"], s.K["Cu"]
    vol = tb * WCH * 0.065
    o = {"rho c": rc, "tau s": rc * tb / z["h"], "Bi": z["h"] * tb / k,
         "diffusion s": tb ** 2 * rc / k, "mass g": vol * s.RHO_EL["Cu"] * 1e6,
         "heating K/s": z["P_tot"] / (vol * rc)}
    o["time to zinc melting s"] = (z["tm"] - z["tin"]) / o["heating K/s"]
    o["film rise plate mean K"] = z["P_tot"] / (WCH * 0.065 * z["h"])
    return o


def we4() -> None:
    r = Report()
    z = zn_case()
    for k in ("ei", "eo", "rt", "path_mm", "t_layer", "foot", "P", "P_tot",
              "q_mean", "q_peak", "q_tot_peak", "h", "tm"):
        r.kv(k, z[k], ".5g")
    for k in ("Dh", "Re", "Pr", "Nu_DB", "Nu_Gn", "h_DB", "h_Gn", "rho", "mu",
              "k", "cp"):
        r.kv("water " + k, z["w"][k], ".5g")
    for name, c in (("whole beam (reference)", chain(z)),
                    ("layer heat only", chain(z, False)),
                    ("no contact resistance", chain(z, contact=0.0)),
                    ("niobium backing", chain(z, k_back=s.K["Nb"])),
                    ("not tilted", chain(zn_case(tilt=False)))):
        r.line(name)
        r.line("   " + "  ".join(f"{k} {v:.2f}" for k, v in
                                 c["steps"].items()) + f"  T_s {c['ts']:.1f}")
        r.line(f"   water wall {c['tw']:.1f} C, onset flux {c['q_onb']:.4g}, "
               f"ratio {c['onb_ratio']:.3f}")
        r.line(f"   melting ratio {c['melt_ratio']:.3f}; onset at "
               f"{c['i_onb']:.1f} uA, melting bound {c['i_melt']:.1f} uA")
    for k, v in spread_chain(z).items():
        r.kv("two-dimensional " + k, v, ".5g")
    r.line(f"T_sat at {GEO['loop_bar']} bar {T.t_sat_c(GEO['loop_bar']):.2f}")
    for el in ("Ni", "Y"):
        c = chain(zn_case(el=el))
        zz = zn_case(el=el)
        r.line(f"{el}: t {zz['t_layer'] * 1e6:.1f} um, T_s {c['ts']:.1f} C, "
               f"melting {zz['tm']:.0f} C")
    for v, x in cooling().items():
        r.line(f"v {v:2d} m/s: Re {x[0]:.0f} Nu {x[1]:.1f} h {x[2]:.0f} "
               f"onset {x[3]:.3g}")
    for k, v in transient().items():
        r.kv(k, v, ".4g")
    r.save("companion/ch29/expected/we4.txt")


if __name__ == "__main__":
    we4()
