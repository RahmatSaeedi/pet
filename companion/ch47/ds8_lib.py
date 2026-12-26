"""DS-VIII: the chain of the studio as pure functions, and small helpers.

One ground acceleration goes through four stations: a box on the roof (Ch 45),
the pool wall (Ch 46), a footing and a buried tank (Ch 47). Inputs come by key
from the hand-over files, by name from the registers, or from the owner's own
functions; no printed row is read. Nothing here is a design value.
"""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
for p_ in (COMP, HERE):
    if p_ not in sys.path:
        sys.path.insert(0, p_)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402,F401

R = data.reg
NL = chr(10)
G46 = 9.80665
KV = R("ds8.vertical_ratio")["vert_over_horiz"]      # vertical over horizontal acceleration


def val(chapter: int, key: str) -> float:
    path = os.path.join(COMP, f"ch{chapter:02d}", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        return float(json.load(fh)[key]["value"])


# ---- station 1: the class and the ground ------------------------------------
def hazard_points():
    return [(1 / 475.0, val(42, "seismic.pga_475_a")), (1 / 2475.0, val(42, "seismic.pga_2475_a")),
            (1 / 10000.0, val(42, "seismic.pga_10000_a"))]


def ground(rate: float) -> float:
    """PGA (g) at an annual exceedance frequency: straight lines between three points in log-log."""
    p = hazard_points()
    i = 0 if rate >= p[1][0] else 1
    (h1, a1), (h2, a2) = p[i], p[i + 1]
    return a1 * (a2 / a1) ** (math.log(h1 / rate) / math.log(h1 / h2))


def classes() -> dict:
    c = R("st.categories")
    life = R("site.life_and_levels")["life_y"]
    out = {}
    for n, h in zip(c["names"], c["exceed_per_yr"]):
        out[n] = dict(rate=h, a=ground(h), life=1 - math.exp(-h * life))
    return out


def rate(a: float) -> float:
    """Annual exceedance frequency of a ground acceleration a (g): inverse of ground()."""
    p = hazard_points()
    i = 0 if a <= p[1][1] else 1
    (h1, a1), (h2, a2) = p[i], p[i + 1]
    return h1 * (h2 / h1) ** (math.log(a / a1) / math.log(a2 / a1))


# ---- station 2: the box on the roof -----------------------------------------
def boxes():
    with open(os.path.join(COMP, "ch45", "expected", "boxes.json"), encoding="utf-8") as fh:
        return json.load(fh)


def roof() -> dict:
    """Roof over ground, and the 4 Hz and 30 Hz boxes over the roof (record of Chapter 45)."""
    pg = val(42, "seismic.pga_475_a")
    b = {x["f"]: x for x in boxes() if x["place"] == "roof"}
    up = val(45, "isrs.top_floor_zpa_over_ground")
    return dict(up=up, k4=b[4.0]["k"], k30=b[30.0]["k"], soft=b[4.0]["a"] / pg, stiff=up,
                mean4=b[4.0]["A"] / pg, mean30=b[30.0]["A"] / pg,
                mean_up=b[30.0]["A"] / b[30.0]["K"] / pg)


def box(a: float, av: float = 0.0) -> dict:
    """Tension per far anchor and shear per anchor (kN) of the puzzle box at a (g)."""
    s = R("st.skid")
    W = s["mass_kg"] * load(45, "model").G / 1e3
    lev = (s["width_m"] + s["anchor_x_m"]) / 2
    T = max(0.0, W * (a * s["h_cg_m"] - (1 - av) * s["width_m"] / 2) / lev / 2)
    return dict(W=W, T=T, V=W * a / 4, onset=s["width_m"] / 2 / s["h_cg_m"])


def box_onset(vertical: float = 0.0) -> float:
    """Box acceleration (g) where tension starts, when the support goes down at vertical x a."""
    b = box(1.0)["onset"]
    return b / (1 + vertical * b)


def box_frequency_shift() -> list:
    """4 Hz box on the roof, building frequency scaled; acceleration over ground PGA."""
    s = load(45, "story")
    t, a, dt = s.ground()
    return [(x, s.peak(s.floors(a, dt, x)[2], dt) / s.pga(a)) for x in s.P["freq_scales"]]


# ---- station 3: the pool wall ------------------------------------------------
def wall_inputs() -> dict:
    p, c = R("ch46.pool"), R("ch46.concrete_mech")
    return dict(h=p["depth_m"], L=p["half_length_m"], t=p["wall_thickness_m"], b=p["width_m"],
                fct=c["f_ct_MPa"], rho=c["rho_kg_m3"], E=c["E_GPa"], nu=c["nu"],
                water=val(46, "hydrostatic.reference_pool.uncracked_extreme_stress"),
                heat=val(46, "wall.thermal_gradient.clamped_surface_stress"))


def wall(a: float) -> dict:
    """Wet face at the foot of a wall that bends freely (cantilever); a in g on the ground."""
    w = wall_inputs()
    m46 = load(46, "model")
    S = w["t"] ** 2 / 6 * 1e6                               # N m/m per MPa
    F = m46.impulsive_wall_force(w["L"], w["h"], G46 * a)
    M = m46.impulsive_wall_moment(w["L"], w["h"], G46 * a)
    own = w["rho"] * w["t"] * w["h"] ** 2 / 2 * G46 * a
    return dict(F=F / 1e3, M=M / 1e3, Mown=own / 1e3, water=w["water"], push=M / S, own=own / S,
                total=w["water"] + (M + own) / S, self=w["rho"] * G46 * w["h"] / 1e6)


def wall_slope() -> float:
    """MPa per g added by the earthquake at the foot of the cantilever wall."""
    x = wall(1.0)
    return x["push"] + x["own"]


def wall_frequency() -> float:
    """First frequency (Hz) of the cantilever, wall mass only, uncracked."""
    w = wall_inputs()
    EI = w["E"] * 1e9 * w["t"] ** 3 / 12
    return 3.516 / (2 * math.pi) * math.sqrt(EI / (w["rho"] * w["t"] * w["h"] ** 4))


def wall_frequency_water() -> float:
    """Same with the water that moves with the wall: potential flow series of Chapter 46 (rigid
    wall there) with the first bending shape of a cantilever instead of a constant."""
    import numpy as np
    w = wall_inputs()
    h = w["h"]
    z = np.linspace(0.0, h, 4001)
    b, s = 1.87510407 / h, 0.73409551
    phi = np.cosh(b * z) - np.cos(b * z) - s * (np.sinh(b * z) - np.sin(b * z))
    phi /= phi[-1]
    area = lambda y: float(np.sum((y[1:] + y[:-1]) / 2) * (z[1] - z[0]))  # noqa: E731
    mw, ma = w["rho"] * w["t"] * area(phi ** 2), 0.0
    for n in range(1, 60):
        k = (2 * n - 1) * math.pi / (2 * h)
        ma += 1000.0 * 2 / h * math.tanh(k * w["L"]) / k * area(phi * np.cos(k * z)) ** 2
    return wall_frequency() * math.sqrt(mw / (mw + ma))


def record():
    c45 = load(45, "common")
    t, acc, dt = c45.motion()
    return acc, dt, c45.PGA_G, t


def sa_over_pga(T: float, zeta: float) -> float:
    m = load(45, "model")
    acc, dt, pg, _ = record()
    w = 2 * math.pi / T
    return w * w * m.sdof_peaks(acc, dt, w, zeta)[0] / m.G / pg


def slow_ratio(f_lo: float, n: int = 60) -> tuple:
    """Spectral ratio at the period of the first wave, over n records made by the recipe of
    Chapter 45 with a chosen lowest frequency f_lo (Hz): mean, smallest, largest."""
    m, p = load(45, "model"), dict(R("st.ground_motion"), f_lo_Hz=f_lo)
    w = 2 * math.pi / val(46, "housner.reference_pool.sloshing_period_mode1")
    z = R("ds8.pool_rigid")["damping_convective"]
    r = []
    for seed in range(1, n + 1):
        _, acc = m.synth_motion(p, m.G, seed)
        r.append(w * w * m.sdof_peaks(acc, p["dt_s"], w, z)[0] / m.G)
    return sum(r) / n, min(r), max(r)


def wave_share() -> tuple:
    """Mass of the first wave over the mass that moves with the wall; total force (root of the
    sum of the squares, as in Chapter 46) over the force of the second alone."""
    p = "housner.reference_pool."
    return (val(46, p + "convective_mass_fraction_mode1") / val(46, p + "impulsive_mass_fraction"),
            math.hypot(1, val(46, p + "convective_base_shear") / val(46, p + "impulsive_base_shear")))


def slosh(a: float) -> dict:
    T = val(46, "housner.reference_pool.sloshing_period_mode1")
    rise = val(46, "housner.reference_pool.surface_rise_per_unit_Sa_over_g")
    z = R("ds8.pool_rigid")["damping_convective"]
    r = sa_over_pga(T, z)
    return dict(T=T, rise=rise, ratio=r, sa=r * a, eta=rise * r * a, wrong=rise * a,
                ch46=rise * R("ch46.seismic")["sa_convective_g"], freeboard=R("ch46.seismic")["freeboard_m"])


# ---- station 4: the footing and the tank -------------------------------------
def footing() -> dict:
    c45 = load(45, "common")
    W = sum(c45.R("bldg3")["m_kg"]) * c45.G / 1e3
    per_g = val(45, "modal.bldg3.base_shear_cqc") / W / val(42, "seismic.pga_2475_a")
    p, f = R("gt.pseudo_static"), R("gt.footing")
    a475 = val(42, "seismic.pga_475_a")
    kh = p["kh_fraction_of_pga"] * a475
    return dict(W=W, per_g=per_g, kh=kh, elastic475=per_g * a475, h=p["pier_height_m"], B=f["B_m"],
                Q=f["column_kN_per_m"], e=kh * p["pier_height_m"], half=1 / p["kh_fraction_of_pga"])


def tank() -> dict:
    """Weight and uplift of the empty buried tank of Chapter 47, rebuilt from its dimensions."""
    c47 = load(47, "common")
    m47 = load(47, "model")
    F, L, RF = c47.R("footing"), c47.R("soil_layers"), c47.R("rainfall")
    ix, iy, dep, tw, ts, cov = (F["tank_x_m"], F["tank_y_m"], F["tank_inner_depth_m"], F["wall_t_m"],
                                F["slab_t_m"], F["tank_cover_m"])
    A = (ix + 2 * tw) * (iy + 2 * tw)
    zb = cov + dep + 2 * ts
    W = F["gamma_concrete"] * (2 * A * ts + (A - ix * iy) * dep) + m47.layer_gamma(L, 0, False) * cov * A
    zf = RF["grade_m"] - val(42, "flood.level_100a_ML")
    f = lambda z: W / (m47.GW * (zb - z) * A)  # noqa: E731  (water below the roof cover)
    zeq = zb - W / (m47.GW * A)
    return dict(W=W, A=A, zb=zb, gw=m47.GW, zflood=zf, U=m47.GW * (zb - zf) * A, f0=f(zf), f2=f(2.0),
                U2=m47.GW * (zb - 2.0) * A, zeq=zeq, rise=zf - zeq, dp=m47.GW * (zf - zeq))


def fire_net() -> float:
    """Fire water, rain and spill of Chapter 47 without the freeboard (m3)."""
    return val(47, "firewater.retention_design_m3") / (1 + R("gt.firewater")["freeboard_fraction"])


def flotation(f0: float, kv: float, water_too: bool) -> float:
    """Factor when the ground accelerates downward at kv g. Tank loses weight; does the water?"""
    return f0 if water_too else f0 * (1 - kv)


# ---- fragments ----------------------------------------------------------------
def M(x, spec: str = "") -> str:
    return "$" + (format(x, spec) if spec else str(x)) + "$"


def table(head, rows, caption, label, source, align, widths=None) -> str:
    out = [f"<!-- GENERATED by {source}; do not edit. -->", "", "| " + " | ".join(head) + " |",
           "|" + "|".join(align) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    attr = "{#" + label + (' tbl-colwidths="[' + ",".join(map(str, widths)) + ']"' if widths else "") + "}"
    return NL.join(out + ["", f": {caption} {attr}", ""])


def write_fragment(name: str, text: str) -> None:
    with open(os.path.join(ROOT, "chapters", "47", name), "w", encoding="utf-8", newline=NL) as fh:
        fh.write(text)


def save(name: str, rep) -> None:
    rep.save(f"companion/ch47/expected/{name}.txt")
