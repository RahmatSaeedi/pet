"""Chapter 19 shared inputs: plate geometry and properties from the register,
and the numbers this chapter reads BY NAME from other chapters' printed
outputs (Ch 6 fluxes, Ch 8 fission share, Ch 13 channel flow and film
coefficient, Ch 15 peaking and axial shapes). Named c19 (not common) so that
it never shadows another chapter's common.py."""
from __future__ import annotations

import csv
import os
import re
import sys
from dataclasses import dataclass

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report, write_csv, ROOT  # noqa: E402,F401
import model  # noqa: E402  (companion/ch19/model.py)

R = data.reg


def read_kv(rel_path: str, key: str) -> float:
    """First number after the dotted leader of the line starting with `key`."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                m = re.search(r"\.{2,}\s*([-+0-9.eE]+)", line[len(key):])
                if m:
                    return float(m.group(1))
    raise KeyError(f"{key!r} not found in {rel_path}")


def nums(text: str) -> list[float]:
    return [float(v) for v in text.replace("x", " ").split()]


@dataclass
class Plate:
    a: float        # meat half-thickness, m
    c: float        # clad thickness, m
    w: float        # meat width, m
    H: float        # active height, m
    km: float       # meat conductivity, W/(m K)
    kc: float       # clad conductivity, W/(m K)
    n_plates: int
    P: float        # core power, W
    fd: float       # share deposited directly in the moderator
    rho_m: float    # meat density, kg/m3
    cp_m: float     # J/(kg K)
    rho_c: float
    cp_c: float

    @property
    def area(self):            # heated area of the core, m2 (two faces)
        return self.n_plates * 2 * self.w * self.H

    @property
    def V_meat(self):          # m3
        return self.n_plates * 2 * self.a * self.w * self.H


def plate() -> Plate:
    t, w, H = nums(R("hrr.meat"))
    return Plate(a=t / 2 * 1e-3, c=R("hrr.clad_thickness") * 1e-3, w=w * 1e-3,
                 H=H * 1e-3, km=R("hrr.meat_conductivity") * 100.0,
                 kc=R("hrr_safety13.clad_k") * 100.0,
                 n_plates=R("hrr.n_standard") * R("hrr.plates_standard")
                 + R("hrr.n_control") * R("hrr.plates_control"),
                 P=R("hrr.power") * 1e6, fd=R("hrr_safety13.moderator_direct_heating"),
                 rho_m=R("hrr_safety13.meat_density_leu") * 1e3,
                 cp_m=R("hrr_safety13.meat_cp_leu") * 1e3,
                 rho_c=R("water13.al_density") * 1e3,
                 cp_c=R("hrr_safety13.clad_cp") * 1e3)


def delta_axial() -> float:
    """Axial reflector savings (m), Chapter 10's register key."""
    return R("hrr.axial_reflector_savings_cm") * 1e-2


# ------------------------------------------------ other chapters, by name

CH13 = "companion/ch13/expected/thermal_params.txt"
CH15D = "companion/ch15/expected/l_defs.txt"
CH15P = "companion/ch15/expected/we4_peaking.txt"
CH15M = "companion/ch15/expected/l_powermap.txt"


CH20 = "companion/ch20/expected/handover_ch21.json"
CH21 = "companion/ch21/expected/handover.json"
CH24G = "companion/ch24/expected/l_griess.txt"
CH24W = "companion/ch24/expected/we1_oxide.txt"


def oxide_band() -> dict:
    """Ch 24's hot-spot oxide BAND (D-912), read by name, in micrometres.

    Lower end: Pawel et al. (1990); upper end: Griess et al. (1964), pH 5.7-7.0.
    'cycle' = after one hot cycle, 'life' = at discharge (fuel residence).
    Also returns the thermal state Ch 24 computed it on (T_s, q'', h).
    """
    hi = mixed = None
    with open(os.path.join(ROOT, CH24G), encoding="utf-8") as fh:
        for line in fh:
            part = line.split()
            if len(part) == 4 and part[0] == "hot" and part[1] == "5.7-7.0":
                hi = (float(part[2]), float(part[3]))
            if len(part) == 4 and part[0] == "mixed" and part[1] == "5.7-7.0":
                mixed = (float(part[2]), float(part[3]))
    if hi is None or mixed is None:
        raise KeyError("Griess hot-spot or mixed row not found in " + CH24G)
    lo = (read_kv(CH24W, "Pawel, hot spot, one cycle"),
          read_kv(CH24G, "Pawel, hot: residence"))
    return {"cycle": (lo[0], hi[0]), "life": (lo[1], hi[1]), "mixed": mixed,
            "Ts24": read_kv(CH24G, "hot spot: T_s"),
            "Ts_mixed": read_kv(CH24G, "hot spot, mixed method: T_s"),
            "q24": read_kv(CH24G, "hot-spot flux q''"),
            "h24": read_kv(CH24G, "film coefficient h")}


CH24F = "companion/ch24/expected/l_fission.txt"
CH14E = "companion/ch14/expected/l_energy.txt"


def fission_density_ch24() -> dict:
    """Ch 24's mean meat fission density at its discharge burnup (D-912b), by name.

    Also returns the two Ch 14 factors that separate Ch 24's route from this
    chapter's 2200 m/s estimate: U-235 capture-to-fission ratio in the spectrum
    (EOL neutron balance) and the U-235 share of all fissions (EOL).
    """
    return {"F": read_kv(CH24F, "fission density in the meat"),
            "B": read_kv(CH24F, "discharge burnup (DS-II basis)") / 100.0,
            "alpha": read_kv(CH14E, "ANL EOL neutron balance"),
            "share235": read_kv(CH14E, "U-235 share of fissions (EOL)")}


CH20H = "companion/ch20/expected/handover.json"


def flow_bases() -> dict:
    """Three flow bases for 'the mean rise' (D-915, U-902), all by name.

    loop: Ch 13's loop mass flow (= Ch 22's nominal 1000 m3/h);
    elements: Ch 20's element flows (21 standard + 4 control) at 38 C;
    hot-channel factor: Ch 20's coolant-rise factor of its narrowed channel.
    """
    import json
    with open(os.path.join(ROOT, CH20H), encoding="utf-8") as fh:
        c20 = json.load(fh)
    rho = water_props(R("hrr.inlet_temperature"))["rho"]
    q_el = (int(R("hrr.n_standard")) * float(c20["q_std_element_m3_h"])
            + int(R("hrr.n_control")) * float(c20["q_ctl_element_m3_h"]))
    return {"W_loop": read_kv(CH13, "mass flow"), "W_el": q_el / 3600.0 * rho,
            "rise_factor_hot": float(c20["coolant_rise_factor_hot"]),
            "bypass": float(c20["bypass_fraction"])}


def oxide_cases() -> list:
    """(label, thickness um): clean plate, the four ends of the band (benchmark
    hot-channel factors) and the reference-method (mixed, D-913c) Griess case."""
    b = oxide_band()
    return [("clean", 0.0),
            ("1 cycle, Pawel", b["cycle"][0]), ("1 cycle, Griess", b["cycle"][1]),
            ("end of life, Pawel", b["life"][0]), ("end of life, Griess", b["life"][1]),
            ("1 cycle, mixed ref.", b["mixed"][0]), ("end of life, mixed ref.", b["mixed"][1])]


def channel():
    """Mean channel BY NAME from the owners: velocity from Chapter 20's
    hand-over (v_channel_m_s), film coefficient from Chapter 21's hand-over
    (h_mean_ch20_W_m2K, Dittus-Boelter at that velocity). The mass flow per
    channel scales Chapter 13's 551-channel estimate by the velocity ratio
    (same channel area and density); cp is Chapter 13's."""
    import json
    with open(os.path.join(ROOT, CH20), encoding="utf-8") as fh:
        c20 = json.load(fh)
    with open(os.path.join(ROOT, CH21), encoding="utf-8") as fh:
        c21 = json.load(fh)
    v13 = read_kv(CH13, "channel velocity")
    v20 = float(c20["v_channel_m_s"])
    W13 = read_kv(CH13, "mass flow")
    cp = read_kv(CH13, "flow heat capacity W cp") * 1e6 / W13
    W = W13 * v20 / v13
    return {"h": float(c21["h_mean_ch20_W_m2K"]), "W": W, "Wcp": W * cp,
            "dT": R("hrr.power") * 1e6 / (W * cp), "v": v20, "v13": v13,
            "h13": read_kv(CH13, "film coefficient h"),
            "Dh": float(c20["D_h_m"])}


def ch13():
    """Alias kept for the programs: the mean channel now comes from Ch 20/21."""
    return channel()


def ch15():
    """Ch 15 mean heat flux (all power over the area) and benchmark factors."""
    out = {"qmean_all": read_kv(CH15D, "mean heat flux") * 1e4,
           "product": read_kv(CH15D, "product of the three"),
           "qhot_all": read_kv(CH15D, "hot-spot heat flux") * 1e4}
    with open(os.path.join(ROOT, CH15P), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("no swap   rods out"):
                out["RL_anl"] = float(line.split()[4])
    # hottest element of OUR core (trap full of water), Chapter 15's map:
    # first data row = largest R x L (position, burnup, plates, share, R, L, RxL)
    with open(os.path.join(ROOT, CH15M), encoding="utf-8") as fh:
        rows = [ln.split() for ln in fh if re.match(r"r\d+c\d+\s", ln)]
    top = max(rows, key=lambda v: float(v[6]))
    out["R_model"], out["L_model"], out["RL_model"] = (float(v) for v in top[4:7])
    # the same product extrapolated to zero cell size (Ch 15): the number to
    # use for the hottest wall; RL_model compares states on one mesh
    with open(os.path.join(ROOT, CH15M), encoding="utf-8") as fh:
        line = next(ln for ln in fh if ln.startswith("linear to zero cell size"))
    out["RL_lim"] = float(line.rsplit("..", 1)[1].split(",")[1])
    return out


def ch15_axial():
    """Chapter 15's 1-D axial power shapes (mean 1): height above the bottom
    of the fuel (cm) and the columns p100, p67, p50, p33 (% withdrawn)."""
    path = os.path.join(ROOT, "diagrams", "data", "ch15-axial.csv")
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    z = [float(r["x"]) for r in rows]
    cols = {k: [float(r[k]) for r in rows] for k in ("p100", "p67", "p50", "p33")}
    return z, cols


def ch06():
    return {"phi_core": read_kv("companion/ch06/expected/lesson_benchmark.txt",
                                "core: phi_th = n_th v0"),
            "N235": read_kv("companion/ch06/expected/we4_meat.txt", "N U-235 in the meat")}


def ch08_thermal_share() -> float:
    return read_kv("companion/ch08/expected/we4_fourgroup.txt", "thermal share of fissions")


def fission():
    u = data.nuclear()["neutron_xs"]["fission"]["U-235"]["energy_release_MeV"]
    comp = {k: float(v["value"]) for k, v in u.items()}
    nx = data.nuclear()["neutron_xs"]["nuclides"]["U-235"]
    return comp, float(nx["sigma_f"]["value"]), float(nx["sigma_g"]["value"])


def core_energy() -> float:
    """MeV per fission deposited in the reactor: the fission itself plus the
    capture gammas of Chapter 23 (ch19.capture_gamma_MeV)."""
    return fission()[0]["ER"] + sum(R("ch19.capture_gamma_MeV").values())


def k_oxide() -> tuple[float, float]:
    v, s = R("materials19.oxide_k_btu")
    f = R("materials19.btu_conversion")
    return v * f, s * f


def water_props(T_C: float) -> dict:
    """NIST isobar at 1.7 bar (Ch 13 register), linear interpolation."""
    t = R("water13.nist_isobar")
    import numpy as np
    return {k: float(np.interp(T_C, t["T_C"], t[k])) for k in ("rho", "cp", "mu", "k")}
