"""Chapter 22 shared inputs: every register key and every other chapter's
result the programs use, in one place (read by name).

Decay heat: ENDF/B-VIII.0 summation network (data/nuclear.d/ch22.yml).
Fission mixture: ANL LEU EOL fission shares printed by Chapter 14
(companion/ch14/expected/we8_deplete.txt, table "Share of fissions", column
ANL). Operating history: the HRR cycle of Chapter 14
(companion/ch14/expected/l_hrr_cycle.txt). Energy per fission: the benchmark
convention hrr.fissions_per_joule (Ch 10 overlay).
Hydraulics: the nominal core resistance, film coefficient and plate constants
are read by name from the Chapter 20, 21 and 19 hand-overs (handover());
the low-flow laws in model.py are this chapter's own.
"""
from __future__ import annotations

import functools
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model  # noqa: E402  (companion/ch22/model.py)

P_NOM = float(data.reg("hrr.power")) * 1e6           # W
MEV = model.MEV


def out(name: str) -> str:
    return f"companion/ch22/expected/{name}.txt"


def ROOT_OUT(name: str) -> str:
    """Absolute path of one of this chapter's expected outputs."""
    return os.path.join(os.path.dirname(COMP), out(name))


def load_csv(name: str) -> np.ndarray:
    """Read a plot-data table written by an earlier program."""
    return np.loadtxt(os.path.join(os.path.dirname(COMP), csv(name)),
                      delimiter=",", skiprows=1)


def csv(name: str) -> str:
    return f"diagrams/data/ch22-{name}.csv"


# ------------------------------------------------------- other chapters
def _read(rel: str) -> str:
    with open(os.path.join(os.path.dirname(COMP), rel), encoding="utf-8") as fh:
        return fh.read()


def ch14_value(line_start: str, fname: str = "l_hrr_cycle.txt") -> list[float]:
    """Numbers on the line of a Chapter 14 output that starts with
    `line_start` (read by name)."""
    for ln in _read(f"companion/ch14/expected/{fname}").splitlines():
        if ln.startswith(line_start):
            tail = ln[len(line_start):]
            return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[+-]?\d+)?", tail)]
    raise KeyError(f"{line_start!r} not in Chapter 14 {fname}")


def cycle() -> dict:
    """The HRR cycle of Chapter 14 (by name)."""
    return dict(fpd=ch14_value("full-power days per cycle")[0],
                outage_d=ch14_value("teaching outage between cycles")[0],
                cycles_per_year=ch14_value("cycles per year")[0],
                energy_MWd=ch14_value("energy per cycle")[0])


def fission_shares() -> dict:
    """ANL LEU EOL fission shares (Chapter 14 WE 14-8 table, ANL column)."""
    txt = _read("companion/ch14/expected/we8_deplete.txt").splitlines()
    i = txt.index("Share of fissions")
    sh = {}
    for ln in txt[i + 3:i + 7]:
        p = ln.split()
        sh[p[0]] = float(p[2])
    return sh


def u238_capture_per_fission() -> float:
    """U-239 atoms made per fission (ANL EOL, from Chapter 14 WE 14-8):
    U-238 absorptions per U-235 absorption x U-235 absorptions per fission
    - U-238 fissions per fission."""
    txt = _read("companion/ch14/expected/we8_deplete.txt").splitlines()
    i = txt.index("Absorptions relative to U-235 absorption")
    r238 = float(txt[i + 3].split()[2])
    alpha = ch14_value("alpha of U-235, ANL EOL", "we8_deplete.txt")[-1]
    sh = fission_shares()
    a235_per_fission = sh["U-235"] * (1.0 + alpha)
    return r238 * a235_per_fission - sh["U-238"]


def q_fission_MeV() -> float:
    """Energy per fission of the benchmark convention, MeV."""
    return 1.0 / (float(data.reg("hrr.fissions_per_joule")) * MEV)


def fission_rate(P: float = P_NOM) -> float:
    return P * float(data.reg("hrr.fissions_per_joule"))


@functools.lru_cache(maxsize=None)
def network() -> "model.Network":
    lib = data.nuclear()["decay_heat_library"]
    return model.build_network(lib["table"])


def mix_u235() -> dict:
    return {"U-235": 1.0}


def mix_hrr() -> dict:
    return fission_shares()


def kin12():
    """Chapter 12's reference point-kinetics data and solver (D-905/D-121)."""
    m12 = load(12, "model")
    b = np.asarray(data.reg("hrr_kin12.beta_i_leu"), float)
    b = b * float(data.reg("hrr.beta_eff")) / b.sum()   # book dollar, D-905
    k = m12.make_set("ANL LEU BOL", b, data.reg("hrr_kin12.lambda_leu"),
                     float(data.reg("hrr.generation_time")) * 1e-6)
    return m12, k


def water(T: float, prop: str) -> float:
    """NIST water property at 1.7 bar (Ch 13 overlay), SI units."""
    w = data.reg("water13.nist_isobar")
    v = float(np.interp(T, w["T_C"], w[prop]))
    return v * 1000.0 if prop == "cp" else v


def beta_water(T: float) -> float:
    """Volumetric expansion coefficient -1/rho drho/dT from the NIST table
    (central difference of the tabulated densities)."""
    w = data.reg("water13.nist_isobar")
    Ts, rh = np.array(w["T_C"], float), np.array(w["rho"], float)
    d = np.gradient(rh, Ts)
    return float(-np.interp(T, Ts, d) / np.interp(T, Ts, rh))


def ch22(key: str):
    return data.reg(f"ch22.{key}")


# --------------------------------------------- core hydraulics and nodes
# The nominal core resistance (Ch 20), film coefficient (Ch 21) and plate
# constants (Ch 19) are read by name from those chapters' hand-overs; the
# low-flow laws (laminar f, Nu 8.235, buoyancy) are this chapter's own.
class Core:
    """The HRR core as one equivalent channel bundle (551 plates = 551
    channels, A-240 of Ch 13) with the teaching NC path of A-423."""

    def __init__(self):
        t_m, w_m, h_m = (float(x) / 1000 for x in data.reg("hrr.meat").split("x"))
        self.n = int(data.reg("hrr_safety13.plates_total"))
        self.width = float(data.reg("hrr_safety13.channel_inner_width_mm")) / 1000
        self.gap = float(data.reg("hrr.water_channel")) / 1000
        self.H = h_m                                    # heated length, m
        self.t_meat, self.w_meat = t_m, w_m
        self.t_clad = float(data.reg("hrr.clad_thickness")) / 1000
        p = ch22("nc_path")
        self.L_u = float(p["L_unheated_m"])
        self.A_fl, self.K_fl = float(p["A_flapper_m2"]), float(p["K_flapper"])
        self.H_above = float(p["H_above_m"])
        self.L_in = float(p["L_inertia_m"])
        ch = model.rect_channel(self.width, self.gap)
        self.A1, self.aspect = ch["A"], ch["aspect"]
        self.A = self.n * self.A1                       # total flow area, m2
        self.Tin = float(data.reg("hrr.inlet_temperature"))
        self.Tpool = float(ch22("pool")["T0_C"])
        self.Q0 = float(data.reg("hrr.coolant_flow")) / 3600.0
        self.W0 = self.Q0 * water(self.Tin, "rho")       # kg/s
        lf = ch22("lowflow")
        self.Re_lam, self.Re_turb = float(lf["Re_lam"]), float(lf["Re_turb"])
        self.area = self.n * 2 * self.w_meat * self.H   # heated area, m2
        # ---- core resistance by name from the Chapter 20 hand-over ----
        # D_h is Ch 20's; the friction length L is the one implied by Ch 20's
        # channel friction loss, friction factor and inner-channel velocity
        # (Darcy-Weisbach solved for L); the lumped form-loss coefficient
        # K_form is the remainder that makes the total equal Ch 20's core
        # pressure loss at its reference state (W0, properties at
        # T_props_C) for this chapter's 551-channel equivalent bundle.
        # Low-flow behaviour keeps f(Re) of A-424.
        h20 = handover(20)
        self.h20 = h20
        self.Dh = float(h20["D_h_m"])
        self.dDh = self.Dh - ch["Dh"]                   # check vs own geometry
        Tref = float(h20["T_props_C"])
        rho = water(Tref, "rho")
        v = self.W0 / (rho * self.A)
        self.v551 = self.Q0 / self.A                    # = Ch 20 v_551_estimate
        self.v_ref = v                                  # same at T_props_C
        q = rho * v * v / 2.0
        f0 = model.f_darcy(self.reynolds(self.W0, Tref), self.aspect,
                           self.Re_lam, self.Re_turb)
        dp_f, dp_c = float(h20["dp_friction_channel_Pa"]), float(h20["dp_core_Pa"])
        v20 = float(h20["v_channel_m_s"])
        self.L = dp_f * self.Dh / (float(h20["f_darcy_channel"]) *
                                   rho * v20 * v20 / 2.0)  # friction length
        self.dp_fric0 = f0 * self.L / self.Dh * q       # own bundle, Pa
        self.K_form = (dp_c - self.dp_fric0) / q        # lumped form losses

    # ------------------------------------------------------------ friction
    def reynolds(self, W: float, T: float) -> float:
        return abs(W) / self.A * self.Dh / water(T, "mu")

    def dp_resist(self, W: float, T: float, flapper: bool | None = None) -> float:
        """Pressure loss (Pa) of the core path for mass flow W (kg/s,
        positive downward), signed like W. Upward flow (W < 0) also passes
        the flapper (unless flapper=False)."""
        if W == 0.0:
            return 0.0
        rho = water(T, "rho")
        Re = self.reynolds(W, T)
        f = model.f_darcy(Re, self.aspect, self.Re_lam, self.Re_turb)
        K = f * self.L / self.Dh + self.K_form
        up = W < 0 if flapper is None else flapper
        if up:
            K += self.K_fl * (self.A / self.A_fl) ** 2
        return np.sign(W) * K * W * W / (2.0 * rho * self.A ** 2)

    # ------------------------------------------------------------ buoyancy
    def buoyancy(self, Tc: float, To: float, upward: bool) -> float:
        """Upward buoyancy pressure (Pa) of the channel water against the
        pool: heated length at the mean temperature Tc, plus, for upward
        flow, the hot column above the heated length (half the unheated
        length + H_above) at the outlet temperature To."""
        rp = water(self.Tpool, "rho")
        b = G_ * (rp - water(Tc, "rho")) * self.H
        if upward:
            b += G_ * (rp - water(To, "rho")) * (self.L_u / 2 + self.H_above)
        return b

    def nc_steady(self, P_cool: float) -> dict:
        """Steady natural circulation (upward) carrying P_cool (W) into the
        channel water: buoyancy(W) = resistance(W)."""
        cp = water(self.Tpool, "cp")

        def temps(W):
            dT = P_cool / (W * cp)
            return self.Tpool + dT / 2, self.Tpool + dT

        def g(W):
            Tc, To = temps(W)
            return self.buoyancy(Tc, To, True) - abs(self.dp_resist(-W, Tc))

        W = optimize_brentq(g, 1e-6, self.W0)
        Tc, To = temps(W)
        return dict(W=W, Tc=Tc, To=To, v=W / (water(Tc, "rho") * self.A),
                    Re=self.reynolds(W, Tc), dT=To - self.Tpool)

    # ----------------------------------------------------- thermal nodes
    def thermal(self) -> dict:
        """Two-node constants rebuilt from the register exactly as Chapter
        13's thermal_parts (A-240, A-241): Cf, Cc, hA at nominal flow,
        conduction resistance, film h at nominal flow."""
        n = self.n
        v_meat = self.t_meat * self.w_meat * self.H
        v_clad = 2 * self.t_clad * self.w_meat * self.H
        Cf = n * (v_meat * float(data.reg("hrr_safety13.meat_density_leu")) * 1e3 *
                  float(data.reg("hrr_safety13.meat_cp_leu")) * 1e3 +
                  v_clad * float(data.reg("water13.al_density")) * 1e3 *
                  float(data.reg("hrr_safety13.clad_cp")) * 1e3)
        Wcp = self.W0 * water(self.Tin, "cp")
        Tc = self.Tin + P_NOM / (2 * Wcp)
        v = self.Q0 / (n * self.A1)
        Re = water(Tc, "rho") * v * self.Dh / water(Tc, "mu")
        Pr = water(Tc, "mu") * water(Tc, "cp") / water(Tc, "k")
        h = model.dittus_boelter(Re, Pr) * water(Tc, "k") / self.Dh
        Cc = n * self.width * self.gap * self.H * water(Tc, "rho") * water(Tc, "cp")
        # By name from the Chapter 19 and 21 hand-overs (they replace this
        # chapter's provisional values; the numbers are the same keys):
        h19, h21 = handover(19), handover(21)
        h = float(h21["h_mean_v551_W_m2K"])                      # Ch 21
        Cf = float(h19["plate_heat_capacity_J_K"])               # Ch 19
        area = float(h19["heated_area_m2"])                      # Ch 19
        # mean-meat conduction resistance: 2/3 of centre->surface + clad
        R_cond = (2.0 / 3.0 * float(h19["R_meat_m2K_W"]) +
                  float(h19["R_clad_m2K_W"])) / area
        hA = 1.0 / (1.0 / (h * area) + R_cond)
        return dict(Cf=Cf, Cc=Cc, Wcp=Wcp, h=h, Re=Re, Pr=Pr, v=v, Tc=Tc,
                    hA=hA, R_cond=R_cond, hA_film=h * area,
                    fd=float(data.reg("hrr_safety13.moderator_direct_heating")))

    def h_film(self, W: float, T: float) -> float:
        """Film coefficient at flow W: the larger of Dittus-Boelter and the
        laminar parallel-plate value (A-424) -- a teaching floor."""
        k = water(T, "k")
        Re = self.reynolds(W, T)
        Pr = water(T, "mu") * water(T, "cp") / k
        h_t = model.dittus_boelter(max(Re, 1e-9), Pr) * k / self.Dh
        # 8.235 is the parallel-plate Nusselt number on the plate-pair
        # diameter 2g (Ch 21, sec-ch21-c-laminar: 7.97 on D_h = 4.315 mm);
        # the first draft divided by D_h and ran 3.4 % high.
        h_l = model.nu_laminar_plates(int(ch22("lowflow")["heated_sides"])) * k / (2.0 * self.gap)
        return max(h_t, h_l)


G_ = model.G


def optimize_brentq(f, a, b):
    from scipy import optimize
    return optimize.brentq(f, a, b, xtol=1e-12, rtol=1e-12)


def groups():
    """The chapter's decay-heat groups (lam, alpha_HRR, alpha_U235), read by
    name from expected/dh_groups.txt (written by dh_core.py)."""
    lam, a_h, a_u = [], [], []
    with open(ROOT_OUT("dh_groups"), encoding="utf-8") as fh:
        for ln in fh:
            p = ln.split()
            if len(p) == 4 and p[0].isdigit():
                lam.append(float(p[1])); a_h.append(float(p[2])); a_u.append(float(p[3]))
    return np.array(lam), np.array(a_h), np.array(a_u)


def cycle_segments(n_cycles: int, frac: float = 1.0) -> list:
    """Chronological history of n Ch 14 cycles (FPD at power fraction
    `frac`, outage between cycles), ending at the last shutdown."""
    cy = cycle()
    seg = []
    for i in range(n_cycles):
        seg.append((cy["fpd"] * 86400.0, frac))
        if i < n_cycles - 1:
            seg.append((cy["outage_d"] * 86400.0, 0.0))
    return seg


def lof_model(flow_frac, P_init: float | None = None, history=None):
    """Assemble the LOF teaching model (model.LofModel) from the register,
    Chapter 12's reference matrix and kinetics set (D-905/D-121), the Ch 13
    two-node constants (rebuilt in Core.thermal) and this chapter's decay
    groups. history: chronological [(duration s, power fraction)] before the
    transient (default: one Ch 14 cycle)."""
    m12, kin = kin12()
    core = Core()
    th = core.thermal()
    lam, a_h, _ = groups()
    Q = q_fission_MeV()
    seg = history or [(cycle()["fpd"] * 86400.0, 1.0)]
    g_a = a_h / (lam * Q)
    w = np.zeros_like(lam)
    d = 0.0
    for dur, p in reversed(seg):
        w += p * np.exp(-lam * d) * (1.0 - np.exp(-lam * dur))
        d += dur
    g_H0 = g_a * w
    net = network()
    iu, inp = net.index("U-239"), net.index("Np-239")
    R = u238_capture_per_fission()
    l1, l2 = net.lam[iu], net.lam[inp]
    T = seg[-1][0]
    N10 = R / l1 * (1 - np.exp(-l1 * T))
    N20 = R / l2 * (1 - (l2 * np.exp(-l1 * T) - l1 * np.exp(-l2 * T)) / (l2 - l1))
    dp0 = core.dp_resist(core.W0, th["Tc"])
    B0 = core.buoyancy(th["Tc"], 2 * th["Tc"] - core.Tin, False)
    af = float(data.reg("hrr.alpha_doppler"))
    ac = float(data.reg("hrr.alpha_water_temperature")) + float(data.reg("hrr.alpha_water_density"))
    beta = kin.beta
    return model.LofModel(
        pk_matrix=m12.matrix, kin=kin,
        P_init=P_init if P_init is not None else P_NOM,
        Cf=th["Cf"], Cc=th["Cc"], area=core.area, R_cond=th["R_cond"],
        fd=th["fd"], af=af, ac=ac, Tin=core.Tin, W0=core.W0,
        LA=core.L_in / core.A, dp_drive0=dp0 + B0, flow_frac=flow_frac,
        dp_resist=core.dp_resist, buoyancy=core.buoyancy, h_film=core.h_film,
        cp=lambda T: water(T, "cp"), g_lam=lam, g_a=g_a, g_H0=g_H0,
        act=(R, l1, l2, net.e_tot[iu], net.e_tot[inp], Q, N10, N20),
        scram_worth=float(data.reg("hrr_kin12.tr_scram_worth")) * beta,
        scram_delay=float(data.reg("hrr_safety13.lof_trip_delay")),
        scram_time=float(data.reg("hrr_kin12.tr_scram_time")),
        trip_flow=float(data.reg("hrr_safety13.lof_trip_flow_fraction")))


def hot_channel(Tin, Tf, Tc):
    """Teaching hot-spot clad estimate of Chapter 13 (A-250), same formula:
    T_in + F_RL F_E (T_out - T_in) + F_RL F_z F_E (T_f - T_c)."""
    F_RL = float(data.reg("hrr.hcf_radial_local"))
    F_z = float(data.reg("hrr.hcf_axial"))
    F_E = float(data.reg("hrr.hcf_engineering"))
    Tout = 2 * np.asarray(Tc) - Tin
    return Tin + F_RL * F_E * (Tout - Tin) + F_RL * F_z * F_E * (np.asarray(Tf) - np.asarray(Tc))


@functools.lru_cache(maxsize=None)
def handover(chapter: int) -> dict:
    """Another Part III chapter's hand-over (companion/chNN/expected/
    handover.json), read by name."""
    import json
    path = os.path.join(os.path.dirname(COMP), f"companion/ch{chapter:02d}/expected/handover.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)
