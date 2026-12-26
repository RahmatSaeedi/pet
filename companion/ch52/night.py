"""Chapter 52 running case: one evening power cut (register elec.evening, A-1740, and the
load list A-1022).  Pure functions and the shared list; every lesson program of the running
case imports this module.  Powers in kW, energies in kJ, times in s."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m

EV = c.R("evening")
FA = {"rad_monitor": "پایش پرتو", "emerg_light": "روشنایی اضطراری", "it_comms": "رایانه و ارتباطات",
      "cyc_control": "کنترل سیکلوترون", "scanner": "دو دستگاه PET/CT", "fridge": "یخچال رادیوداروسازی",
      "hotcell_fans": "دو بادزن آزمایشگاه داغ", "cyc_cooling": "پمپ خنک‌کاری سیکلوترون",
      "lighting": "روشنایی عمومی", "cyc_beam": "سیکلوترون در آزمون عصر"}


def ten() -> list[dict]:
    """The ten loads: connected P, power factor, demand factor, P and Q demanded."""
    reg = {L["id"]: L for L in c.R("loads")}
    out = []
    for i in EV["ids"]:
        if i == "fridge":
            L = dict(EV["fridge"], id=i)
        else:
            L = dict(reg["hotcell_hvac" if i == "hotcell_fans" else i], id=i)
        L["P"] = L["P_kW"] * L["df"]
        L["Q"] = L["P"] * math.tan(math.acos(L["pf"]))
        L["name"] = FA[i]
        out.append(L)
    return out


def totals():
    L = ten()
    P, Q = sum(x["P"] for x in L), sum(x["Q"] for x in L)
    return P, Q, math.hypot(P, Q), sum(x["P_kW"] for x in L)


BY = {L["id"]: L for L in ten()}
S_G = EV["diesel_kVA"]
P_G = S_G * c.DSL["pf"]
E0 = c.DSL["H_s"] * S_G                      # kJ: H is seconds of the kVA rating
BATT_AC = BY["it_comms"]["P"] + BY["cyc_control"]["P"] + BY["scanner"]["P"]
BATT_DC = BY["rad_monitor"]["P"] + BY["emerg_light"]["P"]


def motor(P_plate_kW, pf):
    """Rated kVA, starting kVA and starting kW of one motor.  The multiple is of the RATED
    current (DOE guide, Table 6-3), so the base is the nameplate, not the working load."""
    S = P_plate_kW / pf
    Ss = c.MOT["lr_multiple"] * S
    return S, Ss, Ss * c.MOT["pf_start"]


FAN = BY["hotcell_fans"]["P"] / EV["n_hotcell_fans"]               # working kW of one fan
FAN_PLATE = BY["hotcell_fans"]["P_kW"] / EV["n_hotcell_fans"]      # nameplate kW of one fan
MOTORS = ("fan_exhaust", "fan_supply", "cyc_cooling")


def groups() -> dict:
    """name -> list of (starting kW, run-up s, running kW, starting kVA)."""
    pf = BY["hotcell_fans"]["pf"]
    f = motor(FAN_PLATE, pf)
    p = motor(BY["cyc_cooling"]["P_kW"], BY["cyc_cooling"]["pf"])
    tr = EV["t_runup_s"]
    side = BATT_AC / c.UPS["eta_inv"] + BATT_DC
    lf = BY["lighting"]["P"] + BY["fridge"]["P"]
    return {"fan_exhaust": (f[2], tr, FAN, f[1]), "fan_supply": (f[2], tr, FAN, f[1]),
            "lighting_fridge": (lf, 0.0, lf, 0.0), "battery_side": (side, 0.0, side, 0.0),
            "cyc_cooling": (p[2], tr, BY["cyc_cooling"]["P"], p[1]),
            "cyc_beam": (BY["cyc_beam"]["P"],) + (0.0, BY["cyc_beam"]["P"], 0.0)}


def dip(S_start, S_gen=None):
    return m.dip_at_gen(S_start, S_gen or S_G, c.DSL["Xd2_pu"])


def simulate(schedule, S_gen=None, first=None, tau_t=None, H=None, t_end=90.0, dt=0.002, cap=None,
             no_excess=False, no_dip=False, engine=True, Ki=None):
    """Energy balance of the rotating mass: dE/dt = P_engine - P_load, f = 50 sqrt(E/E0).

    schedule: [(time, group name)].  The engine follows a droop governor with integral action
    and a lag; its torque is limited to `first` plus the torque it has carried (lag tau_t: the
    turbocharger), never above torque_max.  Motors draw their starting power during run-up,
    reduced by the square of the voltage; the regulator removes the dip with tau_avr.
    no_excess: motors draw their working power from the first instant, with no starting current
    and so no dip.  no_dip: full starting power, voltage held.  engine=False: no engine power.
    Stops below 25 Hz (stalled: a choice of this model).  Returns array t, f, engine kW, limit kW, load kW."""
    S = S_gen or S_G
    Pn = S * c.DSL["pf"]
    H = H or c.DSL["H_s"]
    first = EV["first_step_pu"] if first is None else first
    tau_t = tau_t or EV["tau_turbo_s"]
    e0 = H * S
    E, pm, b, integ = e0, 0.0, 0.0, 0.0
    G = groups()
    if no_excess:
        G = {g: (v[2], 0.0, v[2], 0.0) for g, v in G.items()}
    Ki = c.DSL["Ki_gov"] if Ki is None else Ki
    evs = [(t0,) + G[g] for t0, g in schedule]
    dv = {}
    for t0 in {x[0] for x in evs}:
        dv[t0] = 0.0 if no_dip else dip(sum(x[4] for x in evs if x[0] == t0), S)
    out = []
    for k in range(int(round(t_end / dt))):
        t = k * dt
        load = 0.0
        for t0, ps, tr, pr, ss in evs:
            if t < t0 - 1e-9:
                continue
            if t < t0 + tr:
                v = 1.0 - dv[t0] * math.exp(-(t - t0) / EV["tau_avr_s"])
                load += ps * v * v
            else:
                load += pr
        w = math.sqrt(E / e0)
        cmd = Pn * (integ - (w - 1.0) / 0.05)
        pm += (cmd - pm) / c.DSL["tau_gov_s"] * dt
        lim = min(EV["torque_max_pu"], first + b) * (cap or 1.0) * Pn * w
        pm = min(max(pm, 0.0), lim) if engine else 0.0
        b += (pm / Pn - b) / tau_t * dt
        integ = min(max(integ - Ki * (w - 1.0) * dt, 0.0), 1.2)
        out.append((t, 50.0 * w, pm, lim, load))
        E += (pm - load) * dt
        if E < 0.25 * e0:
            out.append((t + dt, 50.0 * math.sqrt(max(E, 0.0) / e0), pm, lim, load))
            break
    return np.array(out)


def in_steps(gap=None):
    """The six steps of the register; with gap, the same order with that spacing in s."""
    s = [(float(t), g) for t, g in EV["steps"]]
    return s if gap is None else [(s[0][0] + k * gap, g) for k, (_, g) in enumerate(s)]


def all_orders(gap, first, dt=0.005, tail=15.0):
    """Lowest frequency for each of the 720 orders of the six groups, `gap` seconds apart:
    the balance of simulate() done for all orders at once.  Stalled orders give 0."""
    import itertools
    G = groups()
    names = [g for _, g in EV["steps"]]
    orders = list(itertools.permutations(names))
    N, e0, Pn = len(orders), E0, P_G
    ps = np.array([[G[g][0] for g in o] for o in orders]).T
    tr = np.array([[G[g][1] for g in o] for o in orders]).T
    pr = np.array([[G[g][2] for g in o] for o in orders]).T
    dv = np.array([[dip(G[g][3]) for g in o] for o in orders]).T
    E, pm, b, integ = np.full(N, e0), np.zeros(N), np.zeros(N), np.zeros(N)
    low, alive = np.full(N, 50.0), np.ones(N, bool)
    for k in range(int(round((5 * gap + tail) / dt))):
        t = k * dt
        load = np.zeros(N)
        for j in range(6):
            s = t - j * gap
            if s < -1e-9:
                break
            v = 1.0 - dv[j] * math.exp(-s / EV["tau_avr_s"])
            load += np.where(s < tr[j], ps[j] * v * v, pr[j])
        w = np.sqrt(np.maximum(E, 1.0) / e0)
        pm = pm + (Pn * (integ - (w - 1.0) / 0.05) - pm) / c.DSL["tau_gov_s"] * dt
        lim = np.minimum(EV["torque_max_pu"], first + b) * Pn * w
        pm = np.minimum(np.maximum(pm, 0.0), lim)
        b = b + (pm / Pn - b) / EV["tau_turbo_s"] * dt
        integ = np.clip(integ - c.DSL["Ki_gov"] * (w - 1.0) * dt, 0.0, 1.2)
        E = E + (pm - load) * dt * alive
        alive &= E >= 0.25 * e0
        low = np.minimum(low, 50.0 * np.sqrt(np.maximum(E, 0.0) / e0))
    return orders, np.where(alive, low, 0.0)


def at_once(t0=0.0):
    return [(t0, g) for _, g in EV["steps"]]


def settled(o, band=0.05):
    """First time after which the frequency stays within band of 50 Hz (None if never)."""
    bad = np.nonzero(abs(o[:, 1] - 50.0) > band)[0]
    return None if bad[-1] == len(o) - 1 else float(o[bad[-1] + 1, 0])
