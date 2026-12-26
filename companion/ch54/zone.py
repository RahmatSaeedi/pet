r"""Chapter 54: one room with two layers of gas, gaps to a corridor and to the outside, and a fan.

The volume balance fixes the pressure: gas leaving minus gas entering equals the expansion flow
Q_gas/(rho_a cp T_a).  Every flow through a gap is a sum over its height, because the pressure
difference grows upward as soon as a hot layer hangs under the ceiling.  Units: m, s, kg, K, Pa, kW."""
from __future__ import annotations

import math

from scipy.optimize import brentq

G = 9.80665


def fire_q(t: float, f: dict) -> float:
    """t-squared growth to a plateau Q_max; Q_max = None lets it grow; `out` is the second at which it goes out."""
    if t >= f.get("out", 1e9):
        return 0.0
    q = f["alpha"] * t * t
    return q if f.get("Q_max") is None else min(q, f["Q_max"])


def gap_flow(dp0, z, rho_u, area, lo, hi, Cd, rho_a, g=G):
    """Flow through a vertical gap (area spread evenly from lo to hi).  dp0 = room minus neighbour at the
    floor.  Returns (smoke out, clean air out, air in) as volumes per second, each at its own density.
    Below the layer the pressure difference is constant; above it dp = dp0 + s (y - z), and the root of a
    straight line integrates to a 3/2 power."""
    per = area / (hi - lo)
    su = cl = inn = 0.0
    h = min(max(z, lo), hi) - lo                       # clean part of the gap
    v = Cd * per * h * math.sqrt(2 * abs(dp0) / rho_a)
    if dp0 > 0:
        cl += v
    else:
        inn += v
    y1, y2 = max(z, lo), hi
    if y2 > y1:
        s = (rho_a - rho_u) * g
        d1, d2 = dp0 + s * (y1 - z), dp0 + s * (y2 - z)
        if s < 1e-9:
            v = Cd * per * (y2 - y1)
            if dp0 > 0:
                su += v * math.sqrt(2 * dp0 / rho_u)
            else:
                inn += v * math.sqrt(-2 * dp0 / rho_a)
        else:
            k = Cd * per * 2 / (3 * s)
            su += k * math.sqrt(2 / rho_u) * (max(d2, 0.0) ** 1.5 - max(d1, 0.0) ** 1.5)
            inn += k * math.sqrt(2 / rho_a) * (max(-d1, 0.0) ** 1.5 - max(-d2, 0.0) ** 1.5)
    return su, cl, inn


def orifice(area, dp, Cd, rho):
    """Signed flow of cold air through an opening for a pressure difference dp."""
    return math.copysign(Cd * area * math.sqrt(2 * abs(dp) / rho), dp)


def corridor_and_cell(p, z, ru, r, g):
    """Pressures of the corridor and of the hot cell for a room pressure p, when Chapter 51's network is left
    free: the corridor gets a fixed supply, the cell has its own fixed extract."""
    n, Cd, ra = r["net"], r["Cd"], r["rho_a"]

    def corr(pc):
        a = gap_flow(p - pc, z, ru, r["A_cor"], 0.0, r["y_cor"], Cd, ra, g)
        return n["supply"] + a[0] + a[1] - a[2] - orifice(n["A_co"], pc, Cd, ra)

    def cell(ph):
        return orifice(n["A_lh"], p - ph, Cd, ra) - orifice(n["A_ho"], ph, Cd, ra) - n["cell"]
    pc = brentq(corr, -3000.0, 30000.0, xtol=1e-7)
    ph = brentq(cell, -5000.0, 30000.0, xtol=1e-7)
    return pc, ph


def run(r: dict, f: dict, t_end=600.0, dt=0.5, g=G, trace=False):
    """r: area, height, A_cor, y_cor (top of the door gap), A_out, p_cor, fan (a number or a function of the room
    pressure), Cd, rho_a, T_a, h_vol (gamma p/(gamma-1), J/m3), share (part of the fire heat that stays in the gas),
    c_plume, conv.  Optional: A_make and y_make (a low opening to the outside), door = (from, to, width, height),
    net (free corridor and cell), y_lo (lower edge of the door gap), added = False (the layer heats and is light, but the
    volume it adds is left out of the room's balance), h_wall and share0 (then the gas gets share0 Q minus
    h_wall x (ceiling and walls touched by the layer) x (T - T_a), walls kept cold), soot (kg per kJ of fire heat).
    Pressures are relative to outside, at floor level."""
    ra, Ta = r["rho_a"], r["T_a"]
    H, A = r["height"], r["area"]
    Vu, mu = 1e-6, 1e-6 * ra
    t, first, vol, vout, vfan, rows = 0.0, None, 0.0, 0.0, 0.0, []
    fan0 = r["fan"]
    y_lo = r.get("y_lo", 0.0)
    count = r.get("added", True)
    s_in, s_cor, s_out, s_fan, s_made, h_left = 0.0, 0.0, 0.0, 0.0, 0.0, 0.0      # soot in the layer, gone, made; heat gone
    cd = r["Cd"]
    p = 0.0
    while t < t_end - 1e-9:
        q = fire_q(t + dt / 2, f)
        vexp = r["share"] * q * 1000.0 / r["h_vol"]
        z = max(H - Vu / A, 0.0)
        ru = min(mu / Vu, ra)
        if r.get("h_wall"):
            wet = A + 4 * math.sqrt(A) * (H - z)
            loss = r["h_wall"] * wet * Ta * (ra / ru - 1) / 1000.0
            vexp = (r["share0"] * q - loss) * 1000.0 / r["h_vol"]
        vb = vexp if count else 0.0
        door = r.get("door")
        is_open = door and door[0] <= t < door[1]
        state = {}

        def resid(p):
            pc, qcell = r["p_cor"], 0.0
            if r.get("net"):
                pc, ph = corridor_and_cell(p, z, ru, r, g)
                qcell = orifice(r["net"]["A_lh"], p - ph, cd, ra)
            a = gap_flow(p - pc, z, ru, r["A_cor"], y_lo, r["y_cor"], cd, ra, g)
            if is_open:
                d = gap_flow(p - pc, z, ru, door[2] * door[3], 0.0, door[3], cd, ra, g)
                a = tuple(x + y for x, y in zip(a, d))
            b = gap_flow(p, z, ru, r["A_out"], 0.0, H, cd, ra, g)
            if r.get("A_make"):
                e = gap_flow(p, z, ru, r["A_make"], 0.0, r["y_make"], cd, ra, g)
                b = tuple(x + y for x, y in zip(b, e))
            fan = fan0(p) if callable(fan0) else fan0
            state.update(a=a, b=b, fan=fan, pc=pc)
            return a[0] + a[1] + b[0] + b[1] + fan + qcell - a[2] - b[2] - vb
        p = brentq(resid, -3000.0, 20000.0, xtol=1e-6)
        resid(p)
        a, b, fan = state["a"], state["b"], state["fan"]
        qc = r["conv"] * q
        zp = max(z, 0.05)
        mp = r["c_plume"] * qc ** (1 / 3) * zp ** (5 / 3) if qc > 0 else 0.0
        fan_u = fan if Vu > 0.02 * A else 0.0        # the fan opening is under the ceiling
        dV = mp / ra + vexp - a[0] - b[0] - fan_u
        dm = mp - ru * (a[0] + b[0] + fan_u)
        if first is None and a[0] > 1e-4:
            first = t
        vol += a[0] * dt
        vout += b[0] * dt
        vfan += fan_u * dt
        c_s = s_in / Vu                              # soot per m3 of the layer
        s_cor += c_s * a[0] * dt
        s_out += c_s * b[0] * dt
        s_fan += c_s * fan_u * dt
        made = r.get("soot", 0.0) * q * dt
        s_made += made
        s_in = max(s_in + made - c_s * (a[0] + b[0] + fan_u) * dt, 0.0)
        h_left += (a[0] + b[0] + fan_u) * dt * (ra - ru) * Ta      # kg K; times cp gives kJ
        if trace:
            rows.append(dict(t=t, Q=q, vexp=vexp, z=z, T=Ta * ra / ru, p=p, pc=state["pc"], smoke_cor=a[0],
                             clean_cor=a[1], in_cor=a[2], smoke_out=b[0], clean_out=b[1], in_out=b[2], vol=vol, fan=fan_u))
        Vu = min(max(Vu + dV * dt, 1e-6), A * H)
        mu = min(max(mu + dm * dt, 0.05 * Vu * ra), Vu * ra)
        t += dt
    return dict(first=first, vol=vol, vout=vout, vfan=vfan, z=max(H - Vu / A, 0.0), T=Ta * ra / (mu / Vu), p=p, rows=rows,
                soot=dict(room=s_in, cor=s_cor, out=s_out, fan=s_fan, made=s_made),
                excess=h_left + (ra * Vu - mu) * Ta)


def time_to(rows, z):
    """First time at which the interface is at or below z."""
    for x in rows:
        if x["z"] <= z:
            return x["t"]
    return None
