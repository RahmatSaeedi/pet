r"""The chapter puzzle: the air ring from Friday 18:00 to Monday 07:00, compressor off.
Two flows leave the ring: one small hole (all the time) and the timed drain (a few seconds every
half hour).  Both are choked, so both are proportional to the ABSOLUTE pressure.  One thing is
changed at a time.  All inputs are invented (A-1103, A-1108, A-1118, A-1119)."""
import math

import common as c
import model as m
from homayoun.report import Report

W, S, G = c.WKD, c.SUP, c.GTS
BASE = dict(V=S["receiver_m3"] + S["pipe_m3"], p1=S["p_gauge_bar"], p2=S["p_min_actuator_gauge_bar"], t_off=W["t_off_h"],
            hole=W["hole_mm"], drain=W["drain_mm"], open_s=W["drain_open_s"], every=W["drain_every_min"], Cd=c.ORI["Cd"],
            minutes=G["minutes"], div=G["division_bar"])


def flow(p_abs, d, Cd):
    return m.hole_free_flow(p_abs, d, Cd, c.T0, c.M_AIR * 1e-3, 1.4, c.R, c.P0)


def ring(z, hole=True, drain=True):
    """Mean free flows at the start (L/min), time to the damper pressure (h), pressure at the end (bar g)."""
    p1, p2 = z["p1"] * 1e5 + c.P0, z["p2"] * 1e5 + c.P0
    qh = flow(p1, z["hole"], z["Cd"]) if hole else 0.0
    qd = flow(p1, z["drain"], z["Cd"]) * z["open_s"] / (z["every"] * 60) if drain else 0.0
    q = qh + qd
    t = m.empty_time_s(z["V"], p1, p2, q, c.P0) / 3600 if q else math.inf
    pe = p1 * math.exp(-z["t_off"] * 3600 * c.P0 * q / (z["V"] * p1))
    return dict(qh=qh * 6e4, qd=qd * 6e4, q=q * 6e4, t=t, pe=(pe - c.P0) / 1e5, p1=p1, p2=p2)


def events(z):
    """The same ring with the drain opening as separate events, from the first interval on; time in h."""
    p, p2 = z["p1"] * 1e5 + c.P0, z["p2"] * 1e5 + c.P0
    ah = c.P0 * flow(p, z["hole"], z["Cd"]) / (z["V"] * p)
    ad = c.P0 * flow(p, z["drain"], z["Cd"]) / (z["V"] * p)
    t = 0.0
    while True:
        dt = z["every"] * 60
        if p * math.exp(-ah * dt) <= p2:
            return (t + math.log(p / p2) / ah) / 3600
        p *= math.exp(-ah * dt - ad * z["open_s"])
        t += dt
        if p <= p2:
            return t / 3600


def wet(z, water_L):
    """The same ring with water lying over the drain: while there is water the opening passes water, not air.
    Returns hours to p2, number of openings that met water, water of the first opening (L)."""
    p, p2 = z["p1"] * 1e5 + c.P0, z["p2"] * 1e5 + c.P0
    kh = c.P0 * flow(p, z["hole"], z["Cd"]) / p           # m3 of gas volume per s, same for every pressure
    kd = c.P0 * flow(p, z["drain"], z["Cd"]) / p
    A = math.pi / 4 * (z["drain"] * 1e-3) ** 2
    w, t, wetn, first = water_L / 1000, 0.0, 0, None
    while True:
        V = z["V"] - w
        dt = z["every"] * 60
        if p * math.exp(-kh * dt / V) <= p2:
            return (t + math.log(p / p2) * V / kh) / 3600, wetn, first
        p *= math.exp(-kh * dt / V)
        t += dt
        s = z["open_s"]
        if w > 0:
            qw = z["Cd"] * A * math.sqrt(2 * (p - c.P0) / 1000.0)
            out = min(w, qw * s)
            first = first or out * 1000
            s -= out / qw
            p *= V / (V + out)                             # the air takes the place of the water
            w = max(0.0, w - out)
            wetn += 1
        p *= math.exp(-kd * s / (z["V"] - w))
        if p <= p2:
            return t / 3600, wetn, first


if __name__ == "__main__":
    r = Report()
    r.line("Air ring over the weekend: one change at a time (invented numbers)")
    b = ring(BASE)
    h, d = ring(BASE, drain=False), ring(BASE, hole=False)
    r.kv("store between 7 and 4.5 bar(g), free air", BASE["V"] * 2.5e5 / c.P0 * 1000, ".0f", "L")
    r.kv("hole at the start", b["qh"], ".3f", "L/min")
    r.kv("drain, while open", flow(b["p1"], BASE["drain"], BASE["Cd"]) * 1e3, ".2f", "L/s")
    r.kv("drain, one opening", flow(b["p1"], BASE["drain"], BASE["Cd"]) * 1e3 * BASE["open_s"], ".1f", "L")
    r.kv("drain, mean at the start", b["qd"], ".3f", "L/min")
    r.kv("both", b["q"], ".3f", "L/min")
    r.kv("time constant, both", BASE["V"] * b["p1"] / (c.P0 * b["q"] / 6e4) / 3600, ".1f", "h")
    r.kv("ln(p1/p2)", math.log(b["p1"] / b["p2"]), ".4f")
    r.kv("straight-line time, both at the first flow", BASE["V"] * 2.5e5 / c.P0 * 1000 / b["q"] / 60, ".1f", "h")
    r.kv("time, drain as separate events", events(BASE), ".2f", "h")
    crit = b["q"] * b["t"] / BASE["t_off"]
    r.kv("flow that just lasts the weekend", crit, ".3f", "L/min")
    r.line()
    dT = W["hall_dT_C"]
    cold = dict(BASE, p1=((BASE["p1"] * 1e5 + c.P0) * (1 - dT / (W["hall_T_C"] + 273.15)) - c.P0) / 1e5)
    rows = [("as it was", b), ("no hole", d), ("drain closed", h), ("tank twice as large", ring(dict(BASE, V=BASE["V"] + S["receiver_m3"]))),
            ("10 L of water over the drain", None), ("hall 8 C colder", ring(cold)), ("only the cold, no hole, no drain", ring(cold, hole=False, drain=False))]
    tw, wetn, wfirst = wet(BASE, W["water_L"])
    # after the water the ring is the old one: pressure on Monday from the same decay, shifted by the delay
    pw = (b["p2"] * math.exp(-(BASE["t_off"] - tw) / (BASE["V"] * b["p1"] / (c.P0 * b["q"] / 6e4) / 3600)) - c.P0) / 1e5
    rows[4] = (rows[4][0], dict(q=b["qh"], t=tw, pe=pw))
    r.table(["change", "L/min", "hours to 4.5", "bar(g) Monday"], [[n, x["q"], x["t"], x["pe"]] for n, x in rows], ["s", ".2f", ".1f", ".2f"])
    pl = S["p_low_gauge_bar"]
    on = m.empty_time_s(BASE["V"], b["p1"], pl * 1e5 + c.P0, b["q"] / 6e4, c.P0) / 3600
    Qc = c.hv(56, "air.capacity_free_L_min")
    run = BASE["V"] * (BASE["p1"] - pl) * 1e5 / c.P0 * 1000 / Qc
    r.kv("compressor in standby: starts every", on, ".1f", "h")
    r.kv("   each run", run, ".1f", "min")
    r.kv("   runs in the weekend", BASE["t_off"] / (on + run / 60), ".1f")
    r.kv("refill from 4.5 to 7 bar(g)", BASE["V"] * 2.5e5 / c.P0 * 1000 / Qc, ".1f", "min")
    refill = BASE["V"] * (BASE["p1"] - b["pe"]) * 1e5 / c.P0 * 1000 / Qc
    r.kv("refill on Monday, from the pressure found", refill, ".1f", "min")
    r.line()
    r.line("Water over the drain, cold hall, Friday pressure, discharge coefficient")
    r.kv("water: first opening", wfirst, ".2f", "L")
    r.kv("water: openings that met water", wetn, "d")
    r.kv("water: hours to 4.5", tw, ".1f", "h")
    r.kv("water 5 L; 20 L: hours", wet(BASE, 5.0)[0], ".1f", "h")
    r.kv("   20 L", wet(BASE, 20.0)[0], ".1f", "h")
    r.kv("cold hall with the hole only", ring(cold, drain=False)["t"], ".0f", "h")
    r.kv("cold hall with the drain only", ring(cold, hole=False)["t"], ".0f", "h")
    low = ring(dict(BASE, p1=S["p_low_gauge_bar"]))
    r.kv("both, if Friday had stood at 6 bar(g)", low["t"], ".1f", "h")
    cd_both, cd_dr = BASE["Cd"] * b["t"] / BASE["t_off"], BASE["Cd"] * d["t"] / BASE["t_off"]
    r.kv("discharge coefficient above which both close it", cd_both, ".3f")
    r.kv("   above which the drain alone would", cd_dr, ".3f")
    r.kv("both, Cd 0.81 (last measured point of the opened report)", b["t"] * BASE["Cd"] / 0.81, ".1f", "h")
    leak = c.A("supply")["leak_share"] * Qc
    r.kv("the 20 % leak as a real flow", leak, ".1f", "L/min")
    r.kv("   7 to 4.5 bar(g) with it, constant flow", BASE["V"] * 2.5e5 / c.P0 * 1000 / leak, ".0f", "min")
    r.kv("   the same, flow falling with pressure", m.empty_time_s(BASE["V"], b["p1"], b["p2"], leak / 6e4, c.P0) / 60, ".0f", "min")
    r.kv("   fall in ten minutes", leak * 10 / 1000 / BASE["V"] * c.P0 / 1e5, ".2f", "bar")
    r.kv("one kelvin in the ring", b["p1"] / 1e5 / 293.15, ".4f", "bar")
    r.kv("share of ten-minute looks without an opening", 100 * (1 - G["minutes"] / BASE["every"]), ".0f", "%")
    day = c.hv(56, "air.condensate_g_per_m3_intake") * Qc * 1.44 * 0.5
    r.kv("working day: condensate for each opening", day / 48, ".0f", "g")
    r.kv("   and it leaves in", day / 48 / 1000 / (wfirst / BASE["open_s"]), ".2f", "s")
    r.line()
    r.line("What the two measurements saw")
    dp = (b["p1"] / 1e5) * (1 - math.exp(-G["minutes"] / 60 / (BASE["V"] * b["p1"] / (c.P0 * b["q"] / 6e4) / 3600)))
    dph = (b["p1"] / 1e5) * (1 - math.exp(-G["minutes"] * 60 * c.P0 * b["qh"] / 6e4 / (BASE["V"] * b["p1"])))
    one = flow(b["p1"], BASE["drain"], BASE["Cd"]) * BASE["open_s"] * c.P0 / BASE["V"] / 1e5
    r.kv("ten minutes, mean of both flows", dp, ".4f", "bar")
    r.kv("ten minutes, hole only", dph, ".4f", "bar")
    r.kv("one opening of the drain", one, ".4f", "bar")
    r.kv("worst ten minutes: hole and one opening", dph + one, ".4f", "bar")
    qhid = BASE["V"] * G["division_bar"] * 1e5 / c.P0 / G["minutes"] * 1000
    r.kv("flow that moves the gauge one division in ten minutes", qhid, ".1f", "L/min")
    th = m.empty_time_s(BASE["V"], b["p1"], b["p2"], qhid / 6e4, c.P0) / 3600
    r.kv("that flow would empty the ring in", th, ".1f", "h")
    t1 = BASE["V"] * b["p1"] / (c.P0 * b["q"] / 6e4) * -math.log(1 - G["division_bar"] * 1e5 / b["p1"]) / 60
    r.kv("minutes for one division with both flows", t1, ".0f", "min")
    r.kv("both as a share of the compressor", 100 * b["q"] / Qc, ".2f", "%")
    r.kv("both as a share of the use", 100 * b["q"] / c.hv(56, "air.use_free_L_min"), ".2f", "%")
    r.save(c.out("l_a_puzzle"))
    c.publish(pz_qh=b["qh"], pz_qd=b["qd"], pz_q=b["q"], pz_crit=crit, pz_ev=events(BASE), pz_hid=qhid, pz_th=th, pz_t1=t1, pz_on=on, pz_run=run,
              pz_share=100 * b["q"] / Qc, pz_dp=dph + one, pz_dph=dph, pz_refill=refill, pz_wet=wetn, pz_wfirst=wfirst, pz_low=low["t"], pz_cd=cd_both, pz_cd_drain=cd_dr, pz_leak=leak, **{f"pz{i}_t": min(x["t"], 1e9) for i, (n, x) in enumerate(rows)}, **{f"pz{i}_p": x["pe"] for i, (n, x) in enumerate(rows)},
              **{f"pz{i}_q": x["q"] for i, (n, x) in enumerate(rows)})
