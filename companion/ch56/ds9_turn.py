"""DS-IX task 3: which change of an input moves the longest gap away from compressed air.

One input at a time by 10, 25 and 50 per cent up and down; then all together, at random;
then the links themselves. Nothing is normalised: each factor multiplies the input itself."""
from __future__ import annotations

import functools
import math

import numpy as np

import ds9_lib as L
import ds9_night as N

C = L.R("ds9.changes")


def one_at_a_time(leak=None, blow: bool = False) -> dict:
    z = N.base()
    if leak is not None:
        z["leak"] = leak
    return {(k, s * f): N.longest(dict(z, **{k: z[k] * (1 + s * f)}), blow) for k in z for f in C["fractions"] for s in (-1, 1)}


@functools.lru_cache(None)
def together(f: float, leak=None, blow: bool = False) -> dict:
    """Share of draws (all inputs times 1-f..1+f, independent, even) in which each link has the longest gap;
    leak: another middle value of the leak; blow: tower blowdown left open."""
    rng, z = np.random.default_rng(C["seed"]), N.base()
    if leak is not None:
        z["leak"] = leak
    n, out, short, dead, alive, live_air = C["draws"], {}, 0, 0, 0, 0
    for u in rng.uniform(1 - f, 1 + f, (n, len(z))):
        y = {k: z[k] * x for k, x in zip(z, u)}
        gs = N.gaps(y, blow)
        g = max(gs, key=gs.get)
        g = g if gs[g] > 0 else "none"
        out[g] = out.get(g, 0) + 1
        shut = y["p1"] <= y["p2"]
        dead += shut
        alive += not shut
        live_air += (not shut) and g == "air"
        short += gs["tower"] > 0
    return dict(first={k: v / n for k, v in out.items()}, below=dead / n, tower=short / n, open_first=live_air / alive)


def worst(f: float) -> float:
    """Longest life of the air store with every input turned in the helpful direction, h."""
    a = L.AIR
    return L.air_h(dict(V=a["V"] * (1 + f), p1=a["p1"] * (1 + f), p2=a["p2"] * (1 - f), use=a["use"] * (1 - f),
                        share=a["share"] * (1 - f), leak=a["leak"] * (1 - f)))


def longer_than(t_h: float) -> float:
    """Share of grid failures longer than t_h (Chapter 38's exponential recovery)."""
    return math.exp(-t_h / L.R("psa.recovery_and_hra")["offsite_tau_h"])


def fan_gaps() -> dict:
    """The fan's gap (s) for three ends of its store and two readings of 'the diesel is there'."""
    tau, on, up = L.EV["fan_tau_s"], L.STEP["fan_exhaust"], L.STEP["fan_exhaust"] + L.RUN_UP
    ends = dict(half=tau, tenth_of_pressure=tau * (math.sqrt(10) - 1), quarter=3 * tau)
    return {k: (t, max(on - t, 0), max(up - t, 0)) for k, t in ends.items()}


def air_carried(ready_h: float) -> str:
    """The same night with the compressor fed again after ready_h: the loop never falls to the closing pressure."""
    g = N.gaps()
    g["air"] = max(ready_h - L.air_h(), 0)
    k = max(g, key=g.get)
    return k


def slope_bar_min() -> float:
    """Pressure fall, bar per minute, at constant flow."""
    return (L.AIR["p1"] - L.AIR["p2"]) / (60 * L.air_h())


def rooms() -> dict:
    """Room pressures (Pa against outside) for the damper states of Chapter 51, by its own network."""
    fn, c = L.load(51, "fans"), L.load(51, "common")
    net, op = c.R("network"), c.R("opening")
    Cd, rho = op["Cd"], op["rho_air_kg_m3"]
    lab, cell, _, k = fn.base_fans(c.R)
    f = lambda fans, s=None: tuple(fn.solve(net, fans, k, Cd, rho, s)[0][r] for r in ("c", "l", "h"))  # noqa: E731
    return dict(base=f([lab, cell]), exhaust=f([dict(room="x", fixed=0.0, a=0.0)]), supply=f([lab, cell], 0.0), cell=f([lab]), lab=f([cell]),
                all=f([dict(room="x", fixed=0.0, a=0.0)], 0.0))


def on_diesel(plate: float, run: float, skip=()) -> tuple:
    """Lowest frequency after one more motor joins Chapter 52's evening diesel, and the final load."""
    n, a = L.NIGHT, L.R("ds9.air_motor")
    old, t = n.groups, a["row_time_s"]
    S, Ss, Ps = n.motor(plate, L.EV_PF)
    G = dict(old(), air=(Ps, L.EV["t_runup_s"], run, Ss))
    n.groups = lambda: G
    try:
        r = n.simulate([x for x in n.in_steps() if x[1] not in skip] + [(t, "air")], t_end=t + 60)
    finally:
        n.groups = old
    s = r[r[:, 0] >= t]
    stalled = s[-1, 1] < 26
    return (0.0 if stalled else float(s[:, 1].min())), sum(v[2] for g, v in G.items() if g not in skip)


def on_full_diesel(plate: float, run: float) -> tuple:
    """The same motor on the diesel chosen for the full list, which already carries classes 1 to 3. The load is
    brought on in 24 small steps, 5 s apart, and settles; the motor joins at 200 s. Same model, larger rating."""
    n = L.NIGHT
    old, S, Ss, Ps = n.groups, *n.motor(plate, L.EV_PF)
    part = L.FULL_KW / 24
    G = {f"r{k}": (part, 0.0, part, 0.0) for k in range(24)}
    G["air"] = (Ps, L.EV["t_runup_s"], run, Ss)
    n.groups = lambda: G
    try:
        S_g = L.val(52, "diesel.classes_1_3.selected_size_kVA")
        r = n.simulate([(5.0 * k, f"r{k}") for k in range(24)] + [(200.0, "air")], S_gen=S_g, t_end=260.0)
    finally:
        n.groups = old
    before, s = r[(r[:, 0] > 195) & (r[:, 0] < 200)], r[r[:, 0] >= 200]
    return float(s[:, 1].min()), L.FULL_KW + run, S_g * L.load(52, "common").DSL["pf"], float(abs(before[:, 1] - 50).max())


def largest_plate() -> int:
    """Largest whole nameplate (kW, demand factor of the row) that the evening diesel of the model survives."""
    df = N.loads_row("utility_plant") / N.plate("utility_plant")
    return max(P for P in range(2, 41) if on_diesel(P, P * df)[0] > 0)


def main():
    rep = L.Report()
    rep.line("DS-IX task 3: does the longest gap stay with compressed air?")
    o = one_at_a_time()
    turned = {k: v for k, v in o.items() if v != "air"}
    rep.line(f"one input at a time: {len(o)} cases, {len(turned)} in which another link leads: {turned}")
    for f in C["fractions"]:
        t = together(f)
        rep.line(f"all together, up to {100 * f:.0f} percent: " + ", ".join(f"{k} {100 * v:.2f} %" for k, v in sorted(t["first"].items()))
                 + f"; start below closing pressure {100 * t['below']:.2f} %; air first in the others {100 * t['open_first']:.2f} %; tower gap open {100 * t['tower']:.1f} %")
        rep.line(f"   air store at its longest with all inputs at the helpful end: {worst(f):.2f} h")
    rep.line()
    rep.kv("air lasts", 60 * L.air_h(), ".1f", "min")
    for q in (0.0, L.puzzle_leak(), L.LEAK_BOUND, None):
        for blow in (False, True):
            w = {k: v for k, v in one_at_a_time(q, blow).items() if v != "air"}
            rep.line(f"  one at a time, leak {L.AIR['leak'] if q is None else q:5.2f}, blowdown {'open' if blow else 'shut'}: another link leads in {len(w)}: {w}")
            ts = [(f, together(f, q, blow)) for f in C["fractions"]]
            rep.line(f"  middle leak {L.AIR['leak'] if q is None else q:5.2f}, blowdown {'open' if blow else 'shut'}: one night: {N.longest(dict(N.base(), **({} if q is None else dict(leak=q))), blow)}; "
                     + "; ".join(f"{100 * f:.0f} %: air {100 * t['first'].get('air', 0):.2f} %" for f, t in ts))
    for k, (t, a1, a2) in fan_gaps().items():
        rep.line(f"  fan store ends at {k}: {t:.1f} s, gap to the diesel {a1:.1f} s, to full speed {a2:.1f} s")
    for n, t, *_ in N.air_cases():
        rep.line(f"  grid failures longer than the air ({n}, {t:.1f} min): {100 * longer_than(t / 60):.0f} %")
    rep.kv("grid failures longer than 12 h", 100 * longer_than(12), ".1f", "%")
    rep.line(f"compressor fed again after 45 s: longest gap is {air_carried(45 / 3600)}, {3600 * max(v for k, v in N.gaps().items() if k != 'air'):.1f} s")
    rep.kv("pressure slope at constant flow", slope_bar_min(), ".4f", "bar/min")
    b = L.R("ds9.spring_step")["bar"]
    rep.kv(f"time between two closing pressures {b} bar apart", 60 * b / slope_bar_min(), ".1f", "s")
    rep.line("rooms: corridor, laboratory, cell (Pa against outside)")
    for k, p in rooms().items():
        rep.line(f"  {k:8s} " + "  ".join(f"{x:+7.2f}" for x in p))
    rep.line()
    a = L.R("ds9.air_motor")
    row = next(x for x in L.R("elec.loads") if x["id"] == "utility_plant")
    for nm, P, r, sk in (("whole row as one motor", row["P_kW"], row["P_kW"] * row["df"], ()),
                         ("whole row, cyclotron and its pump left off", row["P_kW"], row["P_kW"] * row["df"], ("cyc_beam", "cyc_cooling")),
                         ("small motor", a["small_plate_kW"], a["small_run_kW"], ())):
        f_, tot = on_diesel(P, r, sk)
        rep.line(f"{nm}: plate {P:g} kW, lowest " + (f"{f_:.2f} Hz" if f_ else "none, the diesel stalls") + f", final load {tot:.0f} kW")
    f_, tot, Pn, off = on_full_diesel(row["P_kW"], row["P_kW"] * row["df"])
    rep.line(f"whole row on the full list's diesel: lowest {f_:.2f} Hz, final load {tot:.0f} of {Pn:.0f} kW; before it the frequency was within {off:.3f} Hz")
    rep.line(f"starting power of a {row['P_kW']:g} kW motor {L.NIGHT.motor(row['P_kW'], L.EV_PF)[2]:.0f} kW; engine limit {L.EV['torque_max_pu'] * L.NIGHT.P_G:.0f} kW; largest plate that runs {largest_plate()} kW")
    rep.kv("isothermal floor of the compressor", L.air_floor_kW(), ".3f", "kW")
    L.save("ds9_turn", rep)


if __name__ == "__main__":
    main()
