r"""Chapter 54: the puzzle.  Two rooms, one small fire.  Base run, one cause off at a time, thresholds, the open door,
Chapter 51's whole network left free, and random variation of the inputs.  Writes expected/l_puzzle.txt,
expected/puzzle.json and the figure data."""
import json
import os
import random

import common as c
import zone
from homayoun.report import Report, write_csv

V, r = {}, Report()


def two(f=None, dt=0.5, g=zone.G, trace=False, fan=c.FAN, **k):
    f = f or c.SMALL
    return (zone.run(c.room(fan=0.0, **k), f, dt=dt, g=g, trace=trace),
            zone.run(c.room(fan=fan, **k), f, dt=dt, g=g, trace=trace))


def put(name, pair):
    for s, x in zip("TF", pair):
        for q in ("first", "vol", "z", "T"):
            V[f"{name}.{s}.{q}"] = x[q]
    rows.append([name] + [w for x in pair for w in ("none" if x["first"] is None else f"{x['first']:.0f}", x["vol"])])


rows = []
T, F = two(trace=True)
put("base", (T, F))
for s, x in (("T", T), ("F", F)):
    for z in (2.1, 2.0, 1.0):
        V[f"base.{s}.t_z{z}"] = zone.time_to(x["rows"], z)
    for t in (0, 30, 60, 120, 300, 595):
        V[f"base.{s}.p{t}"] = x["rows"][2 * t]["p"]
        V[f"base.{s}.z{t}"] = x["rows"][2 * t]["z"]
    V[f"base.{s}.vout"] = x["vout"]
    V[f"base.{s}.vfan"] = x["vfan"]
    write_csv(f"diagrams/data/ch54-room{s}.csv", ["t", "z", "p", "d", "vol", "Tc", "vexp"],
              [[a["t"], a["z"], a["p"], a["p"] - a["pc"], a["vol"], a["T"] - 273.15, a["vexp"]] for a in x["rows"][::4]], ".5g")
V["p_cor"], V["fan"] = c.P51[0], c.FAN
V["vexp"] = c.m.expansion_flow(c.PUZ["Q_max_kW"], c.GAM, c.P0, c.SHARE)
V["t_cap"] = c.m.t_to_q(c.ALPHA, c.PUZ["Q_max_kW"])
W0 = c.SMOKE["convective_fraction"]
for n, k in (("no heat in the gas", dict(share=0.0)), ("expansion only", dict(g=1e-9)), ("buoyancy only", dict(added=False)),
             ("corridor at 0", dict(p_cor=0.0)), ("corridor at 0, buoyancy only", dict(p_cor=0.0, added=False)),
             ("gap to 2 cm", dict(y_cor=0.02)), ("gap to 1 m", dict(y_cor=1.0)), ("gap at the top only", dict(y_lo=2.05)),
             ("gap to the ceiling", dict(y_cor=c.H_RPH)),
             *((f"walls {h:.0f}", dict(h_wall=h, share0=W0)) for h in c.PUZ["h_wall"]),
             ("door gap halved", dict(A_cor=0.03)), ("no other gap", dict(A_out=1e-6)), ("other gap x4", dict(A_out=0.08)),
             ("fan equals expansion", dict(fan=V["vexp"])), ("share 0.1", dict(share=0.1)), ("share 0.4", dict(share=0.4)), ("share 1", dict(share=1.0)),
             ("fan halved", dict(fan=c.FAN / 2)), ("fire 50 kW", dict(f=dict(c.SMALL, Q_max=50.0))),
             ("fire 200 kW", dict(f=dict(c.SMALL, Q_max=200.0))), ("height 4 m", dict(height=4.0)),
             ("medium growth", dict(f=dict(c.SMALL, alpha=0.012)))):
    put(n, two(**k))
r.line("smoke in the corridor: first second, and m3 in 600 s (none = not within 600 s)")
r.table(["case", "tight s", "tight m3", "fan s", "fan m3"], rows, ["s", "s", ".2f", "s", ".2f"])


def threshold(t_end):
    lo, hi = 20.0, 600.0
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        x = zone.run(c.room(fan=c.FAN), dict(c.SMALL, Q_max=mid), t_end=t_end, dt=1.0)
        lo, hi = (lo, mid) if x["first"] is not None else (mid, hi)
    return 0.5 * (lo + hi)


V["Qstar600"] = threshold(600.0)
V["Qstar_nobuoy"] = (c.FAN + c.m.leak_vdot(c.P51[0], c.CD51, c.NET51["A_lab_out_m2"], c.RHO_A)) * c.H_VOL / 1000 / c.SHARE
r.kv("smallest fire that reaches the corridor", V["Qstar600"], ".0f", "kW")
r.kv("the same without buoyancy (sum)", V["Qstar_nobuoy"], ".0f", "kW")

# ---- the same rooms for longer; the first second at which smoke leaves by more than 0.1 L/s
r.line()
r.line("room with the fan, longer fire (constant share)")
for q in (100.0, 110.0, 120.0):
    x = zone.run(c.room(fan=c.FAN), dict(c.SMALL, Q_max=q), t_end=c.PUZ["long_s"], dt=2.0, trace=True)
    V[f"long.{q:.0f}"] = x["first"]
    V[f"long.{q:.0f}.1Ls"] = next((a["t"] for a in x["rows"] if a["smoke_cor"] > 1e-3), None)
    r.kv(f"{q:.0f} kW: more than 0.1 L/s after", x["first"] / 60, ".1f", "min")
    r.kv("   more than 1 L/s after", "not in 75 min" if V[f"long.{q:.0f}.1Ls"] is None else f"{V[f'long.{q:.0f}.1Ls'] / 60:.1f} min")

# ---- the fire goes out: the gas cools at the walls and shrinks
r.line()
r.line("fire out at %.0f s, cold walls, h = 20 W/m2K" % c.PUZ["out_s"])
for s, fan in (("T", 0.0), ("F", c.FAN)):
    x = zone.run(c.room(fan=fan, h_wall=20.0, share0=W0), dict(c.SMALL, out=c.PUZ["out_s"]), t_end=600.0, dt=0.5, trace=True)
    w = min(x["rows"], key=lambda a: a["p"])
    V.update({f"out.{s}.p": w["p"], f"out.{s}.d": w["p"] - w["pc"], f"out.{s}.t": w["t"], f"out.{s}.in": w["in_cor"], f"out.{s}.vexp": w["vexp"]})
    r.kv(f"room {s}: lowest pressure, against outside", w["p"], ".1f", "Pa")
    r.kv("   against the corridor, at second", f"{w['p'] - w['pc']:.1f} Pa, {w['t']:.0f} s")
    r.kv("   air drawn from the corridor then", w["in_cor"], ".3f", "m3/s")

# ---- the door is opened for a person
d0, dd = c.PUZ["door_open_from_s"], c.PUZ["door_open_s"]
for n, d in (("open20", dd), ("open60", 60.0)):
    p = two(door=(d0, d0 + d, c.ROOM["rph_door_w_m"], c.ROOM["rph_door_h_m"]))
    for s, x, b in zip("TF", p, (T, F)):
        V[f"{n}.{s}.vol"] = x["vol"]
        r.kv(f"door open {d:.0f} s, room {s}: smoke", x["vol"], ".1f", "m3")

# ---- Chapter 51's network left free (corridor supplied, cell extracting), and a fan with a curve
n51 = c.NET51
net = dict(supply=n51["supply_corridor_m3_s"], A_co=n51["A_corr_out_m2"], A_lh=n51["A_lab_cell_m2"], A_ho=n51["A_cell_out_m2"],
           cell=n51["extract_cell_m3_s"])
f51 = c.load(51, "fans")
lab, cell, new, kd = f51.base_fans(lambda k: c.data.reg("vent51." + k))
pJ = kd * (n51["extract_lab_m3_s"] + n51["extract_cell_m3_s"]) ** 2


def curve(p):
    """The laboratory fan of Chapter 51 on its own curve; the duct pressure is kept at its base value."""
    from scipy.optimize import brentq
    return brentq(lambda q: p + f51.rise(lab, q) - lab["a"] * q - pJ, -2.0, 2.0)


big = c.SMALL
for n, fan, nn in (("net fan", n51["extract_lab_m3_s"], net), ("net fan curve", curve, net),
                   ("net tight, supply on", 0.0, dict(net, cell=0.0)), ("net tight, supply off", 0.0, dict(net, cell=0.0, supply=0.0))):
    x = zone.run(c.room(fan=fan, net=nn), big, dt=2.0, trace=True)
    V[f"{n}.first"], V[f"{n}.vol"] = x["first"], x["vol"]
    V[f"{n}.p0"], V[f"{n}.pc0"] = x["rows"][0]["p"], x["rows"][0]["pc"]
    r.kv(n + ": first, m3", ("none in 600 s" if x["first"] is None else f"{x['first']:.0f} s") + f", {x['vol']:.2f}")
    r.kv("   room and corridor at the start", f"{x['rows'][0]['p']:.2f}, {x['rows'][0]['pc']:.2f}", "", "Pa")

# ---- random variation of twelve inputs, all together; then each alone at half and one and a half
KEYS = ["area", "height", "A_cor", "A_out", "p_cor", "Cd", "share", "c_plume", "conv"]
rng = random.Random(c.PUZ["seed"])
b0 = c.room(fan=c.FAN)
r.line()
r.line("all inputs moved at random")
rows2 = []
for w in (0.10, 0.25, 0.50):
    n, nev, first, ratio = int(c.PUZ["n_random"]), 0, 0, 0
    ts = []
    for _ in range(n):
        k = {q: b0[q] * rng.uniform(1 - w, 1 + w) for q in KEYS}
        k["y_cor"] = min(b0["y_cor"], 0.95 * k["height"])
        f = dict(alpha=c.ALPHA * rng.uniform(1 - w, 1 + w), Q_max=c.PUZ["Q_max_kW"] * rng.uniform(1 - w, 1 + w))
        a, b = two(f=f, dt=2.0, fan=c.FAN * rng.uniform(1 - w, 1 + w), **k)
        nev += int(b["first"] is None)
        first += int(a["first"] is not None and (b["first"] is None or a["first"] < b["first"]))
        ratio += int(a["vol"] > b["vol"])
        ts.append(a["first"])
    ts.sort()
    rows2.append([f"{100 * w:.0f} %", n, first, ratio, nev, ts[n // 20], ts[-1 - n // 20]])
    V.update({f"rand{100 * w:.0f}.first": first, f"rand{100 * w:.0f}.vol": ratio, f"rand{100 * w:.0f}.never": nev,
              f"rand{100 * w:.0f}.t05": ts[n // 20], f"rand{100 * w:.0f}.t95": ts[-1 - n // 20]})
r.table(["width", "runs", "tight first", "more smoke", "fan none", "t5 %", "t95 %"], rows2, ["s", "d", "d", "d", "d", ".0f", ".0f"])

if __name__ == "__main__":
    r.save(c.out("l_puzzle"))
    with open(os.path.join(c.ROOT, "companion", "ch54", "expected", "puzzle.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(V, fh, indent=1, sort_keys=True)
        fh.write("\n")
