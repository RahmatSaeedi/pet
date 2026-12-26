r"""Lessons d-flow, d-rooms, d-area: patient and staff flows on two layouts, the use of each uptake
room under a first-free rule and what that does to Chapter 34's per-room workload, the room data
sheet rows, and the area schedule with its comparison against Chapter 43's placeholders."""
import math

import numpy as np

import common as c
import model as m

N_DAYS = int(c.DES["n_days"])
SEED = int(c.DES["seed"])

# ---------------------------------------------------------------- flows
r = c.Report()
walk = c.LAY["walk_m_per_s"]
LAYS = {"A": c.LAY["A_xy"], "B": c.LAY["B_xy"]}
uptakes = ["uptake1", "uptake2", "uptake3", "uptake4"]
scans = ["scan1", "scan2"]


def mean_len(xy, mk, ks, ss):
    vals = [m.route_length(xy, mk(k, s)) for k in ks for s in ss]
    return sum(vals) / len(vals)


def mean_cross(xy, mk_a, mk_b, ks, ss):
    n = 0
    for k in ks:
        for s in ss:
            for k2 in ks:
                for s2 in ss:
                    n += m.crossings(xy, mk_a(k, s), mk_b(k2, s2))
    return n / (len(ks) * len(ss)) ** 2


# [start: flow]
def cold(k, s):          # before injection: reception, preparation, uptake
    return ["reception", "prep", k]


def hot(k, s):           # injected: uptake room, toilet, scanner, recovery
    return [k, "wc", s, "recovery", "exit"]


def syringe(k, s):       # a loaded syringe from the hot lab to the uptake room
    return ["hotlab", k]
# [end: flow]


rows = []
for name, xy in LAYS.items():
    d_cold = mean_len(xy, cold, uptakes, scans)
    d_hot = mean_len(xy, hot, uptakes, scans)
    d_syr = mean_len(xy, syringe, uptakes, scans)
    x_hc = mean_cross(xy, hot, cold, uptakes, scans)
    x_sc = mean_cross(xy, syringe, cold, uptakes, scans)
    x_hs = mean_cross(xy, hot, syringe, uptakes, scans)
    rows.append((name, d_cold, d_hot, d_syr, d_hot / walk / 60.0, x_hc, x_sc, x_hs))
r.table(["layout", "cold m", "hot m", "syringe m", "hot min", "hot x cold", "syr x cold", "hot x syr"],
        [list(x) for x in rows], ["s", ".1f", ".1f", ".1f", ".2f", ".2f", ".2f", ".2f"])
r.line()
r.kv("walking speed", walk, ".1f", "m/s")
r.kv("routes averaged over", len(uptakes) * len(scans), "d", "room pairs")
c.save(r, "l_flow")

# ---------------------------------------------------------------- first-free use of rooms
r = c.Report()
P0 = c.base_params()
res = m.run_days(P0, c.DES["rooms_base"], N_DAYS, SEED)
use = res["room_use_per_day"]
sc = float(np.mean(res["scanned"]))
yrs = c.C34["days_per_year"]
visits_c34 = c.C34["rooms"] and (c.C34["scanners_now"] * c.C34["patients_per_scanner_day"] * yrs / c.C34["rooms"])
d1 = c.ho(34, "uptake_room.dose_per_visit_at_1m")
r.line(f"first-free rule, {c.DES['rooms_base']} rooms, {N_DAYS} days, seed {SEED}")
r.table(["room", "patients/day", "visits/year", "dose at 1 m mSv/a"],
        [[i + 1, u, u * yrs, u * yrs * d1 / 1000.0] for i, u in enumerate(use)],
        ["d", ".3f", ".0f", ".2f"])
r.line()
# [start: busiest]
avg = sc / len(use)
busiest = float(use.max())
ratio = busiest / avg
wall = busiest * yrs / visits_c34         # over the visits for which Chapter 34 calculated the wall
tvl = c.ho(34, "barrier.curve.concrete_TVL_narrow")
mu_pb = c.ho(34, "atten.mu_Pb_511keV_total")
dt_conc = tvl * math.log10(wall)
dt_pb_mm = 10.0 * math.log(wall) / mu_pb
# [end: busiest]
r.kv("scanned per day (mean)", sc, ".3f")
r.kv("average per room", avg, ".3f", "patients/day")
r.kv("busiest room", busiest, ".3f", "patients/day")
r.kv("busiest / average", ratio, ".3f")
r.kv("busiest / visits of the wall of Chapter 34", wall, ".3f")
r.kv("Chapter 34 visits per room-year", visits_c34, ".0f")
r.kv("busiest room visits per year", busiest * yrs, ".0f")
r.kv("Chapter 34 dose per visit at 1 m", d1, ".3f", "uSv")
r.kv("Chapter 34 annual at 1 m (average)", c.ho(34, "uptake_room.D1_annual_at_1m"), ".3f", "mSv/a")
r.kv("busiest room annual at 1 m", busiest * yrs * d1 / 1000.0, ".3f", "mSv/a")
r.kv("concrete TVL (Chapter 34, narrow)", tvl, ".3f", "cm")
r.kv("extra concrete, first order", dt_conc, ".2f", "cm")
r.kv("lead mu (Chapter 34, total)", mu_pb, ".4f", "1/cm")
r.kv("extra lead, first order", dt_pb_mm, ".2f", "mm")
c.save(r, "l_roomuse")

# ---------------------------------------------------------------- room data sheet rows
r = c.Report()
occ = c.C34_OCC
rows = []
spec = [
    ("scan room", c.AREAS["scan_room"], "scan", None),
    ("control", c.AREAS["control"], "scan", occ["office"]),
    ("technical", c.AREAS["technical"], "scan", None),
    ("uptake (each)", c.AREAS["uptake_each"], "uptake", None),
    ("injection/prep", c.AREAS["injection_prep"], "", None),
    ("hot lab", c.AREAS["hot_lab"], "", None),
    ("waste store", c.AREAS["waste_store"], "", None),
    ("active WC (each)", c.AREAS["wc_active_each"], "", occ["toilet"]),
    ("reception/wait", c.AREAS["reception_waiting"], "", occ["waiting"]),
    ("recovery", c.AREAS["recovery"], "", None),
]
for nme, a, kind, o in spec:
    rows.append((nme, a, a * c.AF["height_m"], 1.0 if o is None else o))
r.table(["room", "net m2", "volume m3", "occupancy factor"],
        [list(x) for x in rows], ["s", ".1f", ".1f", ".3f"])
c.save(r, "l_rds")

# ---------------------------------------------------------------- area schedule
r = c.Report()
# [start: area]
def suite_area(n_scan, n_rooms):
    net = m.net_area(c.AREAS, n_rooms, n_scan, c.AF["per_scanner_rooms"],
                     c.AF["extra_scanner_shared"])
    return net, m.gross_area(net, c.AF["circulation"])
# [end: area]
net2, gross2 = suite_area(2, 6)
net3, gross3 = suite_area(3, 9)
net3b, gross3b = suite_area(3, 6)
r.kv("net area, 2 scanners, 6 rooms", net2, ".1f", "m2")
r.kv("gross (circulation x1.4)", gross2, ".1f", "m2")
r.kv("gross per scanner", gross2 / 2, ".1f", "m2")
r.kv("net area, 3 scanners, 9 rooms", net3, ".1f", "m2")
r.kv("gross", gross3, ".1f", "m2")
r.kv("added gross for the third scanner", gross3 - gross2, ".1f", "m2")
r.kv("added gross if rooms stay at 6", gross3b - gross2, ".1f", "m2")
r.kv("Chapter 43 expansion per scanner", c.C43_EXP["expansion_area_per_scanner_m2"], ".0f", "m2")
r.kv("Chapter 43 PET/CT centre net", c.C43_SPACE["net_m2"]["T"], ".0f", "m2")
r.kv("Chapter 43 net-to-gross", c.C43_SPACE["net_to_gross"]["T"], ".2f")
r.kv("this suite net / Chapter 43 net", net2 / c.C43_SPACE["net_m2"]["T"], ".3f")
r.kv("net share of gross (1/1.4)", 1 / c.AF["circulation"], ".3f")
r.kv("volume of the suite (gross x 3 m)", gross2 * c.AF["height_m"], ".0f", "m3")
r.line()
tab = []
for k, v in c.AREAS.items():
    if k in ("wc_active_n",):
        continue
    if k == "wc_active_each":
        tab.append(("active WC x 2", v * c.AREAS["wc_active_n"]))
    elif k == "uptake_each":
        tab.append(("uptake x 6", v * 6))
    elif k in c.AF["per_scanner_rooms"]:
        tab.append((k + " x 2", v * 2))
    else:
        tab.append((k, v))
r.table(["item", "net m2"], [list(x) for x in tab], ["s", ".1f"])
c.save(r, "l_area")
