"""Lesson g-night and the answer of the chapter: the empty buried tank on one night
of rain. Part 1 changes ONE thing at a time in the balance weight / uplift. Part 2
asks how much friction would hold the tank. Part 3 asks where the water of the night
goes: a ring of coarse gravel around the tank (level at once down to the base: see
l_g_backfill for that assumption) that loses water sideways into the sand (radial Boussinesq equation for a free water table, finite volumes), with the
runoff of a paved yard as inflow. All inputs are teaching values (A-909, A-920 ... A-932)."""
import csv
import math
import os

import numpy as np

import common as c
import model as m
from homayoun.report import Report

L, F, RF, G, N = c.R("soil_layers"), c.R("footing"), c.R("rainfall"), c.R("groundwater"), c.R("night")
GW = m.GW
ix, iy, dep, tw, ts, cover = F["tank_x_m"], F["tank_y_m"], F["tank_inner_depth_m"], F["wall_t_m"], F["slab_t_m"], F["tank_cover_m"]
ox, oy = ix + 2 * tw, iy + 2 * tw
A = ox * oy
HB = dep + 2 * ts                     # outer height of the box
zb = cover + HB
Wc = F["gamma_concrete"] * (2 * A * ts + (A - ix * iy) * dep)
gm, gs = m.layer_gamma(L, 0, False), m.layer_gamma(L, 0, True)
air = (1 - L["Sr_above"]) * L["e"][0] / (1 + L["e"][0])   # m of water per m of rise, made ground
air_g = N["air_gravel"]                # the same for the gravel of the backfill (assumed)


def weight(zw, cov=cover, water=0.0):
    dry = min(max(zw, 0.0), cov)
    return Wc + (gm * dry + gs * (cov - dry)) * A + GW * ix * iy * water


def uplift(zw):
    return GW * max(zb - max(zw, 0.0), 0.0) * A


def z_crit(cov=cover, water=0.0, hold=0.0):
    """Depth of the water table at which weight + holding force = uplift."""
    lo, hi = -3.0, zb
    f = lambda z: weight(z, cov, water) + hold - GW * (zb - z) * A
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if f(mid) > 0 else (mid, hi)
    return 0.5 * (lo + hi)


def friction(zw, K, delta_deg):
    """Wall friction: integral over the walls of K sigma_v' tan(delta), fill unit weights."""
    n = 2000
    z = cover + (np.arange(n) + 0.5) * HB / n
    sv = np.where(z <= zw, gm * z, gm * max(zw, 0) + (gs - GW) * (z - max(zw, 0)))
    return float(2 * (ox + oy) * K * math.tan(math.radians(delta_deg)) * sv.sum() * HB / n)


def night(yard, recharge=0.0, hours=None, floats=True, dr=0.25, rmax=80.0, t_end=24.0, ring=None, kf=1.0, cov=cover, hold=0.0, bal=None, fill=None, gravel=None, z0=None):
    """Water level in the ring around the tank. Returns t (h), depth of the level below
    ground, rise of the tank (largest so far), level at 40 m, total inflow (m3)."""
    hours = hours or N["duration_h"]
    w = ring if ring is not None else N["ring_m"]
    Ap = (ox + 2 * w) * (oy + 2 * w)
    Ag = Ap - A
    re = math.sqrt(Ap / math.pi)
    k = G["k_sand_m_s"] * kf
    base = G["aquifer_base_m"]
    h0 = base - (z0 or L["z_water_m"])
    ao, ag = fill or air, gravel or air_g
    nr = int(round((rmax - re) / dr))
    rf = re + np.arange(nr + 1) * dr
    rc = 0.5 * (rf[1:] + rf[:-1])
    vol = math.pi * (rf[1:] ** 2 - rf[:-1] ** 2)
    h, hp = np.full(nr, h0), h0
    i_night = m.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], hours * 60.0)
    q_in = RF["runoff_C"][1] * i_night / 1000 / 3600 * yard
    q_r = recharge * i_night / 1000 / 3600
    hc = base - z_crit(cov, hold=hold)
    lost8 = 0.0
    dt = 0.2 * ao * dr * dr / (k * base)
    steps = int(t_end * 3600 / dt)
    t, rise, rows, i40 = 0.0, 0.0, [], int((40 - re) / dr)
    leak = 0.0
    for s in range(steps + 1):
        if s % max(1, steps // 480) == 0:
            rows.append((t / 3600, base - hp, rise, base - h[i40]))
        rain = t < hours * 3600
        q = np.zeros(nr + 1)
        q[0] = k * 0.5 * (hp + h[0]) * (hp - h[0]) / (dr / 2) * 2 * math.pi * rf[0]
        q[1:-1] = k * 0.5 * (h[:-1] + h[1:]) * (h[:-1] - h[1:]) / dr * 2 * math.pi * rf[1:-1]
        afloat = floats and hp >= hc
        store = Ag * ag + (A if afloat else 0.0)
        hp = min(hp + dt * ((q_in + q_r * Ap if rain else 0.0) - q[0]) / store, base)
        leak += dt * q[0]
        lost8 += dt * q[0] if rain else 0.0
        h = h + dt * ((q[:-1] - q[1:]) / vol + (q_r if rain else 0.0)) / ao
        if floats:
            rise = max(rise, hp - hc)
        t += dt
    if bal is not None:
        bal.update(roof_and_ring=q_r * Ap * hours * 3600, lost8=lost8)
    return np.array(rows), q_in * hours * 3600, leak


def far8(rows):
    """Depth of the level at 40 m when the rain stops."""
    return float(np.interp(N["duration_h"], rows[:, 0], rows[:, 3]))


r = Report()
r.line("empty tank %.1f x %.1f m outside, %.1f m high, base %.2f m below ground" % (ox, oy, HB, zb))
r.kv("concrete weight", Wc, ".0f", "kN")
r.kv("weight of the box over its outer volume", Wc / (A * HB), ".2f", "kN/m3")
r.kv("cover soil, moist", gm * cover * A, ".0f", "kN")
r.kv("weight with cover", weight(2.0), ".0f", "kN")
r.kv("weight per m2 of base", weight(2.0) / A, ".2f", "kPa")
r.line()
r.line("one change at a time (start: table 2 m, empty, cover 0.5 m, no friction)")
r.line("  change                               weight kN  uplift kN   W/U")
nd = N["duration_h"]
i8 = m.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], nd * 60.0)
P = i8 * nd
up_uniform = P / 1000 / air
cases = [("start", weight(2.0), uplift(2.0)),
         ("cover soil removed", weight(2.0, 0.0), uplift(2.0)),
         ("tank full of water", weight(2.0, water=dep), uplift(2.0)),
         ("cover soil saturated", Wc + gs * cover * A, uplift(2.0)),
         ("table up by the rain of the night", weight(2.0 - up_uniform), uplift(2.0 - up_uniform)),
         ("table at 0.60 m", weight(0.6), uplift(0.6)),
         ("table at the ground", weight(0.0), uplift(0.0))]
cv = {}
for nm, W, U in cases:
    r.line(f"  {nm:<34} {W:10.0f} {U:10.0f}   {W / U:6.3f}")
    cv[nm] = (W, U, W / U)
zc = z_crit()
r.kv("table depth at which W = U", zc, ".3f", "m")
r.kv("same without cover", z_crit(0.0), ".3f", "m")
r.kv("water inside that brings W = U up to the ground", (uplift(0) - weight(0)) / (GW * ix * iy), ".3f", "m")
r.line()
r.line("friction on the walls, table at 0.60 m")
r.line("  K     delta   friction kN   (W + F)/U   table depth for balance")
fr = {}
for K, d in ((0.0, 0.0), (0.2, 10.0), (0.3, 10.0), (0.3, 20.0), (0.5, 20.0)):
    f = friction(0.6, K, d)
    lo, hi = -2.0, 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        bal = weight(mid) + friction(mid, K, d) - GW * (zb - mid) * A
        lo, hi = (lo, mid) if bal > 0 else (mid, hi)
    fr[(K, d)] = (f, (weight(0.6) + f) / uplift(0.6), 0.5 * (lo + hi))
    r.line(f"  {K:3.1f}   {d:4.0f}   {f:8.0f}      {fr[(K, d)][1]:6.3f}      {fr[(K, d)][2]:6.3f}")
r.line()
r.kv("intensity over the night", i8, ".2f", "mm/h")
r.kv("rain of the night", P, ".1f", "mm")
r.kv("air share of the made ground", air, ".4f")
r.kv("drainable pore space of the gravel (assumed)", air_g, ".3f")
r.kv("rise of a table under open ground if ALL of it goes down", up_uniform, ".3f", "m")
r.kv("rain needed for the rise from 2 m to the balance depth", (2.0 - zc) * air * 1000, ".0f", "mm")
w = N["ring_m"]
Ag = (ox + 2 * w) * (oy + 2 * w) - A
r.kv("plan area of the ring of backfill", Ag, ".1f", "m2")
r.kv("water that fills the ring from 2 m to the balance depth", Ag * air_g * (2.0 - zc), ".2f", "m3")
r.line()
r.line("night model: runoff of a paved yard goes into the ring")
r.line("  yard m2  runoff m3  top level m   at h   W=U at h   rise m  at 40 m, hour 8")
res = {}
SOAK = 1.0 - RF["runoff_C"][2]
Y = N["yard_m2"]
r.kv("share of the rain that soaks into the green ground", SOAK, ".2f")
for yard in (0.0, 1000.0, 1500.0, Y, 3000.0):
    rows, Vin, leak = night(yard, SOAK)
    j = int(np.argmin(rows[:, 1]))
    t_c = next((x[0] for x in rows if x[1] <= zc + 1e-9), float("nan"))
    res[yard] = (rows, Vin, leak, rows[j, 1], rows[j, 0], t_c, rows[-1, 2], far8(rows))
    r.line(f"  {yard:6.0f}   {Vin:8.1f}  {rows[j, 1]:9.3f}  {rows[j, 0]:7.1f}  {t_c:8.2f}  {rows[-1, 2]:8.3f}  {far8(rows):7.3f}")
base_rows = res[Y][0]
lo, hi = 1000.0, 4000.0
for _ in range(14):
    mid = 0.5 * (lo + hi)
    lo, hi = (lo, mid) if night(mid, SOAK, dr=0.5)[0][-1, 2] > 0 else (mid, hi)
Y0 = 0.5 * (lo + hi)
r.kv("smallest yard that lifts the tank at all", Y0, ".0f", "m2")
hard = c.hv(43, "space.site_area") * 1e4 * RF["area_share"][1]
r.kv("paved area of the campus", hard, ".0f", "m2")
r.kv("runoff that the smallest yard gives", RF["runoff_C"][1] * P / 1000 * Y0, ".0f", "m3")
r.line()
r.line("the two waters, one at a time (yard %.0f m2)" % Y)
r.line("  case                     ring level m  at 40 m    W/U if held    rise m")
four = {}
for nm, yd, so in (("neither", 0.0, 0.0), ("rain in the ground only", 0.0, SOAK), ("yard runoff only", Y, 0.0), ("both", Y, SOAK)):
    rows, _, _ = night(yd, so)
    lv = rows[:, 1].min()
    four[nm] = (lv, far8(rows), rows[-1, 2])
    r.line(f"  {nm:<24} {lv:9.3f}  {far8(rows):9.3f}   {weight(lv) / uplift(lv):9.3f}   {rows[-1, 2]:9.3f}")
rows, _, _ = night(0.0, SOAK, cov=0.0)
nc_rise = rows[-1, 2]
r.kv("rain only, but no soil on the roof: rise", nc_rise, ".3f", "m")
b = {}
night(Y, SOAK, bal=b)
rise0 = res[Y][6]
fill, lift = Ag * air_g * (2.0 - zc), (Ag * air_g + A) * rise0
r.line()
r.line("water of the backfill until the rain stops")
r.kv("from the yard", res[Y][1], ".1f", "m3")
r.kv("rain on the roof and on the ring itself", b["roof_and_ring"], ".1f", "m3")
r.kv("fills the ring up to the balance depth", fill, ".1f", "m3")
r.kv("follows the rise of water and tank", lift, ".1f", "m3")
r.kv("lost into the sand by hour 8", b["lost8"], ".1f", "m3")
r.line()
r.line("yard %.0f m2, other things changed one at a time" % Y)
var = {}
for nm, kw in (("as above", {}), ("no rain soaks into the green ground", dict(recharge=0.0)), ("ring 0.5 m", dict(ring=0.5)), ("ring 2 m", dict(ring=2.0)),
               ("sand 2 x more permeable", dict(kf=2.0)), ("sand 0.5 x", dict(kf=0.5)), ("half the cell size", dict(dr=0.125)), ("outer edge 160 m", dict(rmax=160.0)),
               ("pore space of the gravel 0.35", dict(gravel=0.35)), ("air of the made ground 0.12 (Sr 0.7)", dict(fill=0.1235)), ("air of the made ground 0.29 (Sr 0.3)", dict(fill=0.2882)),
               ("water table at 1.5 m before the rain", dict(z0=1.5)), ("water table at 2.5 m before the rain", dict(z0=2.5)), ("rain over 24 h, same curve", dict(hours=24.0, t_end=30.0))):
    rows, Vin, leak = night(Y, **{**dict(recharge=SOAK), **kw})
    var[nm] = (rows[:, 1].min(), rows[-1, 2])
    r.line(f"  {nm:<36} top {rows[:, 1].min():6.3f} m  rise {rows[-1, 2]:6.3f} m")
rows_h, _, _ = night(Y, SOAK, floats=False)
zf = rows_h[:, 1].min()
r.kv("highest level if the tank could not move", zf, ".3f", "m")
need = uplift(zf) - weight(zf)
r.kv("force that must hold it at that level", need, ".0f", "kN")
r.kv("  the same over the weight", need / weight(zf), ".3f")
r.kv("uplift minus weight at the level of 0.68 m", uplift(res[Y][3]) - weight(res[Y][3]), ".0f", "kN")
r.line("  holding force kN    rise m")
held = {}
for Fh in (0.0, 130.0, 190.0, 262.0, 285.0):
    held[Fh] = night(Y, SOAK, hold=Fh)[0][-1, 2]
    r.line(f"  {Fh:10.0f}   {held[Fh]:12.3f}")
r.kv("water under the tank at the largest rise", A * res[Y][6], ".1f", "m3")
r.kv("lost into the sand in 24 h", res[Y][2], ".1f", "m3")
r.save(c.out("l_g_night"))
c.publish(night_P=P, night_i=i8, air=air, z_balance=zc, z_balance_nocover=z_crit(0.0), night_rise=res[Y][6], night_level=res[Y][3], night_tc=res[Y][5],
          night_40m=res[Y][7], night_Vin=res[Y][1], night_uniform=up_uniform, night_rise_half=var["half the cell size"][1], rain_needed_mm=(2.0 - zc) * air * 1000,
          ring_m3=fill, ring_lift=lift, ring_lost8=b["lost8"], ring_direct=b["roof_and_ring"], hold_need=need, held_130=held[130.0], held_190=held[190.0],
          rise_rain=four["rain in the ground only"][2], rise_yard=four["yard runoff only"][2], lev_yard=four["yard runoff only"][0], far_yard=four["yard runoff only"][1],
          far_rain=four["rain in the ground only"][1], rise_nocover_rain=nc_rise, night_yard0=Y0, night_level0=res[0.0][3], night_level1500=res[1500.0][3], night_fixed=rows_h[:, 1].min())
p = os.path.join(c.ROOT, "diagrams", "data", "ch47-night.csv")
with open(p, "w", encoding="utf-8", newline="\n") as fh:
    wr = csv.writer(fh, lineterminator="\n")
    wr.writerow(["h", "ring", "rise", "far", "dry"])
    for a, b in zip(base_rows[::4], res[0.0][0][::4]):
        wr.writerow([f"{a[0]:.3f}", f"{a[1]:.4f}", f"{a[2]:.4f}", f"{a[3]:.4f}", f"{b[1]:.4f}"])
