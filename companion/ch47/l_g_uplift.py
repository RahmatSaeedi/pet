"""Lesson g-uplift: pore pressure on the base of a buried empty tank and the
flotation factor for three water tables, including the 100-year flood level
of Chapter 42 read by name."""
import common as c
import model as m
from homayoun.report import Report

F = c.R("footing")
L = c.R("soil_layers")
RF = c.R("rainfall")
grade = RF["grade_m"]
flood = c.hv(42, "flood.level_100a_ML")
zflood = grade - flood
ix, iy, dep, tw, ts, cover = F["tank_x_m"], F["tank_y_m"], F["tank_inner_depth_m"], F["wall_t_m"], F["slab_t_m"], F["tank_cover_m"]
ox, oy = ix + 2 * tw, iy + 2 * tw
area = ox * oy
zb = cover + ts + dep + ts
gc = F["gamma_concrete"]
v_slabs = 2 * area * ts
v_walls = (area - ix * iy) * dep
W_c = gc * (v_slabs + v_walls)
g_soil = m.layer_gamma(L, 0, False)
g_sat = m.layer_gamma(L, 0, True)


def W_of(zw):
    """Concrete plus cover soil: moist above the water table, saturated below it."""
    dry = min(max(zw, 0.0), cover)
    return W_c + (g_soil * dry + g_sat * (cover - dry)) * area


W_soil = g_soil * cover * area
W = W_c + W_soil
r = Report()
r.line("buried tank, empty: outer plan %.2f x %.2f m, base at %.2f m, cover %.2f m" % (ox, oy, zb, cover))
r.kv("concrete volume (slabs + walls)", v_slabs + v_walls, ".3f", "m3")
r.kv("concrete weight", W_c, ".1f", "kN")
r.kv("soil cover weight (moist, %.3f kN/m3)" % g_soil, W_soil, ".1f", "kN")
r.kv("resisting weight W (table below the cover)", W, ".1f", "kN")
r.kv("with the table at grade the cover is saturated: W", W_of(0.0), ".1f", "kN")
r.kv("grade (assumed)", grade, ".2f", "m")
r.kv("flood level read from Chapter 42", flood, ".4f", "m")
r.kv("depth of the flood table below grade", zflood, ".4f", "m")
r.line()
r.line("  water table depth   head at base   uplift kN    W/U")
res = {}
for nm, zw in (("design 2.0 m", 2.0), ("100-year flood table", zflood), ("table at grade", 0.0), ("table 4.0 m", 4.0)):
    h = max(zb - zw, 0.0)
    U = m.GW * h * area
    res[nm] = (h, U, W_of(zw) / U)
    r.line(f"  {nm:<20} {h:9.3f}   {U:10.1f}   {W_of(zw) / U:6.3f}")
r.line()
h0 = zb - 0.0
U0 = m.GW * h0 * area
r.kv("extra weight to reach FS = 1.0 with the table at grade", max(U0 - W_of(0.0), 0.0), ".1f", "kN")
dflood = res["100-year flood table"]
r.kv("extra weight for FS = 1.10 at the flood table", max(1.10 * dflood[1] - W, 0.0), ".1f", "kN")
r.kv("same as water depth in the tank", max(1.10 * dflood[1] - W, 0.0) / (m.GW * ix * iy), ".4f", "m")
r.kv("water depth in the tank that gives FS = 1 at grade table", max(U0 - W_of(0.0), 0.0) / (m.GW * ix * iy), ".4f", "m")
r.kv("uplift per m2 of base at the flood table", m.GW * dflood[0], ".3f", "kPa")
r.kv("weight per m2 of plan", W / area, ".3f", "kPa")

# the flood level is itself an estimate: Chapter 42 prints its standard error and the generator truth in the key's note
se100 = c.hnote_num(42, "flood.level_100a_ML", r"standard error ([0-9.]+) m")
truth100 = c.hnote_num(42, "flood.level_100a_ML", r"truth of the generator ([0-9.]+) m")
r.line()
r.line("flood level against the uncertainty Chapter 42 prints (grade %.2f m)" % grade)
r.line(f"se {se100:.3f} m, generator truth {truth100:.3f} m: read from the key's note")
r.line("  level m   in se      table depth   W/U")


def fs_at(level):
    zw = grade - level
    return W_of(zw) / (m.GW * max(zb - zw, 0.0) * area)


lo, hi = flood, flood + 3.0
for _ in range(80):
    mid = 0.5 * (lo + hi)
    lo, hi = (mid, hi) if fs_at(mid) > 1.0 else (lo, mid)
level_fs1 = 0.5 * (lo + hi)
fs_rows = []
for nm, lev in (("read ML", flood), ("read + 0.5 se", flood + 0.5 * se100), ("read + 1 se", flood + se100), ("FS = 1", level_fs1), ("generator truth", truth100)):
    fs_rows.append((nm, lev, (lev - flood) / se100, fs_at(lev)))
    r.line(f"  {lev:7.4f}  {(lev - flood) / se100:6.2f}   {grade - lev:9.4f}   {fs_at(lev):6.4f}   ({nm})")
r.save(c.out("l_g_uplift"))
c.publish(W_tank=W, W_conc=W_c, W_soil_cover=W_soil, zb_tank=zb, area_tank=area, U_design=res["design 2.0 m"][1], FS_design=res["design 2.0 m"][2],
          U_flood=dflood[1], FS_flood=dflood[2], zflood=zflood, U_grade=U0, FS_grade=W_of(0.0) / U0, extra_FS1=max(U0 - W_of(0.0), 0.0),
          extra_fs110_flood=max(1.10 * dflood[1] - W, 0.0), head_flood=dflood[0], flood_read=flood, flood_se=se100, flood_truth=truth100, level_fs1=level_fs1, fs_flood_truth=fs_at(truth100), fs_flood_1se=fs_at(flood + se100))
