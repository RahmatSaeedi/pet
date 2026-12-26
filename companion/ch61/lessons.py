r"""Every number printed in the lessons, the summary and the appendix of proofs of Chapter 61, lesson by lesson.
Run after puzzle.py and shell_mc.py.  Raw strings only.  Run from the project root: python -X utf8 companion/ch61/lessons.py"""
import itertools
import math

import common as c
import model as m
import puzzle as z

T = c.T_F_MIN
G = c.GAMMA["F-18"]
PK, DRV, RT, FL, AIR, SPL, BK, CUS, WE = c.PK, c.DRV, c.RT, c.FL, c.AIR, c.SPL, c.BK, c.CUS, c.WE
SH = c.values("shell")
A6, RO, X = PK["A_dispatch_MBq"], PK["R_out_cm"] / 100, PK["pot_Pb_mm"]
HK = PK["H_per_K"]
NAR, FAR, SUR = SH["25"]["narrow"], SH["25"]["far"], SH["25"]["surf"]
RIN = RO * 100 - X / 10
RHO = float(c.data.nuclear()["shield_attenuation"]["density_g_cm3"]["Pb"])
two = lambda t, h=T: 2 ** (t / h)
EOB = float(c.data.reg("rpharm58.batch_line")["A_eob_MBq"])            # end of bombardment, Chapter 58, read by name
RESIDUE = float(c.data.reg("pet60.hot_lab")["overfill_factor"])           # what stays in vial and syringe, Chapter 60, read by name
INJ = sum(c.HOSP[k][2] for k in c.HOSP) * z.DOSE                          # all injections of one day, MBq


def vial_at(n, first=z.PREP, gap=z.GAP, dose=z.DOSE):
    """Activity (MBq) that must be in the vial on arrival for n patients."""
    return sum(dose * two(first + gap * k) for k in range(n))


def mass_kg(x_mm):
    return 4 / 3 * math.pi * ((RIN + x_mm / 10) ** 3 - RIN ** 3) * RHO / 1000


def one_source_fails(p1, p2, beta):
    """(both, only the main source) without product on one day; the two add up to p1."""
    both = m.p_both_fail(p1, p2, beta)
    return both, p1 - both


def cask_pool(together=False, after_dispatch=False):
    """Smallest pool enough on the quantile of the days: fixed timetable, every cask back after two or three days with probability 1/2 each.
    together: the casks of one day come back together.  after_dispatch: a cask due back today arrives after today's vans have left."""
    n, turn, qu = int(FL["dispatches_per_day"]), FL["cask_turn_days"], FL["pool_quantile"]
    short = math.floor(turn)
    late = turn - short                                                   # probability of one day more
    sure = n * (short + (1 if after_dispatch else 0))
    dist = {0: 1 - late, n: late} if together else {k: math.comb(n, k) * late ** k * (1 - late) ** (n - k) for k in range(n + 1)}
    acc = 0.0
    for k in sorted(dist):
        acc += dist[k]
        if acc >= qu - 1e-12:
            return sure + k


def late_counts(p):
    """{number of vans late: probability} for two vans, each late with probability p."""
    return {0: (1 - p) ** 2, 1: 2 * p * (1 - p), 2: p * p}


if __name__ == "__main__":
    r = c.Report()
    V = {}
    L = r.line
    L("== e-decay")
    for n, h in ((8, 40), (6, 90), (4, 160)):
        a = vial_at(n)
        r.kv(f"{n} patients, {h} min: on arrival; on leaving; factor of the road", f"{a:.0f}; {a * two(h):.0f}; {two(h):.3f}", "", "MBq")
    V["need"] = {k: vial_at(n) * two(h) for k, n, h in (("a", 8, 40), ("b", 6, 90), ("c", 4, 160))}
    r.kv("sum of the three", sum(V["need"].values()), ".0f", "MBq")
    r.kv("factors of the six patients of B", ", ".join(f"{two(120 + 30 * k):.3f}" for k in range(6)), "", "")
    r.kv("one more minute", 100 * (two(1) - 1), ".3f", "%")
    r.kv("ten more minutes", 100 * (two(10) - 1), ".2f", "%")
    for nm in ("Ga-68", "F-18", "Cu-64", "Zr-89"):
        h = c.half_life_s(nm) / 60
        r.kv(f"{nm}: half-life; factor of 98 min; minutes for a factor 2", f"{h:.1f}; {two(98, h):.3f}; {h:.0f}", "", "")
    r.kv("S_k for k = 6 ... 1", ", ".join(f"{sum(two(30 * i) for i in range(k)):.3f}" for k in range(6, 0, -1)), "", "")
    L("== d-shield")
    bare1 = G * A6
    r.kv("bare, 1 m from the centre; at 1.09 m; at the surface 0.09 m", f"{bare1:.0f}; {bare1 / 1.09 ** 2:.0f}; {bare1 / RO ** 2 / 1000:.1f} mGy/h", "", "uGy/h")
    for x in (10, 20, 25, 30, 40):
        s = SH[str(x)]
        r.kv(f"{x} mm: narrow, scatter, ratio, kg", f"1/{1 / s['narrow']:.0f}; 1/{1 / s['far']:.0f}; {s['far'] / s['narrow']:.2f}; {mass_kg(x):.1f}", "", "")
    r.kv("half-value layer, narrow beam", 10 * math.log(2) / c.MU_PB, ".2f", "mm")
    r.kv("half-value layer between 20 and 30 mm, with scatter", 10 * math.log(2) / math.log(SH["20"]["far"] / SH["30"]["far"]), ".2f", "mm")
    # thickness that brings the scattered value to the narrow value of 25 mm
    lo, hi = SH["25"]["far"], SH["30"]["far"]
    x_same = 30 + 10 * math.log(hi / NAR) / math.log(SH["30"]["far"] / SH["40"]["far"])
    r.kv("lead with scatter counted for the narrow value of 25 mm", x_same, ".1f", "mm")
    r.kv("its mass", mass_kg(x_same), ".1f", "kg")
    V.update(x_same=x_same, m25=mass_kg(25), m_same=mass_kg(x_same))
    b57 = c.load(57, "wall_scatter").B(0.511, 25.0)
    r.kv("buildup of a flat wall, Chapter 57, 25 mm", float(b57), ".3f")
    V["b57"] = float(b57)
    L("== d-ti")
    r1 = 1 + RO
    for nm, f in (("narrow", NAR), ("scatter", FAR)):
        k = bare1 * f / r1 ** 2
        r.kv(f"1 m from the surface, {nm}: kerma; H; index", f"{k:.2f} uGy/h; {k * HK:.2f} uSv/h; {k * HK / 10:.3f}", "", "")
        V["TI_" + nm] = k * HK / 10
        V["K1_" + nm] = k
    for nm, f in (("narrow", NAR), ("scatter", SUR)):
        k = bare1 * f / RO ** 2 / 1000
        r.kv(f"surface, {nm}: kerma; H", f"{k:.2f} mGy/h; {k * HK:.2f} mSv/h", "", "")
        V["S_" + nm] = k * HK
    for R in (0.09, 0.15, 0.20):
        r.kv(f"empty box round the pot, {R:.2f} m: surface; index", f"{bare1 * SUR / R ** 2 / 1000 * HK:.2f}; {bare1 * FAR / (1 + R) ** 2 * HK / 10:.2f}", "", "")
    r.kv("index after 98 min", V["TI_scatter"] / two(98), ".2f")
    L("== d-near")
    for s in (0, 5, 10, 30, 100):
        rr = RO * 100 + s
        r.kv(f"{s} cm from the surface: rate over the surface rate", (RO * 100 / rr) ** 2, ".4f")
    for h, d in ((4.0, 9.0), (4.0, 109.0)):
        x = h / 2 / d
        r.kv(f"line source {h:.0f} cm at {d:.0f} cm: over a point", math.atan(x) / x, ".4f")
    six = [((i - 2.5) * 0.30) for i in range(6)]
    ex = sum(1 / (s * s + r1 ** 2) for s in six) * r1 ** 2
    r.kv("row of six, terms", ", ".join(f"{r1 ** 2 / (s * s + r1 ** 2):.3f}" for s in six), "", "")
    r.kv("row of six in units of one index; six over it", f"{ex:.3f}; {6 / ex:.4f}", "", "")
    V["row6"] = 6 / ex - 1
    L("== f-driver")
    d = RO + DRV["d_cab_m"]
    for nm, f in (("narrow", NAR), ("scatter", FAR)):
        k0 = bare1 * f * DRV["T_cab"] / d ** 2
        full = k0 * DRV["trip_min"] / 60
        dose = m.trip_dose_uGy(G, A6, f * DRV["T_cab"], d, DRV["trip_min"], c.LAM_F)
        r.kv(f"{nm}: rate at start; start rate x time; with decay", f"{k0:.3f} uGy/h; {full:.3f}; {dose:.3f} uGy", "", "")
        V["drv_" + nm] = dose
    r.kv("mean over start", m.mean_activity_fraction(90, c.LAM_F), ".4f")
    r.kv("effective minutes of 90, 40, 160", ", ".join(f"{T / math.log(2) * (1 - 1 / two(t)):.1f}" for t in (90, 40, 160)), "", "")
    r.kv("the most effective minutes", T / math.log(2), ".1f")
    g = lambda t: two(t) - 1
    r.kv("same activity on arrival, 160 against 40 min", g(160) / g(40), ".3f")
    r.kv("same activity on leaving, 160 against 40 min", (1 - 1 / two(160)) / (1 - 1 / two(40)), ".3f")
    V["drv_ratio"] = g(160) / g(40)
    r.kv("0.5 m further back", (d / (d + 0.5)) ** 2, ".3f")
    r.kv("8 min at 1 m, loading, with scatter", V["K1_scatter"] * 8 / 60, ".2f", "uGy")
    L("== e-route")
    name = dict(h_a="A", h_b="B", h_c="C", h_d="D")
    fc = dict(zip(RT["stops"], RT["from_campus_min"]))
    bt = {a: dict(zip(RT["stops"], row)) for a, row in zip(RT["stops"], RT["between_min"])}
    for lab, pats in (("lesson", RT["patients"]), ("alt", WE["route_patients_alt"])):
        dem = {k: vial_at(n) for k, n in zip(RT["stops"], pats)}
        rows = m.best_order(RT["stops"], dem, fc, bt, c.DSP["unload_min_per_stop"], c.LAM_F)
        fast = min(rows, key=lambda q: q[1])
        r.kv(lab + ": best", f"{'-'.join(name[k] for k in rows[0][2])} {rows[0][0]:.0f} MBq {rows[0][1]:.0f} min", "", "")
        r.kv(lab + ": shortest road", f"{'-'.join(name[k] for k in fast[2])} {fast[0]:.0f} MBq {fast[1]:.0f} min", "", "")
        r.kv(lab + ": worst; own van for each", f"{'-'.join(name[k] for k in rows[-1][2])} {rows[-1][0]:.0f}; {sum(dem[k] * two(fc[k]) for k in dem):.0f}", "", "MBq")
        V["route_" + lab] = fast[0] / rows[0][0] - 1
    for st in (("h_a", "h_b", "h_c"), ("h_a", "h_d"), ("h_d", "h_b"), ("h_d", "h_a", "h_b")):
        dem = {k: vial_at(n) for k, n in zip(RT["stops"], RT["patients"])}
        rows = m.best_order(list(st), dem, fc, bt, 10.0, c.LAM_F)
        r.kv("-".join(name[k] for k in st), " ; ".join(f"{'-'.join(name[k] for k in o)} {a:.0f}" for a, _, o in rows), "", "")
        r.kv("   own vans", sum(dem[k] * two(fc[k]) for k in st), ".0f")
    P, Q = vial_at(2), vial_at(8)
    r.kv("star: 2 patients at 30 min, 8 at 60; on arrival", f"{P:.0f}, {Q:.0f}", "", "MBq")
    # out and back on two roads: serve P, come back past the campus, go to Q; and the other way round
    pq, qp = P * two(30) + Q * two(30 + 10 + 30 + 60), Q * two(60) + P * two(60 + 10 + 60 + 30)
    r.kv("near first; far first", f"{pq:.0f}; {qp:.0f}; {pq / qp:.3f}", "", "")
    V["star"] = (pq, qp)
    L("== e-fleet")
    a = FL["van_availability"]
    for n in (3, 4, 5):
        r.kv(f"at least 3 of {n}", m.binom_at_least(n, 3, a), ".4f")
    r.kv("exactly k of 4 for k = 4, 3, 2", ", ".join(f"{math.comb(4, k) * a ** k * (1 - a) ** (4 - k):.4f}" for k in (4, 3, 2)), "", "")
    r.kv("of 250 days without three vans: 3, 4 owned", f"{250 * (1 - m.binom_at_least(3, 3, a)):.1f}; {250 * (1 - m.binom_at_least(4, 3, a)):.1f}", "", "")
    r.kv("two vans late with 0.3 each", ", ".join(f"{k}: {v:.2f}" for k, v in late_counts(0.3).items()), "", "")
    D, W = c.A("late")["delay_min"], [w / 100 for w in c.A("late")["trips_per_100"]]
    q = z.BASE
    A0 = z.need(q)
    r.line("two vans: patients lost for each pair of delays")
    for (d1, w1), (d2, w2) in itertools.combinations_with_replacement(list(zip(D, W)), 2):
        k, w = z.served_two(A0 / 2, d1, d2, q)
        r.kv(f"  {d1:.0f} and {d2:.0f} min: per 100 mornings; lost; waited", f"{100 * w1 * w2 * (1 if d1 == d2 else 2):.2f}; {6 - k}; {w:.0f}", "", "")
    f = 2 ** (20 / T)
    lost = 0.0
    for (d1, w1), (d2, w2) in itertools.product(zip(D, W), repeat=2):
        k, _ = z.served_two(A0 * f / 2, d1, d2, q, leave=-20.0)
        lost += 100 * w1 * w2 * (6 - k)
    r.kv("two vans and the margin, per 100", lost, ".2f")
    V["two_and_margin"] = lost
    r.kv("Poisson pool; fixed timetable, back after 2 or 3 days", f"{m.poisson_quantile(15, .95)}; {cask_pool()}", "", "")
    V["pool"] = dict(fixed=cask_pool(), together=cask_pool(together=True), after_dispatch=cask_pool(after_dispatch=True))
    r.kv("the same if the six of a day come back together; if casks arrive after the vans have left", f"{V['pool']['together']}; {V['pool']['after_dispatch']}", "", "")
    r.kv("P(at most 16), P(at most 17)", f"{1 - m.binom_at_least(6, 5, .5):.4f}; {1 - m.binom_at_least(6, 6, .5):.4f}", "", "")
    L("== e-air")
    ds = m.breakeven_km(AIR["f_road_min"], AIR["f_air_min"], AIR["v_road_km_h"], AIR["v_air_km_h"])
    r.kv("minutes per km, road and air", f"{60 / AIR['v_road_km_h']:.4f}; {60 / AIR['v_air_km_h']:.2f}", "", "")
    r.kv("equal at", ds, ".1f", "km")
    r.kv("time there", m.trip_min(ds, AIR["f_road_min"], AIR["v_road_km_h"]), ".0f", "min")
    for dk in (30, 100, 200, 300, 600, 1200):
        t1, t2 = m.trip_min(dk, 20, AIR["v_road_km_h"]), m.trip_min(dk, 150, 600)
        r.kv(f"{dk} km: road, air min; factors", f"{t1:.0f}, {t2:.0f}; {two(t1):.2f}, {two(t2):.2f}", "", "")
    r.kv("+30 min on the ground", m.breakeven_km(20, 180, AIR["v_road_km_h"], 600), ".0f", "km")
    r.kv("Winnipeg: ground minutes; equal at", f"{330 - 110}; {m.breakeven_km(20, 220, AIR['v_road_km_h'], 600):.0f}", "", "km")
    r.kv("Winnipeg factor for 300, 330, 360 min", ", ".join(f"{two(t):.1f}" for t in (300, 330, 360)), "", "")
    r.kv("road at 60, 100, 110 km/h; aircraft at 1200", ", ".join(f"{m.breakeven_km(20, 150, vr, va):.0f}" for vr, va in ((60, 600), (100, 600), (110, 600), (AIR["v_road_km_h"], 1200))), "", "km")
    r.kv("minutes for a factor 10", T * math.log2(10), ".0f")
    V["air_star"] = ds
    L("== g-recon")
    s, dt = 6000.0, 95.0
    e = s / two(dt)
    u = c.U_DC
    r.kv("expected after 95 min", e, ".0f", "MBq")
    for st in (0, 1, 5):
        ut = math.hypot(math.sqrt(2) * u, math.log(2) / T * st)
        r.kv(f"relative uncertainty, clocks {st} min", f"{100 * ut:.2f} %; {e * ut:.0f} MBq", "", "")
    ut = math.hypot(math.sqrt(2) * u, math.log(2) / T)
    r.kv("relative uncertainty of one meter", 100 * u, ".2f", "%")
    for rd in (3180.0, 3560.0):
        r.kv(f"reading {rd:.0f}", f"{rd - e:.0f} MBq, {100 * (rd / e - 1):.1f} %, {(rd / e - 1) / ut:.2f} u", "", "")
    r.kv("minutes behind 3560 for 3295", T * math.log2(3560 / e), ".1f", "min")
    for k in (2, 3):
        r.kv(f"right records outside {k}", f"{m.p_false_flag(k):.4f}; per 1500: {1500 * m.p_false_flag(k):.0f}", "", "")
    L("== h-door")
    door = 1000 * c.hv(58, "line.activity_at_door_GBq")
    S = sum(V["need"].values())
    r.kv("at the door; needed; spare", f"{door:.0f}; {S:.0f}; {door - S:.0f} ({100 * (door / S - 1):.1f} %)", "", "MBq")
    r.kv("spare as minutes", T * math.log2(door / S), ".1f", "min")
    r.kv("injected 18 x 250 over 45.5 GBq", 100 * INJ / EOB, ".2f", "%")
    st = [("eob", EOB), ("door", door), ("needed", S)]
    arr = sum(vial_at(n) for n in (8, 6, 4))
    r.kv("sum on arrival; injected", f"{arr:.0f}; {INJ:.0f}", "", "MBq")
    r.kv("shares of 45.5: door, needed, arrival, injected", ", ".join(f"{100 * x / EOB:.1f}" for x in (door, S, arr, INJ)), "", "%")
    r.kv("decay only to the door", 100 * c.hv(58, "line.survival_to_door"), ".1f", "%")
    r.kv("sites: injected over leaving, A, B, C", ", ".join(f"{100 * n * 250 / V['need'][k]:.0f}" for k, n in (("a", 8), ("b", 6), ("c", 4))), "", "%")
    V.update(door=door, spare_min=T * math.log2(door / S), arr=arr, injected_over_eob=INJ / EOB, spare_min_residue=T * math.log2(door / (S * RESIDUE)))
    r.kv("with what stays in vials and syringes: needed; spare", f"{S * RESIDUE:.0f} MBq; {V['spare_min_residue']:.1f} min", "", "")
    _dem = {k: vial_at(n) for k, n in zip(RT["stops"], RT["patients"])}
    one = [a for a, _, o in m.best_order(["h_a", "h_b", "h_c"], _dem, fc, bt, 10.0, c.LAM_F) if o == ("h_a", "h_b", "h_c")][0]
    r.kv("one van: spare without and with the residue", f"{T * math.log2(door / one):.1f}; {T * math.log2(door / one / RESIDUE):.1f}", "", "min")
    r.kv("everything on the shelf: 30 min before the first", 0, "d")
    L("== c-aa (invented two-way model)")
    for nm, ei in zip(c.DC["names"], c.DC["e_inh_Sv_per_Bq"]):
        qe = m.q_external_MBq(c.GAMMA[nm], c.QM["D_ref_ext_Sv"], c.QM["t_ref_h"], c.QM["d_ref_m"])
        qi = m.q_inhalation_MBq(c.QM["D_ref_inh_Sv"], c.QM["V_room_m3"], c.QM["f_release"], c.QM["B_m3_h"], c.QM["t_inh_h"], ei)
        r.kv(f"{nm}: outside; breathed", f"{qe / 1e3:.0f}; {qi / 1e3:.0f}", "", "GBq")
        V["q_" + nm] = (qe, qi)
    L("== f-spill")
    ar = m.spill_area_m2(SPL["V_mL"], SPL["film_mm"])
    a = m.disc_radius_m(ar)
    r.kv("area; radius", f"{1e4 * ar:.0f} cm2; {100 * a:.1f} cm", "", "")
    for h in (0.1, 0.3, 1.0):
        kd = m.disc_axis_rate_uGy_h(G, A6, a, h)
        r.kv(f"height {h}: disc; point", f"{kd / 1000:.2f}; {bare1 / h ** 2 / 1000:.2f} mGy/h; point/disc {bare1 / h ** 2 / kd:.3f}", "", "")
    r.kv("film 0.1 and 1 mm: radius", ", ".join(f"{100 * m.disc_radius_m(m.spill_area_m2(10, x)):.1f}" for x in (.1, 1)), "", "cm")
    r.kv("1 m, open over closed", bare1 * math.log(1 + a * a) / a ** 2 / V["K1_scatter"], ".0f")
    L("== g-backup")
    p1, p2, be = BK["p_main_day"], BK["p_backup_day"], BK["beta_common"]
    pb, po = one_source_fails(p1, p2, be)
    r.kv("both, independent; with common cause; only the campus", f"{p1 * p2:.4f}; {pb:.4f}; {po:.4f}", "", "")
    r.kv("days in 250: only the campus; both; sum", f"{250 * po:.3f}; {250 * pb:.3f}; {250 * (po + pb):.3f}", "", "")
    for Ld, ret in zip(BK["lead_min"], BK["retainer_units_per_year"]):
        lo_ = m.lost_slots(Ld, BK["first_slot_min"], BK["slot_min"], BK["patients_day"])
        la, bo = 250 * po * lo_, 250 * pb * BK["patients_day"]
        r.kv(f"lead {Ld:.0f}: slots; late; both; price; sum", f"{lo_}; {la:.1f}; {bo:.1f}; {ret:.0f}; {la + bo + ret:.1f}; price of an appointment doubled {2 * (la + bo) + ret:.1f}", "", "")
    r.save(c.out("lessons"))
    c.save_values("lessons", V)
