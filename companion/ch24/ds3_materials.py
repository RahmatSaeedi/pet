"""DS-III tasks 6-7: the oxide range, gap narrowing, fission density,
silicon in aluminium, helium-3 and ageing of beryllium.

Owner chapters (read by name): Ch 24 (this chapter) owns the material
properties and the oxide relations; Ch 19 and Ch 21 supply the thermal
states; Ch 20 the gap tolerance; Ch 19 `l_burnup` prints its own
fission-density route next to Ch 24's.
New arithmetic: Ch 24's own oxide functions at the hottest wall point of the
core of the reference state (water-filled trap), which Ch 24 does not
evaluate; the sensitivity of the oxide to the wall temperature; the
percentage bases of the two fission densities; what one hot cycle of
measurement can tell apart.

Writes expected/ds3_materials.txt.
"""
from __future__ import annotations

import math

from ds3_lib import R, Report, handover, pct_of, read_cols, read_kv

import ds3_flow  # the two hot channels at their hottest wall point
import lessons_e  # Chapter 24's own corrosion lessons (thermal_state, griess_hrr)
import model as m24  # Chapter 24 model (plain-named, resolved by the loader)

K0 = 273.15


# [start: oxide]
def oxide_at(ts_c: float, tb_c: float, q_w_cm2: float, hours: float,
             k_ox: float) -> dict:
    """Griess (pH 5.7-7, and pH 5 = the pH of Pawel's tests) and Pawel
    thickness at one thermal state, and the temperature drop q'' x / k_ox
    across the Griess layer (pH 5.7-7)."""
    g, pw = R("materials24.griess"), R("materials24.pawel")
    x_g = m24.griess_thickness_um(hours, ts_c + K0, g["a_mil"][1], g["p"],
                                  g["b_K"])
    x_5 = m24.griess_thickness_um(hours, ts_c + K0, g["a_mil"][0], g["p"],
                                  g["b_K"])
    x_p = m24.pawel_thickness_um(hours, tb_c + K0, q_w_cm2 / 100.0, 0.0,
                                 pw["n"], pw["k0"], pw["b_K"],
                                 pw["flux_coeff_K_per_MW_m2"])
    return dict(griess=x_g, griess5=x_5, pawel=x_p, drop=m24.oxide_dt(q_w_cm2, x_g, k_ox))
# [end: oxide]


def _hfir(days: int) -> float:
    """HFIR dk/k (%) after `days` d, from the line Ch 24 printed."""
    import re
    from ds3_lib import _path
    with open(_path(24, "l_be_poison"), encoding="utf-8") as fh:
        for line in fh:
            m = re.search(rf"{days} d (-?\d+\.\d+)", line)
            if m:
                return float(m.group(1))
    raise KeyError(f"HFIR {days} d")


def net_gap(x_um: float) -> float:
    """Oxide on the two facing walls, net of the metal eaten, % of the gap."""
    grown = read_kv(24, "l_plate", "oxide formed per metal eaten (Griess)")
    gap = read_kv(24, "l_plate", "water channel")
    return 100.0 * 2 * x_um * (1 - 1 / grown) / gap


def far(d_ox: dict) -> dict:
    """How far our core lies from the Griess tests (ORNL-3541): flux range of
    the relation, and the longest test found in the report (737 h)."""
    q_low = R("materials24.griess")["q_valid_MW_m2"][0]
    return dict(flux=q_low / (d_ox["ours"]["q"] / 100.0))


GRIESS_LONGEST_H = 737.0       # ORNL-3541, section on localized attack
SI_HFBR = 3.2e23               # Weeks et al. 1987, Table 3, thermal, 1/cm2


def solve() -> dict:
    h19, h21 = handover(19), handover(21)
    _, out = lessons_e.griess_hrr()
    k_ox = h19["k_oxide_W_mK"]
    cyc, res = out["cyc_h"], out["res_h"]
    fb = float(R("ch24.ds3_oxide_state")["bulk_rise_fraction"])   # A-477
    t_in = float(R("hrr.inlet_temperature"))
    half = lambda t_out: t_in + fb * (t_out - t_in)        # noqa: E731
    q_b, q_o = h21["q_peak_W_m2"] / 1e4, h21["q_peak_water_trap_W_m2"] / 1e4
    states = {
        # benchmark factors: the state of Chapter 24's published range
        "bench": (h21["Tw_max_C"], half(h21["T_out_hot_C"]), q_b),
        # the same channel, mixed method (temperature only)
        "mixed": (h21["mixed_Tw_max_C"], half(h21["T_out_hot_C"]), q_b),
        # hottest wall point of the core with the water-filled trap
        "ours": (h21["Tw_max_water_trap_C"],
                 half(h21["T_out_water_trap_C"]), q_o)}
    ox = {}
    for name, (ts, tbk, q) in states.items():
        ox[name] = dict(ts=ts, tb=tbk, q=q,
                        one=oxide_at(ts, tbk, q, cyc, k_ox),
                        life=oxide_at(ts, tbk, q, res, k_ox))
    g = R("materials24.griess")
    t = ox["bench"]["ts"] + K0
    slope = g["b_K"] / (t * t)
    gap = {(w, k): read_kv(24, "l_plate", f"gap decrease, {w}: {k}")
           for w in ("hot-spot bound", "mean plate")
           for k in ("meat swelling", "oxide net of metal", "total")}
    ten = (read_kv(24, "l_griess", "10 K: Griess, T_s 79.5 -> 89.5 C, life "
                   "ratio"),
           read_kv(24, "l_griess", "10 K: Pawel, water +10 K at hot-spot "
                   "flux, ratio"))
    # fission density: Ch 24 owner and Ch 19's own route
    f24 = read_kv(24, "l_fission", "fission density in the meat")
    f19 = read_kv(19, "l_burnup", "this chapter: F_d at the discharge "
                  "burnup")
    # gap closure
    sw = {k: read_cols(24, "we6_swelling", k) for k in
          ("element average", "hot element x F_R", "hot spot x F_R x F_z")}
    be = dict(
        planning=read_kv(24, "we4_be_replace", "illustrative planning fluence"),
        per_year=read_kv(24, "we4_be_replace",
                         "front-face fluence per CDR year"),
        life=read_kv(24, "we4_be_replace", "A: front-row life, no row swap"),
        one_swap=read_kv(24, "we4_be_replace", "C: life with that swap"),
        best_swap=read_kv(24, "we4_be_replace",
                          "C: life with the best single swap"),
        t0=read_kv(24, "l_be_poison", "tritium at shutdown"),
        he0=read_kv(24, "l_be_poison", "He-3 at shutdown"),
        rho0=read_kv(24, "l_be_poison", "its reactivity (model change)"),
        out={d: read_cols(24, "l_be_poison", str(d)) for d in
             (30, 96, 192, 384, 730)},
        hfir={d: _hfir(d) for d in (96, 192, 384, 730)})
    tc = ds3_flow.two_channels()
    local = {}
    for name in ("bench", "ours"):
        q = tc[name]["q"] / 1e4                  # W/cm2 at the hottest wall
        x = ox[name]["life"]["griess"]
        dt_ox = m24.oxide_dt(q, x, k_ox)
        local[name] = dict(q=q, drop=dt_ox, metal=ox[name]["ts"] + dt_ox,
                           net=net_gap(x),
                           slope=g["b_K"] / (ox[name]["ts"] + K0) ** 2)
    swell = gap["hot-spot bound", "meat swelling"]
    for name in local:
        local[name]["low"] = local[name]["net"]
        local[name]["high"] = local[name]["net"] + swell
    kim = {}
    c_kim, v_ch = R("materials24.kim2020"), handover(20)["v_channel_m_s"]
    for name in ("bench", "ours"):
        for ph in (5.0, 5.5, 6.0, 6.5):
            kim[name, ph] = tuple(m24.kim_thickness_um(
                [[h / 24.0, ox[name]["ts"], ox[name]["q"] / 100.0, ph]],
                v_ch, c_kim) for h in (cyc, res))
    si = {k: read_cols(24, "we5_silicon", k) for k in ("flux trap",
                                                       "in-core")}
    return dict(h19=h19, h21=h21, k_ox=k_ox, cyc=cyc, res=res, ox=ox,
                slope=slope, gap=gap, ten=ten, f24=f24, f19=f19, sw=sw, g=g,
                be=be, si=si, local=local, swell=swell, kim=kim, far=far(ox),
                years_hfbr={k: x[2] * SI_HFBR / 1e23 for k, x in si.items()},
                si_level=read_kv(24, "we5_silicon",
                                 "Si at 1e23 thermal (HFIR/HFBR level)"))


def report(d: dict) -> Report:
    ox = d["ox"]
    r = Report()
    r.line("DS-III tasks 6-7: oxide, gap, fission density, Al, beryllium")
    r.line()
    r.line("(a) Oxide range at the hottest wall point of the two channels")
    r.kv("oxide conductivity (Ch 24)", d["k_ox"], ".3f", "W/(m K)")
    r.kv("one hot cycle at power", d["cyc"], ".1f", "h")
    r.kv("fuel residence at power", d["res"], ".0f", "h")
    rows = [[n, x["ts"], x["q"], x["one"]["pawel"], x["one"]["griess"],
             x["life"]["pawel"], x["life"]["griess"], x["life"]["drop"]]
            for n, x in ox.items()]
    r.table(["state", "Ts C", "q W/cm2", "P 1 cyc", "G 1 cyc", "P life",
             "G life", "dT K"], rows,
            ["", ".2f", ".2f", ".3f", ".2f", ".3f", ".2f", ".2f"])
    r.line("bench = benchmark factors; mixed = the same channel, mixed method;")
    r.line("ours = core with the water-filled trap (Ch 24 does not print it)")
    r.line("P = Pawel, G = Griess (pH 5.7-7), um; dT = drop across the")
    r.line("Griess life layer at that flux; wall maximum held for all hours")
    b, o, mix = ox["bench"], ox["ours"], ox["mixed"]
    g = d["g"]
    r.kv("hand: exp(-4600/T_s), benchmark factors", math.exp(
        -g["b_K"] / (b["ts"] + K0)), ".4e")
    r.kv("hand: exp(-4600/T_s), our core", math.exp(
        -g["b_K"] / (o["ts"] + K0)), ".4e")
    r.kv("hand: a in um (pH 5.7-7)", g["a_mil"][1] * 25.4, ".0f", "um")
    r.kv("hand: t^0.778, one cycle", d["cyc"] ** g["p"], ".1f")
    r.kv("hand: t^0.778, residence", d["res"] ** g["p"], ".1f")
    r.kv("Griess, our core / benchmark factors", o["life"]["griess"]
         / b["life"]["griess"], ".3f")
    r.kv("Griess / Pawel, one cycle, benchmark", b["one"]["griess"]
         / b["one"]["pawel"], ".0f")
    r.kv("Griess / Pawel, life, benchmark", b["life"]["griess"]
         / b["life"]["pawel"], ".0f")
    r.kv("Griess / Pawel, one cycle, our core", o["one"]["griess"]
         / o["one"]["pawel"], ".0f")
    r.kv("Griess / Pawel, life, our core", o["life"]["griess"]
         / o["life"]["pawel"], ".0f")
    r.kv("d ln X / dT = b/T^2 at the benchmark wall", 100 * d["slope"],
         ".2f", "% per K")
    lo = d["local"]
    r.kv("  at the wall of our hot channel", 100 * lo["ours"]["slope"],
         ".2f", "% per K")
    r.line("same water for both relations (pH 5, the pH of Pawel's tests):")
    for n, x in (("benchmark", b), ("our core", o)):
        r.kv(f"  Griess pH 5, one cycle, {n}", x["one"]["griess5"], ".2f",
             "um")
        r.kv(f"  Griess pH 5, life, {n}", x["life"]["griess5"], ".2f", "um")
        r.kv(f"  Griess / Pawel at pH 5, life, {n}", x["life"]["griess5"]
             / x["life"]["pawel"], ".0f")
    r.kv("Griess flux range / our peak flux", d["far"]["flux"], ".2f")
    r.kv("residence / longest Griess test found (737 h)",
         d["res"] / GRIESS_LONGEST_H, ".1f")
    for n in ("bench", "ours"):
        r.kv(f"drop across the Griess life layer at the wall point, {n}",
             lo[n]["drop"], ".1f", "K")
    r.kv("metal/oxide interface with that layer, our core",
         lo["ours"]["metal"], ".0f", "C")
    r.line("Kim relation at the hottest wall point (um: one cycle, life)")
    r.table(["pH", "bench 1 cyc", "bench life", "ours 1 cyc", "ours life"],
            [[f"{ph:.1f}", *d["kim"]["bench", ph], *d["kim"]["ours", ph]]
             for ph in (5.0, 5.5, 6.0, 6.5)],
            ["", ".1f", ".1f", ".1f", ".1f"])
    r.line("Kim's seven reactor tests: pH 5.2-6.5, 6.6-12 m/s; here 3.06 m/s")
    r.kv("+10 K: Griess ratio", d["ten"][0], ".3f")
    r.kv("+10 K: Pawel ratio", d["ten"][1], ".3f")
    r.kv("mixed method: Griess life", mix["life"]["griess"], ".2f", "um")
    qg = read_kv(24, "l_griess", "Griess validity: q'' from")
    qh = read_kv(24, "l_griess", "HRR hot-spot q''")
    vp = read_kv(24, "l_griess", "Pawel validity: velocity from")
    vh = read_kv(24, "l_griess", "HRR channel velocity (Ch 20/21)")
    r.kv("Griess published flux range starts at", qg, ".2f", "MW/m2")
    r.kv("  this reactor's hot-spot flux (Ch 21)", qh, ".3f", "MW/m2")
    r.kv("  extrapolation factor (Ch 24 final)", read_kv(
        24, "l_griess", "  Griess extrapolated in flux by"), ".2f")
    r.kv("Pawel published velocity range starts at", vp, ".0f", "m/s")
    r.kv("  this reactor's velocity (Ch 20/21)", vh, ".3f", "m/s")
    r.kv("  extrapolation factor (Ch 24 final)", read_kv(
        24, "l_griess", "  Pawel extrapolated in velocity by"), ".2f")
    cl = read_cols(19, "l_layers", "clean")
    gr = read_cols(19, "l_layers", "end of life, Griess")
    mx = read_cols(19, "l_layers", "end of life, mixed ref.")
    r.kv("Ch 19 spec hot-spot centre, clean", cl[2], ".2f", "C")
    r.kv("  end of life, Griess (band upper end)", gr[2], ".2f", "C")
    r.kv("  end of life, mixed reference method", mx[2], ".2f", "C")
    r.kv("  oxide penalty, mixed reference", mx[2] - cl[2], ".2f", "K")
    r.kv("  oxide R / film R, mixed reference", read_cols(
        19, "l_oxide", "end of life, mixed ref.")[2], ".3f")
    r.line()
    r.line("(c) Fission density at the discharge burnup (D-912b)")
    r.kv("Ch 24 (owner, through Ch 14 energy)", d["f24"], ".4e", "1/cm3")
    r.kv("Ch 19 own route (capture/fission)", d["f19"], ".4e", "1/cm3")
    r.kv("Ch 24 above Ch 19, base Ch 19", pct_of(d["f24"], d["f19"]),
         "+.2f", "%")
    r.kv("Ch 19 below Ch 24, base Ch 24", pct_of(d["f19"], d["f24"]),
         "+.2f", "%")
    r.line()
    r.line("(d) Fuel swelling: channel narrowing at discharge (Ch 24)")
    gap_nom = float(R("hrr.water_channel"))
    tol = handover(20)["gap_tolerance_mm"]
    flow = handover(20)["flow_ratio_hot"]
    n_exp = math.log(flow) / math.log(1 + tol / gap_nom)
    r.kv("Ch 20 gap tolerance, share of the gap", 100 * tol / gap_nom,
         "+.2f", "%")
    r.kv("Ch 20 hot flow ratio for that tolerance", flow, ".4f")
    r.kv("local exponent d ln Q / d ln gap", n_exp, ".3f")
    rows = []
    for k, v in d["sw"].items():
        gap_pct = v[3]
        rows.append([k, v[0], v[1], gap_pct,
                     (1 - gap_pct / 100.0) ** n_exp])
    r.table(["place", "F 1/cm3", "dV/V %", "gap %", "flow x (est)"], rows,
            ["", ".3e", ".2f", ".2f", ".4f"])
    r.line("upper bound; flow x = (1 - gap)^exponent, a teaching estimate")
    r.line("with the exponent of the Ch 20 tolerance; NOT added in Ch 20/21")
    r.line()
    r.line("plate thickening: swelling and oxide (Ch 24 l_plate), % of gap")
    r.table(["place", "swelling", "oxide net", "total"],
            [[w] + [d["gap"][w, k] for k in ("meat swelling",
                                             "oxide net of metal", "total")]
             for w in ("mean plate", "hot-spot bound")],
            ["", ".2f", ".2f", ".2f"])
    r.line("per hot channel: oxide net; with 0 and with the 2.63 % swelling")
    r.line("(swelling at 1.4 x 1.311, computed for neither hot channel)")
    r.table(["channel", "oxide net", "+ no swelling", "+ swelling"],
            [[n, d["local"][n]["net"], d["local"][n]["low"],
              d["local"][n]["high"]] for n in ("bench", "ours")],
            ["", ".2f", ".2f", ".2f"])
    r.line()
    r.line("(e) Aluminium and silicon near the trap (Ch 24)")
    r.kv("Al cladding dpa over the residence", read_kv(
        24, "l_dpa_rate", "Al cladding dpa over residence"), ".2f", "dpa")
    r.kv("cycles to discharge", read_kv(
        24, "l_dpa_rate", "cycles to discharge (50 % / 4.114 %)"), ".2f")
    r.kv("dpa per hot cycle (hand: dpa / cycles)", read_kv(
        24, "l_dpa_rate", "Al cladding dpa over residence") / read_kv(
        24, "l_dpa_rate", "cycles to discharge (50 % / 4.114 %)"), ".3f")
    r.kv("silicon at the HFIR/HFBR level (1e23 thermal)", read_kv(
        24, "we5_silicon", "Si at 1e23 thermal (HFIR/HFBR level)"), ".3f",
        "wt %")
    r.kv("years of a 6061 part to the HFIR silicon level: flux trap",
         read_cols(24, "we5_silicon", "flux trap")[2], ".1f", "a")
    r.kv("  in-core", read_cols(24, "we5_silicon", "in-core")[2], ".1f",
         "a")
    r.kv("years to 3.2e23 thermal (HFBR specimens): flux trap",
         d["years_hfbr"]["flux trap"], ".0f", "a")
    r.kv("  in-core", d["years_hfbr"]["in-core"], ".0f", "a")
    r.line()
    r.line("(f) Beryllium reflector ageing (Ch 24; illustrative fluence)")
    r.kv("slab k gain, Be against water", read_kv(
        24, "l_be_reflector", "reactivity gained, Be vs water"), ".0f",
        "pcm")
    r.kv("illustrative planning fluence (E > 1 MeV)", read_kv(
        24, "we4_be_replace", "illustrative planning fluence"), ".2e",
        "n/cm2")
    r.kv("front-face fluence per CDR year", read_kv(
        24, "we4_be_replace", "front-face fluence per CDR year"), ".3e",
        "n/cm2")
    r.kv("tritium in Be at shutdown (10 a at power)", read_kv(
        24, "l_be_poison", "tritium at shutdown"), ".3e", "1/cm3")
    r.kv("He-3 in Be at shutdown", read_kv(
        24, "l_be_poison", "He-3 at shutdown"), ".3e", "1/cm3")
    r.kv("lambda_T x outage (384 d)", read_kv(
        24, "we3_be_poison", "lambda_T x outage"), ".5f")
    r.kv("He-3 after the 384 d outage", read_cols(
        24, "l_be_poison", "384")[0], ".3e", "1/cm3")
    r.kv("front-row life, no row swap", read_kv(
        24, "we4_be_replace", "A: front-row life, no row swap"), ".1f", "a")
    r.kv("front-row life, with row swap", read_kv(
        24, "we4_be_replace", "B: life with row swap (mean)"), ".1f", "a")
    r.kv("He-3 poison after 10 a at power", read_kv(
        24, "l_be_poison", "its reactivity (model change)"), ".0f", "pcm")
    for days in ("30", "384", "730"):
        row = read_cols(24, "l_be_poison", days)
        r.kv(f"outage {days} d: total poison / extra over stop", row[3],
             ".0f", "pcm")
        r.kv(f"  extra over the value at stop ({days} d)", row[4], ".0f",
             "pcm")
    r.kv("hand: 96 d, He-3 made by decay", d["be"]["t0"] * (1 - math.exp(
        -math.log(2) / (12.32 * 365.25) * 96)), ".3e", "1/cm3")
    r.kv("one swap at half the life", d["be"]["one_swap"], ".1f", "a")
    r.kv("best single swap", d["be"]["best_swap"], ".1f", "a")
    for days in (96, 192, 384):
        row = read_cols(24, "l_be_poison", str(days))
        hf = _hfir(days)
        r.kv(f"HFIR {days} d (SCALE dk/k, percent)",
             hf, "+.3f", "%")
        r.kv(f"  model extra over stop ({days} d), pcm", row[4], ".0f")
        r.kv(f"  model above HFIR magnitude, base HFIR",
             pct_of(row[4], 1e3 * hf), "+.1f", "%")
    return r


def main():
    report(solve()).save("companion/ch24/expected/ds3_materials.txt")


if __name__ == "__main__":
    main()
