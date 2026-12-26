"""Design studio DS-VI, tasks 3, 4 and 5: how long, how often together, what
comes out. One event, the loss of the grid.

Published values are read by key from the hand-overs of Chapters 36 to 39.
The programs of those chapters are called only where the studio changes ONE
thing and looks what follows (the pool of Chapter 36, the trees of Chapter 38).
New here: the heat of Cs-134, absent from the network of Chapter 22, with the
range of Chapter 32 (l_g5_cs134), and the time the pool then needs.

Writes expected/ds6_analysis.txt.
"""
from __future__ import annotations

import math

import numpy as np

import common  # noqa: F401  (Chapter 40's own, before any other chapter's)
from ds6_lib import R, Report, val
from homayoun.chapters import load

OUT = "companion/ch40/expected/ds6_analysis.txt"
DAY = 86400.0
MEV = 1.602176634e-13                       # J
WINDOWS = (2.0, 6.0, 12.0, 24.0)            # h, tried for the second circuit
CLAIM = 22                                  # days, the number the studio claims
_C: dict = {}


def ch(n: int, name: str):
    if (n, name) not in _C:
        _C[n, name] = load(n, name)
    return _C[n, name]


# ------------------------------------------------------------------- task 3
# [start: clock]
def clock() -> dict:
    """Seconds to days after the loss of the grid."""
    s = ch(37, "scen")
    pp, core = s.c22.ch22("pump"), s.c22.Core()
    w0 = float(pp["speed_rpm"]) * 2 * math.pi / 60
    shaft = (s.c22.water(core.Tin, "rho") * s.m22.G * core.Q0
             * float(pp["head_m"]) / float(pp["efficiency"]))
    tau = s.m22.flywheel_tau(float(pp["I_rotor_kgm2"]) + float(pp["I_flywheel_kgm2"]),
                             w0, shaft)
    return dict(tau=tau, trip=tau * (1 / 0.85 - 1),
                reversal=val(37, "lof.flywheel_10MW.reversal_s"),
                peak2=val(37, "lof.flywheel_10MW.second_peak_fuel_C"))


def pool() -> dict:
    """The pool of Chapter 36: heat needed, the published times, and the same
    calculation with one thing changed at a time."""
    d = ch(36, "l_e_dec")
    p = d.pool()
    M = p["V"] * p["rho"]
    C = M * p["cp"]
    E = C * (p["Tb"] - p["T0"])
    rack = d.rack_power()
    k = "grace.time_to_boiling_adiabatic"
    out = dict(M=M, C=C, E=E, rack=rack, UA=p["UA"], T0=p["T0"], V=p["V"], A=p["A"],
               one=val(36, k), eq=val(36, k + ".equilibrium_core"),
               full=val(36, k + ".equilibrium_core_and_rack"), row={})
    for name, kind, rk in (("one", "one", False), ("eq", "eq", False), ("full", "eq", True)):
        P = lambda t: float(d.core_ratio(t, kind)[0]) * 1e7 + (rack if rk else 0.0)  # noqa: B023,E731
        out["row"][name] = dict(P1h=P(3600.0), P1=P(DAY), P7=P(7 * DAY), P30=P(30 * DAY),
                                E1=d.energy_at(DAY, kind, rk), E7=d.energy_at(7 * DAY, kind, rk),
                                E30=d.energy_at(30 * DAY, kind, rk),
                                loss=d.with_loss(kind, rk))
    t = lambda x: d.time_for_energy(x, "eq", True) / DAY  # noqa: E731
    out["again"] = t(E)                      # must be the published key
    out["water-10%"] = t(0.9 * E)
    out["water 240"] = t(E * p["A"] * R("ch22.pool")["depth_m"] / p["V"])
    out["V prism"] = p["A"] * R("ch22.pool")["depth_m"]
    out["start"] = {x: t(C * (p["Tb"] - x)) for x in (25.0, 50.0)}
    out["constant"] = E / out["row"]["one"]["P1h"] / DAY
    out["at power"] = (p["Tb"] - p["T0"]) / val(37, "sink.pool_heating_rate_10MW_K_h")
    # decay heat READ FROM THE CURVE on the day of the highest temperature
    ua, _, day = out["row"]["full"]["loss"]
    out["P hottest"] = float(d.core_ratio(day, "eq")[0]) * 1e7 + rack
    out["P100"] = float(d.core_ratio(out["full"] * DAY, "eq")[0]) * 1e7 + rack
    # water that leaves if ALL the loss is evaporation: energy lost in 30 days =
    # energy made - energy still in the water (constant mass, as in the model)
    G, E_t = d._T, d.energy_curve("eq", True)
    kk, th = ua / C, np.zeros_like(G)
    for i in range(1, len(G)):
        h = G[i] - G[i - 1]
        s = (E_t[i] - E_t[i - 1]) / h / ua
        th[i] = s + (th[i - 1] - s) * math.exp(-kk * h)
    lost = float(np.interp(30 * DAY, G, E_t - C * th))
    out["evap_m"] = lost / p["hfg"] / p["rho_b"] / p["A"]
    return out


def cs134_heat() -> dict:
    """Heat of Cs-134, W, low and high case of Chapter 32: in the core (tenths
    with 1..10 cycles) and in the full rack (uniform ages 0..10 a). Held
    constant over the weeks of the pool; Eu-154 is not in it."""
    h = ch(32, "l_g5_cs134")
    net = h.c22.network()
    e = net.e_tot[net.names.index("Cs-134")] * MEV * h.L4        # W per atom
    n = int(h.c22.ch22("storage")["cycles_in_core"])
    elements = int(R("hrr_safety13.plates_total")) / int(R("hrr.plates_standard"))
    text = ch(36, "common").text_number
    stored = text(22, "l_storage_b.txt", "elements in the rack after it")
    x = h.L4 * text(22, "l_storage_b.txt", "storage time (Ch 14 WE 14-5)") * h.YEAR
    full, whole = h.history(), h.history
    out = {}
    try:
        for case, v in h.CASES.items():
            N4 = []
            for k in range(1, n + 1):
                h.history = lambda k=k: full[:2 * k - 1]
                N4.append(h.cs134_atoms(*v)[1])
            core = e * elements * sum(N4) / n
            rack = e * stored * N4[-1] * (1 - math.exp(-x)) / x
            out[case] = dict(core=core, rack=rack, all=core + rack)
    finally:
        h.history = whole
    return out


def earliest() -> dict:
    """The time to 100 C with everything we know that shortens it: the second
    decay heat data set of Chapter 36, and Cs-134 on top."""
    d, s = ch(36, "l_e_dec"), ch(36, "l_e_second")
    G, need = d._T, d.heat_needed(d.pool())
    c22 = d.load_ch22_common()
    n = int(c22.ch22("storage")["cycles_in_core"])
    t = np.maximum(G, 1e-3)
    ans = s.cumulative(sum(s.ans_ratio(t, c22.cycle_segments(k)) for k in range(1, n + 1)) / n)
    ans = ans + d.rack_power() * G
    book = d.energy_curve("eq", True)
    cs = cs134_heat()
    when = lambda E, P=0.0: float(np.interp(need, E + P * G, G)) / DAY  # noqa: E731
    return dict(cs=cs, book=when(book), second=when(ans),
                book_cs={k: when(book, v["all"]) for k, v in cs.items()},
                second_cs={k: when(ans, v["all"]) for k, v in cs.items()})
# [end: clock]


# ------------------------------------------------------------------- task 4
# [start: states]
def states() -> dict:
    """End states of the grid loss, then ONE change at a time."""
    c, d = ch(38, "common"), ch(38, "l_depend")
    v, p = d.results(), c.dhr_p()
    q1, q2 = val(38, "sd.fail_per_demand"), val(38, "dhr.fail_given_loop")
    f = float(c.IE["loop_per_a"])
    LH, UT = val(38, "end_state.LH_per_a"), val(38, "end_state.UT_per_a")
    lh = f * (1 - q1) * q2
    f37 = next(e for e in R("ch37.pie_catalogue") if e["id"] == "E1")["f"]
    diesel = p["EDG_FTS"] + p["EDG_FTR"]
    o = dict(q1=q1, q2=q2, f=f, ut=f * q1, lh=lh, ok=f * (1 - q1) * (1 - q2), LH=LH, UT=UT,
             share=lh / LH, q2_power=v["qA"], lh_power=f * (1 - q1) * v["qA"],
             LH_power=v["fA"], q2_lof=v["qB"], LH_lof=v["fB"],
             lh_f37=f37 * (1 - q1) * q2, LH_f37=LH - lh + f37 * (1 - q1) * q2,
             diesel=diesel, norec=p["NOREC"], makeup=p["MAKEUP"], cut=v["newcut"],
             two=f * diesel, two37=f37 * diesel, f37=f37)
    # the window for the make-up, changed alone: 12 h -> the pool time of Chapter 36
    m, H = c.m, c.HRA
    mins = 60.0 * 24 * val(36, "grace.time_to_boiling_adiabatic.equilibrium_core_and_rack")
    ps = dict(p)
    ps["MAKEUP"] = m.hep_time(mins, float(R("psa.recovery_and_hra").get("makeup_median_min", 60.0)),
                              H["hra_sigma"], H["hra_exec"])[0]
    o["makeup_long"] = ps["MAKEUP"]
    base = m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP)
    o["q2_long"] = m.exact_mcs(base, ps)

    # the part of q2 in which heat does not get FROM THE CORE to the pool:
    # supply lost, flap and manual path both shut (two rows of tbl-ch38-cuts)
    def closed(cuts):
        w = {x: math.prod(p[e] for e in x if e != "LOOPSTATE") for x in map(frozenset, cuts)}
        return sum(v for x, v in w.items() if {"NOREC", "FLAP", "OPER"} <= x) / sum(w.values())
    o["closed"] = closed(base)
    o["closed_power"] = closed(m.mocus(d.tree_second_circuit_needs_power(), "DHR_FAIL", c.HOUSE_LOOP))

    # the time allowed for the grid to return, changed for the SECOND CIRCUIT
    # only: its own event NOREC2 in place of NOREC
    t = dict(c.DHR_TREE)
    t["NOPOWER2"] = ("AND", ["LOOPSTATE", "NOREC2", "EDG"])
    t["SEC_FAIL"] = ("OR", ["NOPOWER2"] + c.DHR_TREE["SEC_FAIL"][1])
    cuts = m.mocus(t, "DHR_FAIL", c.HOUSE_LOOP)
    o["tau"] = float(H["offsite_tau_h"])
    o["window"] = {}
    for w in WINDOWS:
        nr = math.exp(-w / o["tau"])
        qw = m.exact_mcs(cuts, dict(p, NOREC2=nr))
        Lw = LH - lh + f * (1 - q1) * qw
        o["window"][w] = dict(norec=nr, cut=nr * diesel * p["MAKEUP"], q2=qw, q2x=qw / q2,
                              lh=f * (1 - q1) * qw, LH=Lw, LHx=Lw / LH)
    # the time given to people for the manual path, changed alone
    o["hand"] = {}
    for w in (float(H["hra_window_min"]), 30.0, 10.0):
        hep = m.hep_time(w, H["hra_median_min"], H["hra_sigma"], H["hra_exec"])[0]
        qh = m.exact_mcs(base, dict(p, OPER=hep))
        o["hand"][w] = dict(hep=hep, q2=qh, q2x=qh / q2)
    o["ut_over_lh"] = o["ut"] / lh
    o["ut_share"] = o["ut"] / UT
    return o
# [end: states]


# ------------------------------------------------------------------- task 5
# [start: routes]
def routes() -> dict:
    """RC1, class D, 300 m: the two ways out of the hall."""
    s = ch(39, "chain")
    A = val(39, "inventory.I-131.shutdown")
    fr = R("source_term.release_fraction")["RC1"]["halogen"]
    keep = R("source_term.pool_retention")["halogen"]
    share = R("source_term.history")["element_share"]
    o = dict(A=A, share=share, fr=fr, keep=keep, hall=A * share * fr / keep, br=R("ch35.intake")["breathing_m3_per_h"] / 3600,
             e=R("inhalation_public.effective")["I-131"])
    for path in ("vented", "isolated"):
        Q = val(39, f"release.RC1.{path}.I-131")
        chi, u, H = s.chi_q_at("D", 300.0, path)
        d = {k: val(39, f"dose.RC1.{path}.{k}.300m") for k in
             ("thyroid_inhalation", "effective_inhalation", "cloud_kerma")}
        o[path] = dict(Q=Q, out=Q / o["hall"], chi=chi, u=u, H=H, expo=Q * chi,
                       intake=Q * chi * o["br"], dose=Q * chi * o["br"] * o["e"],
                       noble=val(39, f"release.RC1.{path}.noble_total"), **d)
    v, i = o["vented"], o["isolated"]
    o["ratio"] = {k: i[k] / v[k] for k in ("Q", "chi", "dose", "thyroid_inhalation",
                                           "effective_inhalation", "cloud_kerma", "noble")}
    o["cat"] = {k: val(39, f"dose.RC2.vented.{k}.300m") / v[k] for k in
                ("thyroid_inhalation", "effective_inhalation", "cloud_kerma")}
    return o
# [end: routes]


def main():
    k, p, s, o = clock(), pool(), states(), routes()
    r = Report()
    r.line("DS-VI task 3: how long after the loss of the grid")
    r.kv("time constant of the pump", k["tau"], ".2f", "s")
    r.kv("flow at 85 %: rods called", k["trip"], ".2f", "s")
    r.kv("core flow passes zero", k["reversal"], ".0f", "s")
    r.kv("second fuel maximum", k["peak2"], ".1f", "C")
    r.kv("pool water", p["M"] / 1e3, ".1f", "t")
    r.kv("heat for one kelvin", p["C"] / 1e9, ".3f", "GJ/K")
    r.kv("heat from 38 C to 100 C", p["E"] / 1e9, ".1f", "GJ")
    r.line()
    r.table(["basis", "P 1 h kW", "P 1 d", "P 7 d", "P 30 d", "E 1 d GJ", "E 7 d", "E 30 d", "100 C at d"],
            [[n, x["P1h"] / 1e3, x["P1"] / 1e3, x["P7"] / 1e3, x["P30"] / 1e3, x["E1"] / 1e9,
              x["E7"] / 1e9, x["E30"] / 1e9, p[n]] for n, x in p["row"].items()],
            ["s"] + [".1f"] * 4 + [".2f"] * 3 + [".1f"])
    r.kv("constant power of the first hour", p["constant"], ".1f", "d")
    r.kv("full power, no shutdown", p["at power"], ".2f", "h")
    r.line()
    r.line("with the teaching loss of 0.8 kW/K: maximum and its day")
    for n, x in p["row"].items():
        r.kv(f"  {n}", f"{x['loss'][1]:.1f} C on day {x['loss'][2] / DAY:.1f}")
    r.line("full = equilibrium core and full rack; one thing changed:")
    r.kv("  nothing", p["again"], ".1f", "d")
    r.kv("  a tenth of the water missing", p["water-10%"], ".1f", "d")
    r.kv(f"  {p['V prism']:.0f} m3 instead of {p['V']:.0f}", p["water 240"], ".1f", "d")
    for T, x in p["start"].items():
        r.kv(f"  start at {T:.0f} C", x, ".1f", "d")
    r.kv("decay heat on the hottest day, from the curve", p["P hottest"] / 1e3, ".1f", "kW")
    r.kv("decay heat when 100 C is reached", p["P100"] / 1e3, ".1f", "kW")
    r.kv("water gone in 30 d if all loss is evaporation", p["evap_m"], ".2f", "m")
    x = earliest()
    r.line()
    r.line("what shortens the time (equilibrium core, full rack)")
    for q in ("low", "high"):
        y = x["cs"][q]
        r.kv(f"Cs-134 heat, {q}: core, rack, both", f"{y['core']:.0f}, {y['rack']:.0f}, {y['all']:.0f}", unit="W")
    r.table(["decay heat data", "as it is", "Cs-134 low", "Cs-134 high"],
            [["this book", x["book"], x["book_cs"]["low"], x["book_cs"]["high"]],
             ["second set", x["second"], x["second_cs"]["low"], x["second_cs"]["high"]]],
            ["s", ".2f", ".2f", ".2f"])
    r.kv("claimed: not earlier than", CLAIM, "d", "d")
    r.line()
    r.line("DS-VI task 4: how often the functions fail together")
    r.kv("q1, shutdown fails", s["q1"], ".3e")
    r.kv("q2, heat removal fails", s["q2"], ".3e")
    r.kv("UT, OK, LH of the grid loss", f"{s['ut']:.3e} {s['ok']:.6f} {s['lh']:.3e}", unit="/a")
    r.kv("all three initiators: UT, LH", f"{s['UT']:.3e} {s['LH']:.3e}", unit="/a")
    r.kv("share of the grid loss in LH", s["share"], ".3f")
    r.table(["one change", "q2", "LH grid /a", "LH all /a", "q2 x", "LH all x"],
            [["none", s["q2"], s["lh"], s["LH"], 1.0, 1.0],
             ["second circuit needs power", s["q2_power"], s["lh_power"], s["LH_power"],
              s["q2_power"] / s["q2"], s["LH_power"] / s["LH"]],
             ["frequency 1 for 0.2", s["q2"], s["lh_f37"], s["LH_f37"], 1.0, s["LH_f37"] / s["LH"]]],
            ["s", ".2e", ".2e", ".2e", ".1f", ".1f"])
    r.kv("diesel fails", s["diesel"], ".4f")
    r.kv("grid and diesel together", f"{s['two']:.2e} (with f = 1: {s['two37']:.2e})", unit="/a")
    r.kv("make-up fails, 12 h / pool time", f"{s['makeup']:.5f} / {s['makeup_long']:.5f}")
    r.kv("q2 with the long window alone", s["q2_long"], ".3e")
    r.kv("part of q2: supply lost, flap and path shut", f"{s['closed']:.3f}; with the new cut {s['closed_power']:.3f}")
    r.kv("UT over LH, grid loss", s["ut_over_lh"], ".0f")
    r.kv("share of the grid loss in UT", s["ut_share"], ".3f")
    r.line("second circuit on the same supply; its window for the grid changed alone")
    r.table(["window h", "not back", "new cut", "q2", "q2 x", "LH all /a", "LH all x"],
            [[w, x["norec"], x["cut"], x["q2"], x["q2x"], x["LH"], x["LHx"]] for w, x in s["window"].items()],
            [".0f", ".4f", ".2e", ".2e", ".2f", ".2e", ".2f"])
    r.line("time given to people for the manual path, changed alone")
    r.table(["min", "fails", "q2", "q2 x"], [[w, x["hep"], x["q2"], x["q2x"]] for w, x in s["hand"].items()],
            [".0f", ".4f", ".2e", ".1f"])
    r.line()
    r.line("DS-VI task 5: RC1, class D, 300 m, iodine-131 by hand")
    r.kv("in the hall air", o["hall"], ".3e", "Bq")
    r.table(["", "stack", "leak", "ratio"],
            [["released Bq", o["vented"]["Q"], o["isolated"]["Q"], o["ratio"]["Q"]],
             ["chi/Q s/m3", o["vented"]["chi"], o["isolated"]["chi"], o["ratio"]["chi"]],
             ["intake Bq", o["vented"]["intake"], o["isolated"]["intake"], o["ratio"]["dose"]],
             ["I-131 effective Sv", o["vented"]["dose"], o["isolated"]["dose"], o["ratio"]["dose"]]]
            + [[n, o["vented"][q], o["isolated"][q], o["ratio"][q]] for n, q in
               (("thyroid Gy", "thyroid_inhalation"), ("inhalation Sv", "effective_inhalation"),
                ("cloud kerma Gy", "cloud_kerma"), ("noble gas Bq", "noble"))],
            ["s", ".3e", ".3e", ".3g"])
    r.kv("RC2 over RC1, thyroid / cloud", f"{o['cat']['thyroid_inhalation']:.1f} / {o['cat']['cloud_kerma']:.1f}")
    r.save(OUT)


if __name__ == "__main__":
    main()
