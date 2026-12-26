"""DS-IV tasks 1, 2, 3, 4 and 7: need and routes, beam time and the beam day of
the cyclotron, the lutetium capsule on paper, and who gets the positions.

Every number is read by name from its owner:
  Ch 1   dispatch activity and the factor back to the end of bombardment
  Ch 25  rate, burn-out and decay constants of the Lu-176 target
  Ch 26  shielding S, array factor, capacity of the trap, demand per cycle
  Ch 28, 29  yields and energy windows of the cyclotron targets
  Ch 31  sharing of the graphite-row positions (programme l_g_alloc)
  Ch 18  the two cycle lengths (studio II, ds2_cycle.txt)
New arithmetic: minutes of beam with the yields of three sources, the clock
times of the beam day, Lu-177 per capsule by the two-step formula, the need
as capsules and as place-days, and the sharing re-run on the hot cycle.

Writes expected/ds4_prod.txt.
"""
from __future__ import annotations

import copy
import math

import numpy as np  # noqa: F401  (l_g_alloc needs it)

import common as c  # noqa: E402  (Chapter 31 common, imported before any load())
import l_d_doping as d  # noqa: E402
import l_g_alloc as g  # noqa: E402
from ds4_lib import R, Report, data, load, read_cols, read_kv, val  # noqa: E402

ISO = ("Lu-177", "I-131", "Cu-64")
# full key names, so that tools/check_handover.py resolves every one
K26 = {
    "Lu-177": dict(cap="capacity.Lu-177.per_cycle_GBq", one="capacity.Lu-177.per_capsule_GBq",
                   dem="demand.Lu_Ch_5_basis.GBq_per_cycle", sh="demand.Lu_Ch_5_basis.share_of_trap",
                   wdem="demand.Lu_Ch_25_week.GBq_per_cycle", wsh="demand.Lu_Ch_25_week.share_of_trap"),
    "I-131": dict(cap="capacity.I-131.per_cycle_GBq", one="capacity.I-131.per_capsule_GBq",
                  dem="demand.I-131_Ch_5_basis.GBq_per_cycle", sh="demand.I-131_Ch_5_basis.share_of_trap",
                  wdem="demand.I-131_Ch_25_week.GBq_per_cycle", wsh="demand.I-131_Ch_25_week.share_of_trap"),
    "Cu-64": dict(cap="capacity.Cu-64.per_cycle_GBq", one="capacity.Cu-64.per_capsule_GBq",
                  dem="demand.Cu-64_Ch_5_basis.GBq_per_cycle", sh="demand.Cu-64_Ch_5_basis.share_of_trap",
                  wdem="demand.Cu-64_Ch_25_week.GBq_per_cycle", wsh="demand.Cu-64_Ch_25_week.share_of_trap"),
}
K25_T = {"Lu-177": "lu_direct.Lu-177.phi_th_trap.basis.t_irr_d",
         "I-131": "i131_te.I-131.phi_th_trap.basis.t_irr_d",
         "Cu-64": "cu_ng.Cu-64.phi_th_trap.basis.t_irr_d"}
K31_SUM = "alloc.trap_share_used_by_isotopes.ch5_demand_basis"


def cyc_bases() -> dict:
    """The two cycle bases of the book, read from DS-II's printed table."""
    fpd = read_cols(18, "ds2_cycle", "full-power days per cycle")
    cpy = read_cols(18, "ds2_cycle", "cycles per year")
    out = read_kv(18, "ds2_cycle", "teaching outage between cycles")
    return dict(fpd40=fpd[0], fpd_hot=fpd[1], cpy40=cpy[0], cpy_hot=cpy[1], outage=out)


# [start: rebase]
def rebase(cb: dict) -> dict:
    """Per-cycle capacity and demand on the 40.14 d step and on the hot cycle.

    Batches per cycle are floor(cycle / (irradiation + turnaround)); the
    capsule activity does not depend on the cycle length. Demand per cycle is
    the annual delivered need divided by the cycles per year, so it scales
    with 1/cycles-per-year and the processing yield cancels.
    """
    tau = float(R("ch25.delivery")["turnaround_d"])
    rows = {}
    for iso in ISO:
        k = K26[iso]
        t = val(25, K25_T[iso])
        cap, one = val(26, k["cap"]), val(26, k["one"])
        n40 = math.floor(cb["fpd40"] / (t + tau))
        nh = math.floor(cb["fpd_hot"] / (t + tau))
        sites = cap / one / n40
        assert abs(sites - round(sites)) < 1e-6, (iso, sites)
        dem40 = val(26, k["dem"])
        demh = dem40 * cb["cpy40"] / cb["cpy_hot"]
        caph = cap * nh / n40
        shh = demh / caph
        rows[iso] = dict(
            t=t, tau=tau, n40=n40, nh=nh, sites=round(sites),
            cap40=cap, caph=caph, one=one, dem40=dem40, demh=demh,
            sh40=val(26, k["sh"]), shh=shh,
            year40=cap * cb["cpy40"], yearh=caph * cb["cpy_hot"],
            wdem=val(26, k["wdem"]), wsh=val(26, k["wsh"]),
            siteday=(t + tau) / (7.0 * round(sites)))   # weekly delivery
    return rows
# [end: rebase]


def cyclotron() -> dict:
    """Chapter 28 and Chapter 29 yields of the same reactions, by name."""
    out = {}
    out["F-18"] = dict(
        w28=(val(28, "yield.O18.F-18.18to3MeV.energy_in"), val(28, "yield.O18.F-18.18to3MeV.energy_out")),
        eob28=val(28, "yield.O18.F-18.18to3MeV.EOB_at_run"),
        eobf28=val(28, "yield.O18.F-18.after_foil.EOB_1h_50uA_per_target"),
        eob29=val(29, "liquid.F18.EOB_at_run"),
        i=val(28, "yield.O18.F-18.18to3MeV.beam_current"), h=val(28, "yield.O18.F-18.18to3MeV.run_hours"),
        pp28=val(28, "yield.O18.F-18.18to3MeV.per_proton"),
        ppf28=val(28, "yield.O18.F-18.after_foil.per_proton"),
        pp29=val(29, "liquid.F18.per_proton"),
        e29=val(29, "liquid.F18.energy_at_water"), ef28=val(28, "yield.O18.F-18.after_foil.energy_in"))
    out["Cu-64"] = dict(
        w28=(val(28, "yield.Ni64.Cu-64.12to9MeV.energy_in"), val(28, "yield.Ni64.Cu-64.12to9MeV.energy_out")),
        w29=(val(29, "window.Ni64.Cu64.E_in"), val(29, "window.Ni64.Cu64.E_out")),
        eob28=val(28, "yield.Ni64.Cu-64.12to9MeV.EOB_at_run"), eob29=val(29, "yield.Ni64.Cu64.EOB_at_run"),
        pp28=val(28, "yield.Ni64.Cu-64.12to9MeV.per_proton"), pp29=val(29, "yield.Ni64.Cu64.per_proton"),
        i=val(28, "yield.Ni64.Cu-64.12to9MeV.beam_current"), h=val(28, "yield.Ni64.Cu-64.12to9MeV.run_hours"))
    out["Ga-68"] = dict(
        w28=(val(28, "yield.Zn68.Ga-68.14to9MeV.energy_in"), val(28, "yield.Zn68.Ga-68.14to9MeV.energy_out")),
        w29=(val(29, "window.Zn68.Ga68.E_in"), val(29, "window.Zn68.Ga68.E_out")),
        eob28=val(28, "yield.Zn68.Ga-68.14to9MeV.EOB_at_run"), eob29=val(29, "yield.Zn68.Ga68.EOB_at_run"),
        pp28=val(28, "yield.Zn68.Ga-68.14to9MeV.per_proton"), pp29=val(29, "yield.Zn68.Ga68.per_proton"),
        i=val(28, "yield.Zn68.Ga-68.14to9MeV.beam_current"), h=val(28, "yield.Zn68.Ga-68.14to9MeV.run_hours"))
    out["Zr-89"] = dict(
        w28=(val(28, "yield.Y89.Zr-89.14to9MeV.energy_in"), val(28, "yield.Y89.Zr-89.14to9MeV.energy_out")),
        w29=(val(29, "window.Y89.Zr89.E_in"), val(29, "window.Y89.Zr89.E_out")),
        eob28=val(28, "yield.Y89.Zr-89.14to9MeV.EOB_at_run"), eob29=val(29, "yield.Y89.Zr89.EOB_at_run"),
        pp28=val(28, "yield.Y89.Zr-89.14to9MeV.per_proton"), pp29=val(29, "yield.Y89.Zr89.per_proton"),
        i=val(28, "yield.Y89.Zr-89.14to9MeV.beam_current"), h=val(28, "yield.Y89.Zr-89.14to9MeV.run_hours"))
    return out

E_T = float(R("ch25.schedule")["deliv_cu_h"])   # h, end of bombardment to delivery


# [start: need]
def need() -> dict:
    """Task 1: from the vials at the door back to the end of bombardment."""
    lam = math.log(2.0) / data.half_life("F-18", "min")
    dose = float(R("ch26.capacity")["cu64_dose_GBq"])
    doses = float(R("ch26.capacity")["cu64_doses_per_week"])
    eta = float(R("ch26.capacity")["cu_loss_processing"])
    lu_eta = float(R("ch26.capacity")["lu_loss_processing"])
    disp = read_kv(1, "we4_overfill", "total at dispatch")
    syn = R("fdg.synthesis_yield_ndc") * math.exp(lam * R("fdg.synthesis_min"))
    parts = (R("fdg.transfer_eff"), syn, R("fdg.qc_eff"))
    dt = float(sum(R(f"fdg.{k}") for k in ("transfer_min", "synthesis_min",
                                           "qc_min", "dispatch_min")))
    fall = math.exp(-lam * dt)
    phi = math.prod(parts) * fall
    t12 = data.half_life("Cu-64", "h")
    grow = 2.0 ** (E_T / t12)
    n_lu = read_kv(5, "we5_lcod", "therapy doses per year (teaching)")
    a_lu = float(R("receptor.therapy_activity_GBq"))
    ndc = n_lu * a_lu / lu_eta
    d_lu = float(val(26, K26["Lu-177"]["dem"]))
    return dict(lam=lam, disp=disp, parts=parts, dt=dt, fall=fall, phi=phi,
                eob=disp / phi, decay_only=disp / fall,
                eob1=read_kv(1, "we4_overfill", "required A_EOB for this batch"),
                atoms=disp / phi * 1e9 / (lam / 60.0),
                cu_dose=dose, cu_doses=doses, cu_eta=eta,
                cu_week=doses * dose / eta, cu_t12=t12, cu_grow=grow,
                cu_eob=doses * dose / eta * grow, lu_doses=n_lu, lu_eta=lu_eta,
                lu_dose=a_lu, lu_year=ndc, lu_cycle=d_lu,
                sa_cy=1.0 / (1.0 + val(29, "impurity.Cu63_per_Cu64_atoms")),
                sa_re=val(25, "cu_ng.Cu-64.phi_th_trap.eob.SA_over_SAfree"))
# [end: need]


def minutes(a: float, sat: float, t12_min: float) -> float:
    """Beam minutes for activity a (GBq) with saturation activity sat."""
    return -t12_min / math.log(2.0) * math.log(1.0 - a / sat)


def clock(m: float) -> str:
    """Minutes after midnight as hh:mm (nearest minute)."""
    k = int(round(m))
    return f"{k // 60:02d}:{k % 60:02d}"


# [start: beam]
def beam(nd: dict) -> dict:
    """Task 2: minutes of beam for the hospital batch and for Cu-64."""
    t12 = data.half_life("F-18", "min")
    i = val(28, "yield.O18.F-18.18to3MeV.beam_current")
    sat = {"Ch 29": val(29, "liquid.F18.saturation_per_uA") * i,
           "Ch 28 foil": val(28, "yield.O18.F-18.after_foil.saturation_per_uA") * i,
           "Ch 28 no foil": val(28, "yield.O18.F-18.18to3MeV.saturation_per_uA") * i}
    guide = float(R("cyclotron.f18_max_eob_GBq")) / 2.0      # one target, 1 h
    sat["guide"] = guide / (1.0 - 2.0 ** (-60.0 / t12))
    a = nd["eob1"]
    mins = {k: minutes(a, s, t12) for k, s in sat.items()}
    hour = {k: s * (1.0 - 2.0 ** (-60.0 / t12)) for k, s in sat.items()}
    per = val(29, "yield.Ni64.Cu64.saturation_per_uA")
    icu = val(28, "yield.Ni64.Cu-64.12to9MeV.beam_current")
    satcu = per * icu
    tcu = minutes(nd["cu_eob"], satcu, nd["cu_t12"] * 60.0)
    # one cause at a time: Chapter 28's own programme on Chapter 29's windows
    p28 = load(28, "p_yield")
    q = 6.241509e12 / 1e9
    y = lambda k, hi, lo, cur, h, t: (p28.y_per_proton(k, hi, lo) * cur * q  # noqa: E731
                                      * (1.0 - 2.0 ** (-h / t)))
    same = {"F-18": y("O18", val(29, "liquid.F18.energy_at_water"), 3.0, i, 1.0, t12 / 60.0),
            "Cu-64": y("Ni64", val(29, "window.Ni64.Cu64.E_in"),
                       val(29, "window.Ni64.Cu64.E_out"), icu, 2.0, nd["cu_t12"])}
    return dict(t12=t12, i=i, sat=sat, mins=mins, hour=hour, guide=guide,
                share=a / sat["Ch 29"], linear=a / sat["Ch 29"] * t12 / math.log(2.0),
                icu=icu, satcu=satcu, sharecu=nd["cu_eob"] / satcu, tcu=tcu,
                cu28=val(28, "yield.Ni64.Cu-64.12to9MeV.EOB_at_run"),
                cu29=val(29, "yield.Ni64.Cu64.EOB_at_run"), same=same,
                p_per_f18=1.0 / val(29, "liquid.F18.per_proton"))
# [end: beam]


# [start: day]
def day(bm: dict, nd: dict) -> dict:
    """Task 3: clock times of the exercise day, and the heat of each beam."""
    s, t12 = bm["sat"], bm["t12"]
    runs = []
    for name, a, end in (("campus 1", 9.0, 400.0), ("campus 2", 7.2, 580.0),
                         ("hospitals", nd["eob1"], 600.0)):
        t, tg = minutes(a, s["Ch 29"], t12), minutes(a, s["guide"], t12)
        runs.append(dict(name=name, a=a, end=end, t=t, start=end - t, tg=tg,
                         start_g=end - tg))
    more = read_kv(1, "we4_overfill", "  whole batch then", nth=0)
    tm = minutes(more, s["Ch 29"], t12)
    gap = runs[1]["start"] - runs[0]["end"]
    e_w = val(29, "liquid.F18.energy_at_water")
    ein, eout = val(29, "window.Ni64.Cu64.E_in"), val(29, "window.Ni64.Cu64.E_out")
    p_w = bm["i"] * e_w
    return dict(runs=runs, wait=runs[2]["start"] - runs[1]["end"],
                wait_g=runs[2]["start_g"] - runs[1]["end"], more=more, t_more=tm,
                start_more=600.0 - tm, overlap=runs[1]["end"] - (600.0 - tm),
                gap=gap, spare=gap - bm["tcu"], e_w=e_w, p_w=p_w,
                p_beam=bm["i"] * 18.0, p_foil=bm["i"] * (18.0 - e_w),
                heat_kJ=p_w * runs[2]["t"] * 60.0 / 1e3, ein=ein, eout=eout,
                p_ni=bm["icu"] * (ein - eout), p_cu=bm["icu"] * ein,
                onset=val(29, "thermal.Zn.boiling_onset_current"),
                p_zn=val(29, "thermal.Zn.beam_power"),
                p_zn_all=val(29, "thermal.Zn.beam_power_total"),
                t_zn=val(29, "thermal.Zn.surface_temperature"))
# [end: day]


# [start: lutetium]
def lutetium(cb: dict, reb: dict, nd: dict) -> dict:
    """Task 4: one capsule by the two-step formula of Chapter 25, then the
    same need counted as activity and as place-days."""
    d25 = load(25, "common").lu_direct("trap")
    m25 = load(25, "model")
    s, a4 = val(26, "target.Lu.S"), val(26, "target.Lu.array4")
    n0 = m25.atoms_in(d25["mass_mg"] * 1e-3, "Lu-176", d25["theta176"], "Lu")
    lam, t = d25["lam177"], d25["t_irr"]

    def act(fac: float, t: float = t, burn: float = 1.0) -> tuple[float, float]:
        r, b = d25["r176"] * fac, d25["burn"] * fac * burn
        n = n0 * r / (lam + b - r) * (math.exp(-r * t) - math.exp(-(lam + b) * t))
        eoi = lam * n / 1e9
        return eoi, eoi * math.exp(-lam * 60.0 * 3600.0)
    thin, real = act(1.0), act(s * a4)
    tau = float(R("ch25.delivery")["turnaround_d"])
    sites = reb["Lu-177"]["sites"]

    def per_day(fac: float, days: float) -> float:
        """Delivered GBq for each position-day: irradiation plus turnaround."""
        return act(fac, days * 86400.0)[1] / (days + tau)
    grid = [0.5 + 0.01 * k for k in range(951)]
    best = max(grid, key=lambda d: per_day(s * a4, d))
    short = act(s * a4, 3.0 * 86400.0)[1]
    # the shortcut "thin x S a4": what the smaller use of the target gives alone
    dep = lambda f, sg: (act(f, t, 0.0)[1] / f) / (act(1.0, t, 0.0)[1])  # noqa: E731
    lam_m = d25["lam177m"]
    iso = lambda f: ((1.0 - math.exp(-d25["r176"] * f * t))  # noqa: E731
                     * n0 * d25["bm"] * lam_m / (act(f)[0] * 1e9))
    x = reb["Lu-177"]
    week = nd["lu_year"] / (365.25 / 7.0)
    lost = math.exp(-lam * cb["fpd_hot"] * 86400.0)
    th23 = float(R("ch11.targets")["Lu"]["enrichment_Lu176"])
    year = 365.25 / 7.0
    all_weeks = year * 7.0 / (cb["fpd_hot"] * cb["cpy_hot"])
    return dict(n0=n0, r=d25["r176"], burn=d25["burn"], lam=lam, t=t, s=s, a4=a4,
                short=short, short_weeks=short / week, short_day=(3.0 + tau) / (7.0 * sites),
                best_d=best, best_gain=per_day(s * a4, best) / per_day(s * a4, 7.0) - 1.0,
                thin_gain=per_day(1.0, 3.0) / per_day(1.0, 7.0) - 1.0,
                short_gain=per_day(s * a4, 3.0) / per_day(s * a4, 7.0) - 1.0,
                cut_low=thin[1] * s * a4 / real[1], cut_dep=dep(s * a4, 0),
                burn_lo=act(s * a4, t, 0.5)[0] / real[0] - 1.0,
                burn_hi=act(s * a4, t, 1.5)[0] / real[0] - 1.0,
                iso_ratio=iso(s * a4) / iso(1.0), all_weeks=all_weeks,
                cycle_weeks=year / cb["cpy_hot"],
                fac=s * a4, r_eff=d25["r176"] * s * a4, b_eff=d25["burn"] * s * a4,
                thin=thin, real=real, simple=thin[1] * s * a4,
                one=val(26, K26["Lu-177"]["one"]), deliv=math.exp(-lam * 216000.0),
                used_thin=1.0 - math.exp(-d25["r176"] * t),
                used=1.0 - math.exp(-d25["r176"] * s * a4 * t),
                caps_cycle=x["demh"] / x["one"], week=week, caps_week=week / x["one"],
                left=lost, share=x["shh"], siteday=x["siteday"], n=x["nh"],
                cap=x["caph"], dem=x["demh"], ratio=x["siteday"] / x["shh"], th23=th23,
                tmax=val(25, "opt.Lu-177.phi_th_trap.eob.t_max_d"),
                tstar=val(25, "opt.Lu-177.phi_th_trap.rate.T_star_d"))
# [end: lutetium]


def alloc_rebase(cb: dict) -> dict:
    """Re-run Chapter 31's allocation on the hot cycle and on the flux spread."""
    a0 = copy.deepcopy(c.reg("allocation"))
    s = d.silicon()
    pos = c.position("graphite_row")
    res = {}
    for name, fpd, cpy in (("step", cb["fpd40"], cb["cpy40"]), ("hot", cb["fpd_hot"], cb["cpy_hot"]),
                           ("hot_w", cb["fpd_hot"], cb["cpy_hot"])):
        a = copy.deepcopy(a0)
        a["cycle_fpd"], a["cycles_per_year"] = fpd, cpy
        if name == "hot_w":     # value of a tube counted by its days of beam
            a["value_beam_per_position_cycle"] *= cb["fpd_hot"] / cb["fpd40"]
        y, v, cap, p_av, dem_n, dem_a = g.build(a, s, pos)
        best = None
        rows = []
        for nb in (0, 1, 2):
            r = g.solve_lp(v, cap, p_av, fixed_beam=nb)
            rows.append((nb, r.x[0], r.x[1], -r.fun))
            if best is None or -r.fun > best[3]:
                best = (nb, r.x[0], r.x[1], -r.fun)
        lp = g.solve_lp(v, cap, p_av)
        res[name] = dict(fpd=fpd, cpy=cpy, kg=y["kg"], batches=y["batches"], need_ntd=cap["NTD"],
                         need_naa=cap["NAA"], p_av=p_av, free=p_av - cap["NTD"] - cap["NAA"],
                         lp_beam=lp.x[2], lam=-lp.ineqlin.marginals[0], best=best, rows=rows)
    # the spread of reflector fluxes (Chapter 26 keys; the ratio of the two phi2 values)
    r4 = val(26, "position.reflector_pitch_4.phi2") / val(26, "position.graphite_row.phi2")
    r5 = val(26, "position.reflector_pitch_5.phi2") / val(26, "position.graphite_row.phi2")
    a = copy.deepcopy(a0)
    a["cycle_fpd"], a["cycles_per_year"] = cb["fpd_hot"], cb["cpy_hot"]
    spread = {}
    for nm, ratio in (("pitch 4", r4), ("graphite row", 1.0), ("pitch 5", r5)):
        p2 = dict(pos)
        p2["phi_th"] = pos["phi_th"] * ratio
        y, v, cap, p_av, dem_n, dem_a = g.build(a, s, p2)
        spread[nm] = dict(ratio=ratio, kg=y["kg"], need_ntd=cap["NTD"], need_naa=cap["NAA"],
                          fits=(cap["NTD"] + cap["NAA"]) <= p_av, p_av=p_av)
    res["spread"] = spread
    res["max_over_min"] = (val(26, "position.reflector_pitch_4.phi2")
                           / val(26, "position.reflector_pitch_5.phi2"))
    return res



def by_hand(al: dict, name: str, tube: float) -> dict:
    """Task 7: the same sharing with pencil arithmetic (analysis first, then
    silicon with what is left): need of each user, and value for 0, 1, 2 tubes."""
    a0 = c.reg("allocation")
    x = al[name]
    naa = float(a0["naa_demand_batches_per_year"]) / x["cpy"]
    nb = x["batches"]
    p_naa = naa / nb
    p_si = x["need_ntd"]
    out = []
    for n in (0, 1, 2):
        si = min(p_si, x["p_av"] - n - p_naa)
        out.append(si * x["kg"] + 40.0 * naa + tube * n)
    return dict(naa=naa, p_naa=p_naa, p_si=p_si, v=out)


def solve() -> dict:
    cb = cyc_bases()
    reb = rebase(cb)
    nd = need()
    bm = beam(nd)
    al = alloc_rebase(cb)
    tube = float(c.reg("allocation")["value_beam_per_position_cycle"])
    tubeh = tube * cb["fpd_hot"] / cb["fpd40"]      # value by days of beam
    hand_v = dict(step=by_hand(al, "step", tube), hot=by_hand(al, "hot", tube),
                  hot_w=by_hand(al, "hot_w", tubeh))
    return dict(cb=cb, reb=reb, nd=nd, bm=bm, day=day(bm, nd), lu=lutetium(cb, reb, nd),
                cy=cyclotron(), ssum=val(31, K31_SUM),
                sum26=sum(reb[i]["sh40"] for i in ISO),
                sumh=sum(reb[i]["shh"] for i in ISO),
                sumday=sum(reb[i]["siteday"] for i in ISO), al=al, hv=hand_v,
                tube=tube, tubeh=tubeh)


def main():
    s = solve()
    r = Report()
    cb, nd, bm, dy, lu, al = (s[k] for k in ("cb", "nd", "bm", "day", "lu", "al"))
    r.line("DS-IV tasks 1, 2, 3, 4, 7")
    r.line()
    r.line("Task 1: need at the end of bombardment, and routes")
    r.kv("F-18 at dispatch 11:30, GBq", nd["disp"], ".2f")
    r.kv("factor of the decay in 90 min", nd["fall"], ".4f")
    r.kv("factor of the whole chain", nd["phi"], ".4f")
    r.kv("F-18 at end of bombardment, GBq", nd["eob"], ".2f")
    r.kv("  decay alone would give, GBq", nd["decay_only"], ".2f")
    r.kv("  atoms", nd["atoms"], ".3e")
    r.kv("Cu-64 per week at delivery, GBq", nd["cu_week"], ".3f")
    r.kv("Cu-64 at end of bombardment, 6 h before, GBq", nd["cu_eob"], ".3f")
    r.kv("Lu-177 per year at delivery, GBq", nd["lu_year"], ".1f")
    r.kv("Lu-177 per week at delivery, GBq", lu["week"], ".2f")
    r.kv("Cu-64 SA over carrier free, cyclotron", nd["sa_cy"], ".5f")
    r.kv("Cu-64 SA over carrier free, reactor", nd["sa_re"], ".4e")
    r.kv("  ratio", nd["sa_cy"] / nd["sa_re"], ".0f")
    r.line()
    r.line("Task 2: beam time for the hospital batch, 50 uA")
    for k in bm["sat"]:
        r.kv(f"{k}: A_sat, GBq", bm["sat"][k], ".2f")
        r.kv("  after 1 h, GBq", bm["hour"][k], ".2f")
        r.kv(f"  minutes for {nd['eob1']} GBq", bm["mins"][k], ".2f")
    r.kv("A/A_sat (Ch 29)", bm["share"], ".5f")
    r.kv("linear estimate, min", bm["linear"], ".2f")
    r.kv("Ch 28 programme on the Ch 29 window: F-18", bm["same"]["F-18"], ".3f")
    r.kv("Ch 28 programme on the Ch 29 window: Cu-64", bm["same"]["Cu-64"], ".4f")
    r.kv("Cu-64 run of 2 h: Ch 28, Ch 29, GBq", bm["cu28"], ".4f")
    r.kv("  Ch 29", bm["cu29"], ".4f")
    r.kv("Cu-64 A_sat at 20 uA, GBq", bm["satcu"], ".2f")
    r.kv("Cu-64 A/A_sat", bm["sharecu"], ".5f")
    r.kv("Cu-64 minutes at 20 uA", bm["tcu"], ".1f")
    r.line()
    r.line("Task 3: the beam day")
    for x in dy["runs"]:
        r.line(f"{x['name']}: {x['a']} GBq, {x['t']:.2f} min, "
               f"{clock(x['start'])} to {clock(x['end'])}; guide yield "
               f"{x['tg']:.2f} min")
    r.kv("wait between campus 2 and hospitals, min", dy["wait"], ".2f")
    r.kv("  with the guide yield, min", dy["wait_g"], ".2f")
    r.kv("hospital C with 6 patients, batch, GBq", dy["more"], ".1f")
    r.kv("  beam, min", dy["t_more"], ".2f")
    r.kv("  overlap with campus 2, min", dy["overlap"], ".2f")
    r.kv("gap between campus 1 and campus 2, min", dy["gap"], ".1f")
    r.kv("  left after the Cu-64 run, min", dy["spare"], ".1f")
    r.kv("beam power in the water, W", dy["p_w"], ".1f")
    r.kv("beam power in the foils, W", dy["p_foil"], ".1f")
    r.kv("heat of the hospital run, kJ", dy["heat_kJ"], ".0f")
    r.kv("Ni layer, W", dy["p_ni"], ".1f")
    r.kv("Cu-64 beam, W", dy["p_cu"], ".1f")
    r.line()
    r.line("Task 4: one lutetium capsule in the flux trap (on paper)")
    r.kv("Lu-176 atoms", lu["n0"], ".4e")
    r.kv("rate, thin, 1/s", lu["r"], ".4e")
    r.kv("S x a4", lu["fac"], ".4f")
    r.kv("rate, real, 1/s", lu["r_eff"], ".4e")
    r.kv("burn-out, real, 1/s", lu["b_eff"], ".4e")
    r.kv("decay constant, 1/s", lu["lam"], ".5e")
    for nm, x in (("thin", lu["thin"]), ("real", lu["real"])):
        r.kv(f"{nm}: end of irradiation, GBq", x[0], ".1f")
        r.kv(f"{nm}: delivery, GBq", x[1], ".1f")
    r.kv("Ch 26 value at delivery, GBq", lu["one"], ".1f")
    r.kv("thin value times S a4, GBq", lu["simple"], ".1f")
    r.kv("Lu-176 used, thin", lu["used_thin"], ".4f")
    r.kv("Lu-176 used, real", lu["used"], ".4f")
    r.kv("need per hot cycle, GBq", lu["dem"], ".1f")
    r.kv("capsules per hot cycle", lu["caps_cycle"], ".4f")
    r.kv("capsules of need per week", lu["caps_week"], ".4f")
    r.kv("left after one hot cycle", lu["left"], ".4f")
    r.kv("batches per hot cycle", lu["n"], "d")
    r.kv("capacity of 12 places, GBq per hot cycle", lu["cap"], ".0f")
    r.kv("share by activity, percent", 100 * lu["share"], ".4f")
    r.kv("share by place-days, percent", 100 * lu["siteday"], ".3f")
    r.kv("ratio of the two shares", lu["ratio"], ".2f")
    for iso in ISO:
        x = s["reb"][iso]
        r.line(f"{iso}: batches step/hot {x['n40']}/{x['nh']}")
        r.kv("  share by activity, step, percent", 100 * x["sh40"], ".4f")
        r.kv("  share by activity, hot, percent", 100 * x["shh"], ".4f")
        r.kv("  share by place-days, percent", 100 * x["siteday"], ".3f")
    r.kv("sum of shares, step, percent", 100 * s["sum26"], ".4f")
    r.kv("  Ch 31 key, percent", 100 * s["ssum"], ".4f")
    r.kv("sum of shares, hot, percent", 100 * s["sumh"], ".4f")
    r.kv("sum of place-days, percent", 100 * s["sumday"], ".3f")
    r.kv("  over the hot sum", s["sumday"] / s["sumh"], ".2f")
    r.line()
    r.line("Task 4: the irradiation time, and what the shares are shares of")
    r.kv("real capsule, 3 d, delivery, GBq", lu["short"], ".1f")
    r.kv("  weeks of need", lu["short_weeks"], ".1f")
    r.kv("  share by place-days, percent", 100 * lu["short_day"], ".2f")
    r.kv("activity per place-day, 3 d over 7 d: thin, percent", 100 * lu["thin_gain"], "+.1f")
    r.kv("  real capsule, percent", 100 * lu["short_gain"], "+.1f")
    r.kv("  best time of the real capsule, d", lu["best_d"], ".2f")
    r.kv("  its gain over 7 d, percent", 100 * lu["best_gain"], "+.1f")
    r.kv("weeks in one hot cycle with its stop", lu["cycle_weeks"], ".2f")
    r.kv("calendar weeks over running weeks", lu["all_weeks"], ".4f")
    r.kv("  Lu-177 share, all weeks, percent", 100 * lu["siteday"] * lu["all_weeks"], ".1f")
    r.kv("  three isotopes, all weeks, percent", 100 * s["sumday"] * lu["all_weeks"], ".1f")
    r.kv("real over (thin x S a4)", 1.0 / lu["cut_low"], ".3f")
    r.kv("  smaller use of the target alone", lu["cut_dep"], ".3f")
    r.kv("burn-out cross section -50 %, percent", 100 * lu["burn_lo"], "+.2f")
    r.kv("  +50 %, percent", 100 * lu["burn_hi"], "+.2f")
    r.kv("isomer ratio at end, real over thin", lu["iso_ratio"], ".4f")
    r.line()
    r.line("Task 7: seven graphite-row positions")
    for nm in ("step", "hot", "hot_w"):
        x, h = al[nm], s["hv"][nm]
        r.line(f"{nm}: cycle {x['fpd']:.2f} d, {x['cpy']:.3f} per year, tube "
               f"value {s['tubeh'] if nm == 'hot_w' else s['tube']:.0f}")
        r.kv("  silicon per position-cycle, kg", x["kg"], ".1f")
        r.kv("  analysis batches per position-cycle", x["batches"], ".1f")
        r.kv("  positions for silicon", x["need_ntd"], ".4f")
        r.kv("  positions for analysis", x["need_naa"], ".4f")
        r.kv("  left over", x["free"], ".4f")
        tv = s["tubeh"] if nm == "hot_w" else s["tube"]
        r.kv("  silicon, value per position-day", x["kg"] / x["fpd"], ".2f")
        r.kv("  tube, value per position-day", tv / x["fpd"], ".2f")
        r.line("  value 0/1/2 tubes, programme " + "/".join(
            f"{v[3]:.1f}" for v in x["rows"]))
        r.line("  value 0/1/2 tubes, by hand   " + "/".join(
            f"{v:.1f}" for v in h["v"]))
    for nm, x in al["spread"].items():
        r.kv(f"{nm}: phi2 over graphite row", x["ratio"], ".4f")
        r.kv("  positions for silicon, hot", x["need_ntd"], ".3f")
    r.kv("largest over smallest phi2", al["max_over_min"], ".3f")
    r.save("companion/ch31/expected/ds4_prod.txt")


if __name__ == "__main__":
    main()
