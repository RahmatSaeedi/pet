"""DS-IV tasks 4 (heat), 5 and 6: heat of the capsules, the fission route as
counting only, and what else is in the vial and how it is measured.

Every number is read by name from its owner: Ch 23 (heating of the targets),
Ch 25 (activities, isomer ratio, T*), Ch 26 (self-shielding), Ch 27 (six-day
curie, world scale), Ch 29 (N-13 beside F-18, purity of Cu-64), Ch 30
(uncertainty budgets, detection limits, the vial in two instruments).
New arithmetic: the own-reaction heat of the lutetium oxide rescaled to the
Chapter 26 capsule, the trap filled with natural molybdenum as a share of the
weekly demand, N-13 over F-18 for the short hospital run, and two impurity
ratios carried to the moment of use.

Scope: counting and accounting only; no target, no processing, no safeguards.

Writes expected/ds4_basis.txt.
"""
from __future__ import annotations

import math

import common as c  # noqa: E402,F401
from ds4_lib import R, Report, data, load, pct_of, read_cols, read_kv, val  # noqa: E402
import ds4_prod as P  # noqa: E402


KT = {"Lu-177": dict(tstar="opt.Lu-177.phi_th_trap.rate.T_star_d",
                     S="target.Lu.S", G="target.Lu.G_th",
                     F="target.Lu.F_inc", a4="target.Lu.array4"),
      "I-131": dict(tstar="opt.I-131.phi_th_trap.rate.T_star_d",
                    S="target.Te.S", G="target.Te.G_th",
                    F="target.Te.F_inc", a4="target.Te.array4"),
      "Cu-64": dict(tstar="opt.Cu-64.phi_th_trap.rate.T_star_d",
                    S="target.Cu.S", G="target.Cu.G_th",
                    F="target.Cu.F_inc", a4="target.Cu.array4")}
KTI = {"Lu-177": "lu_direct.Lu-177.phi_th_trap.basis.t_irr_d",
       "I-131": "i131_te.I-131.phi_th_trap.basis.t_irr_d",
       "Cu-64": "cu_ng.Cu-64.phi_th_trap.basis.t_irr_d"}


# [start: capsule]
def capsules() -> dict:
    """Self-shielding and throughput of the three Chapter 26 capsules."""
    opt = load(25, "l_g_opt")
    sp = dict(opt.species())
    tau = float(R("ch25.delivery")["turnaround_d"])
    out = {}
    for iso in ("Lu-177", "I-131", "Cu-64"):
        k = KT[iso]
        act = opt.make_activity(*sp[iso])
        tref = val(25, KTI[iso])
        tstar = val(25, k["tstar"])
        a_ref, a_star = act(tref * 86400.0), act(tstar * 86400.0)
        per_day_ref = a_ref / (tref + tau)
        per_day_star = a_star / (tstar + tau)
        out[iso] = dict(
            S=val(26, k["S"]), G=val(26, k["G"]),
            F=val(26, k["F"]), a4=val(26, k["a4"]),
            tref=tref, tstar=tstar, tau=tau,
            gain=per_day_star / per_day_ref - 1.0,
            a_ratio=a_star / a_ref)
    return out
# [end: capsule]


# [start: heat]
def heating() -> dict:
    """W per gram of the two oxides; the Lu capsule rescaled to this studio.
    Only the own-reaction term follows the captures: atoms (enrichment) times
    rate per atom. The rate behind the Chapter 23 value already holds the trap
    centre over the trap mean AND the self-shielding of that capsule, so ours
    is taken to the same place and S is not applied a second time."""
    te = read_cols(23, "l_source_q", "TeO2")
    lu = read_cols(23, "l_source_q", "Lu2O3")
    th23 = float(R("ch11.targets")["Lu"]["enrichment_Lu176"])
    th26 = val(25, "lu_direct.Lu-177.phi_th_trap.basis.theta_Lu176")
    own23 = load(23, "l_neutron").local()
    up, r23, ss23 = own23["up"], float(own23["Lu"]["R"]), float(own23["Lu"]["ss"])
    lu4 = P.solve()["lu"]
    r_here = lu4["r_eff"] * up
    scale = th26 / th23 * r_here / r23
    new = lu[0] + lu[1] + lu[2] * scale
    aw = 0.60 * 175.94 + 0.40 * 174.94       # element of the enriched target
    mox = 10.0 * (2 * aw + 3 * 15.999) / (2 * aw)          # mg of Lu2O3
    return dict(te=te, lu=lu, th23=th23, th26=th26, scale=scale, up=up,
                r23=r23, ss23=ss23, r_here=r_here,
                own=lu[2] * scale, new=new, drop=pct_of(new, lu[3]), mox=mox,
                p_old=lu[3] * mox / 1e3, p_new=new * mox / 1e3)
# [end: heat]


def fission() -> dict:
    d = {}
    d["rate"] = val(27, "fission.rate_per_MW")
    d["rate_ch6"] = read_kv(6, "lesson_fission", "fission rate at 10 MW") / 10.0
    d["eob_per_MW"] = val(27, "mo99.activity.eob.per_MW.5d")
    d["f12"] = val(27, "sixday.factor.eob_to_6day.delay_12h")
    d["p_world"] = val(27, "world.fission_power_lower_bound")
    d["u_week"] = val(27, "world.u235_fissioned_per_week")
    d["dem"] = val(27, "demand.weekly.end_2022")
    d["cap"] = val(27, "capacity.weekly_nameplate_sum")
    d["sa_ng"] = val(27, "ng.specific_activity.5d_natural")
    d["y_u"], d["y_pu"] = {}, {}
    for nm in ("mo99", "i131", "cs137", "sr90"):
        d["y_u"][nm] = val(27, f"yield.u235.thermal.{nm}.cumulative") if nm in ("mo99", "i131", "cs137", "sr90") else 0
    d["y_pu"] = {"mo99": val(27, "yield.pu239.thermal.mo99.cumulative"),
                 "i131": val(27, "yield.pu239.thermal.i131.cumulative"),
                 "cs137": val(27, "yield.pu239.thermal.cs137.cumulative"),
                 "sr90": val(27, "yield.pu239.thermal.sr90.cumulative")}
    d["y_u"] = {"mo99": val(27, "yield.u235.thermal.mo99.cumulative"),
                "i131": val(27, "yield.u235.thermal.i131.cumulative"),
                "cs137": val(27, "yield.u235.thermal.cs137.cumulative"),
                "sr90": val(27, "yield.u235.thermal.sr90.cumulative")}
    d["hrr_power"] = float(R("hrr.power"))
    d["u_core_week"] = read_cols(18, "ds2_cycle", "U-235 destroyed per year, g")[1] / (365.25 / 7.0)
    # the (n,g) capsule in the trap, as a share of the world weekly demand
    cb = P.cyc_bases()
    a_eob_ci = val(25, "mo_ng.Mo-99.phi_th_trap.eob.A_GBq") / 37.0
    six = a_eob_ci * d["f12"]
    tmo = val(25, "mo_ng.Mo-99.phi_th_trap.basis.t_irr_d")
    tau = float(R("ch25.delivery")["turnaround_d"])
    sites = 12
    d["six_per_capsule"] = six
    d["a_eob_ci"] = a_eob_ci
    for nm, fpd, cpy in (("step", cb["fpd40"], cb["cpy40"]), ("hot", cb["fpd_hot"], cb["cpy_hot"])):
        n = math.floor(fpd / (tmo + tau))
        per_cycle = n * sites * six
        d[f"cap_{nm}"] = dict(n=n, per_cycle=per_cycle, per_week=per_cycle * cpy / (365.25 / 7.0))
        d[f"cap_{nm}"]["share"] = d[f"cap_{nm}"]["per_week"] / d["dem"]
    d["f0"] = val(27, "sixday.factor.eob_to_6day.delay_0h")
    d["g_5d_0h"] = 1.0 / (d["f0"] * d["sa_ng"])
    d["g_5d_12h"] = 1.0 / (d["f12"] * d["sa_ng"])
    d["g_7d_12h"] = 5.0 / six
    t_mo = data.half_life("Mo-99", "d")
    d["p_7d"] = d["p_world"] * (1 - 2 ** (-5.0 / t_mo)) / (1 - 2 ** (-7.0 / t_mo))
    d["kg_world"] = d["dem"] * d["g_7d_12h"] / 1e3       # natural Mo per week, kg
    return d


def grow(ratio: float, t: float, t_prod: float, t_imp: float) -> float:
    """Activity ratio impurity/product after a time t (same unit)."""
    return ratio * 2.0 ** (t / t_prod - t / t_imp)


# [start: instruments]
def two_instruments() -> dict:
    """The Lu-177 vial of Chapter 30 in both instruments, before and after the
    correction for the height of the vial in the well (GBq, k = 1)."""
    kv = lambda key, nth=0: read_kv(30, "puzzle", key, nth=nth)  # noqa: E731
    dc0, hp = kv("dose calibrator reading R") / 1e9, kv("germanium, vial = aliquot x 4000") / 1e9
    u0 = dc0 * kv("  u_c (budget copied from F-18)") / 100
    uh = hp * kv("  u_c with dilution 0.2 %") / 100
    dc1, geo = kv("A_dc = R C_geo") / 1e9, kv("C_geo = K_tall / K_short")
    u1 = dc1 * read_kv(30, "puzzle", "  u_c .") / 100
    z = lambda a, ua: (a - hp) / math.hypot(ua, uh)  # noqa: E731
    return dict(dc0=dc0, udc0=u0, dc1=dc1, udc1=u1, hp=hp, uhp=uh, geo=geo,
                gap0=pct_of(dc0, hp), gap1=pct_of(dc1, hp), zz0=z(dc0, u0), zz1=z(dc1, u1),
                z30=(kv("normalised difference z (standard u)"), kv("normalised difference z .")))
# [end: instruments]


# [start: vial]
def vial() -> dict:
    """Task 6: what else is in the vial, and what the instruments can see."""
    s = P.solve()
    t_f, t_n = data.half_life("F-18", "min"), data.half_life("N-13", "min")
    n1h = read_kv(29, "l_liquid", "N13 EOB GBq")
    run = s["bm"]["mins"]["Ch 29"]
    n_run = n1h * (1 - 2 ** (-run / t_n)) / (1 - 2 ** (-60.0 / t_n))
    r0 = n_run / s["nd"]["eob1"]
    t_lu, t_m = data.half_life("Lu-177", "d"), data.half_life("Lu-177m", "d")
    m0 = val(25, "lu_direct.Lu-177.phi_th_trap.eob.ratio_177m_177")
    m60 = val(25, "lu_direct.Lu-177.phi_th_trap.delivery.ratio_177m_177")
    lim = val(30, "limit.Lu-177m.ratio_to_product")
    u_dc, u_hp = val(30, "assay.dc.u_c_rel"), val(30, "assay.hpge.u_c_rel")
    return dict(
        t_f=t_f, t_n=t_n, n1h=n1h, r1h=n1h / val(29, "liquid.F18.EOB_at_run"),
        n_run=n_run, r0=r0, r90=grow(r0, 90.0, t_f, t_n), t_lu=t_lu, t_m=t_m,
        m0=m0, m60=m60, hand60=grow(m0, 2.5, t_lu, t_m),
        m21=grow(m0, 21.0, t_lu, t_m), m30=val(30, "impurity.Lu-177m.ratio.t0d"),
        double=1.0 / (1.0 / t_lu - 1.0 / t_m), lim=lim, over=m60 / lim,
        over0=m0 / lim, cu=val(29, "purity.Cu64.all"),
        cu_el=val(29, "purity.Cu64.element"),
        cu63=val(29, "impurity.Cu63_per_Cu64_atoms"),
        U_dc=val(30, "assay.dc.U_rel"), U_hp=val(30, "assay.hpge.U_rel"),
        u_dc=u_dc, u_hp=u_hp,
        sys_dc=(val(30, "assay.dc.systematic_rel") / u_dc) ** 2,
        U_vial=val(30, "assay.dc.U_rel") * s["nd"]["disp"],
        **two_instruments(),
        guide=pct_of(s["bm"]["guide"], s["bm"]["hour"]["Ch 29"]))
# [end: vial]


def main():
    cp, ht, fi, v = capsules(), heating(), fission(), vial()
    r = Report()
    r.line("DS-IV tasks 4 (heat), 5 and 6")
    r.line()
    r.line("Task 4: heat of the capsules, and the best irradiation time")
    r.kv("TeO2, W/g (Ch 23)", ht["te"][3], ".3f")
    r.kv("Lu2O3: photon, W/g", ht["lu"][0], ".3f")
    r.kv("Lu2O3: neutron, W/g", ht["lu"][1], ".3f")
    r.kv("Lu2O3: own reactions, W/g (Ch 23)", ht["lu"][2], ".3f")
    r.kv("Lu2O3: total, W/g (Ch 23)", ht["lu"][3], ".3f")
    r.kv("Lu-176 atom fraction, Ch 23", ht["th23"], ".2f")
    r.kv("Lu-176 atom fraction, Ch 26", ht["th26"], ".2f")
    r.kv("rate behind the Ch 23 value, 1/s", ht["r23"], ".3e")
    r.kv("  trap centre over trap mean", ht["up"], ".3f")
    r.kv("  self-shielding already in it", ht["ss23"], ".3f")
    r.kv("our rate at the trap centre, 1/s", ht["r_here"], ".3e")
    r.kv("own reactions, rescaled, W/g", ht["own"], ".3f")
    r.kv("total, rescaled, W/g", ht["new"], ".3f")
    r.kv("  against Ch 23, percent (base Ch 23)", ht["drop"], "+.1f")
    r.kv("oxide of 10 mg Lu, mg", ht["mox"], ".2f")
    r.kv("capsule, W: Ch 23 heating", ht["p_old"], ".3f")
    r.kv("capsule, W: rescaled", ht["p_new"], ".3f")
    for iso, x in cp.items():
        r.kv(f"{iso}: T_ref, d", x["tref"], ".2f")
        r.kv("  T*, d", x["tstar"], ".2f")
        r.kv("  A(T*)/A(T_ref)", x["a_ratio"], ".4f")
        r.kv("  activity per place-day at T*, percent", 100 * x["gain"], "+.2f")
    r.line()
    r.line("Task 5: the fission route, counting only")
    r.kv("Mo-99 per MW after 5 d, Ci", fi["eob_per_MW"], ".0f")
    r.kv("six-day factor after 12 h", fi["f12"], ".4f")
    r.kv("six-day Ci per MW", fi["eob_per_MW"] * fi["f12"], ".0f")
    r.kv("world weekly demand, six-day Ci", fi["dem"], ".0f")
    r.kv("least fission power, MW", fi["p_world"], ".4f")
    r.kv("  with 80 % kept in processing, MW", fi["p_world"] / 0.8, ".3f")
    r.kv("  with 7 d of irradiation, MW", fi["p_7d"], ".3f")
    r.kv("natural Mo for one six-day Ci, g", fi["g_7d_12h"], ".3f")
    r.kv("  for the world demand, kg per week", fi["kg_world"], ".1f")
    r.kv("U-235 fissioned per week, g", fi["u_week"], ".3f")
    r.kv("core U-235 per week, g", fi["u_core_week"], ".2f")
    r.kv("  share, percent", 100 * fi["u_week"] / fi["u_core_week"], ".2f")
    r.kv("capsule, 5 g natural Mo, 7 d, Ci", fi["a_eob_ci"], ".3f")
    r.kv("  six-day Ci", fi["six_per_capsule"], ".4f")
    for nm in ("step", "hot"):
        x = fi[f"cap_{nm}"]
        r.kv(f"12 places ({nm}): batches per cycle", x["n"], "d")
        r.kv("  six-day Ci per cycle", x["per_cycle"], ".1f")
        r.kv("  six-day Ci per week", x["per_week"], ".2f")
        r.kv("  share of the demand, percent", 100 * x["share"], ".3f")
    r.kv("fissions per s per MW, benchmark", fi["rate"], ".3e")
    r.kv("  Ch 6 energy per fission", fi["rate_ch6"], ".3e")
    r.line()
    r.line("Task 6: what else is in the vial")
    r.kv("N-13 after 1 h at 50 uA, GBq", v["n1h"], ".3f")
    r.kv("  over F-18", v["r1h"], ".5f")
    r.kv("N-13 of the hospital run, GBq", v["n_run"], ".3f")
    r.kv("  over F-18 at 10:00", v["r0"], ".5f")
    r.kv("  over F-18 at 11:30", v["r90"], ".3e")
    r.kv("Lu-177m/Lu-177, end of irradiation", v["m0"], ".4e")
    r.kv("  at delivery, 60 h (Ch 25)", v["m60"], ".4e")
    r.kv("  at delivery, by hand", v["hand60"], ".4e")
    r.kv("  after 21 d", v["m21"], ".3e")
    r.kv("  doubling time, d", v["double"], ".2f")
    r.kv("detection limit as a ratio", v["lim"], ".3e")
    r.kv("  expected over limit at delivery", v["over"], ".1f")
    r.kv("Cu-64 purity, all radionuclides", v["cu"], ".5f")
    r.kv("Cu-64 purity, copper only", v["cu_el"], ".5f")
    r.kv("dose calibrator U (k = 2), percent", 100 * v["U_dc"], ".3f")
    r.kv("  systematic share of variance, percent", 100 * v["sys_dc"], ".1f")
    r.kv("  U of the 17.42 GBq, GBq", v["U_vial"], ".3f")
    r.kv("HPGe U (k = 2), percent", 100 * v["U_hp"], ".3f")
    r.line("Lu-177 vial of Ch 30, two instruments (k = 1)")
    r.kv("dose calibrator, before, GBq", v["dc0"], ".4f")
    r.kv("  u, GBq", v["udc0"], ".4f")
    r.kv("factor for the height of the vial", v["geo"], ".4f")
    r.kv("dose calibrator, after, GBq", v["dc1"], ".4f")
    r.kv("  u, GBq", v["udc1"], ".4f")
    r.kv("germanium, GBq", v["hp"], ".4f")
    r.kv("  u, GBq", v["uhp"], ".4f")
    r.kv("gap before, percent of germanium", v["gap0"], "+.2f")
    r.kv("  normalised", v["zz0"], "+.2f")
    r.kv("gap after, percent of germanium", v["gap1"], "+.2f")
    r.kv("  normalised", v["zz1"], "+.2f")
    r.kv("guide over our hour, percent (base ours)", v["guide"], "+.1f")
    r.save("companion/ch31/expected/ds4_basis.txt")


if __name__ == "__main__":
    main()
