"""Lesson g-vault: concrete around the cyclotron room. The source is Chapter
32's whole water target, the dose factor the ICRP 74 table folded with its
spectrum, the attenuation length a band read from three places.
Output: expected/l_vault.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m, data

K_ALL = "cyclotron.neutron_yield.whole_water_target.simulated_high"      # 1/(s uA)
K_MAIN = "cyclotron.neutron_rate.O18_water_target_after_foil"            # 1/s, one target


def ch32_rate_per_target():
    """The main reaction only, one target (n/s): the lower bound."""
    return c.key(32, K_MAIN)


def source():
    """(register row, total beam current uA, neutrons per second) of both targets."""
    cs = c.r("cyclotron_source")
    i_ua = data.reg("cyclotron28.beam_current_f18_uA") * data.reg("cyclotron.beams")
    return cs, i_ua, i_ua * c.key(32, K_ALL)


def wall_thickness(q, cs, goal, t_occ, lam=None):
    """Concrete (cm) so that the annual dose outside equals the goal."""
    lam = cs["lambda_cm"] if lam is None else lam
    return m.vault_thickness_cm(q, cs["h_pSv_cm2"], cs["r_in_m"], lam, goal,
                                cs["beam_hours_per_year"], t_occ)


def rate(t_cm, lam=None, q=None):
    cs, _, q0 = source()
    return m.vault_dose_rate_mSv_h(q0 if q is None else q, cs["h_pSv_cm2"], cs["r_in_m"], t_cm,
                                   cs["lambda_cm"] if lam is None else lam)


def lambdas():
    """Attenuation lengths in concrete (cm) with where each one comes from."""
    d = data.nuclear()["concrete_neutron_layers"]
    k, b = d["konheiser2016"], d["butler1973"]
    hv = list(b["hvl_20MeV_cm"].values())
    return {"removal, 1 wt% H (Ch 33)": 1 / c.key(33, "removal.concrete.sigma_R.H_0.01wt"),
            "removal, 0.5 wt% H (Ch 33)": 1 / c.key(33, "removal.concrete.sigma_R.H_0.005wt"),
            "MCNP6 neutrons (Konheiser)": k["tvl_neutron_cm"] / math.log(10),
            "MCNP6 gammas (Konheiser)": k["tvl_gamma_cm"] / math.log(10),
            "measured, 20 MeV p, low": min(hv) / math.log(2),
            "measured, 20 MeV p, high": max(hv) / math.log(2)}


RHO = m.density("concrete")                                  # our concrete, g/cm3


def lambdas_scaled():
    """The published lengths brought to density 2.3 at equal composition: lambda ~ 1/rho."""
    d = data.nuclear()["concrete_neutron_layers"]
    k, b = d["konheiser2016"], d["butler1973"]
    hv = list(b["hvl_20MeV_cm"].values())
    f = b["density_g_cm3"] / RHO
    return {"MCNP6 neutrons, scaled": k["tvl_neutron_cm"] / math.log(10) * k["density_g_cm3"] / RHO,
            "MCNP6 gammas, scaled": k["tvl_gamma_cm"] / math.log(10) * k["density_g_cm3"] / RHO,
            "measured, scaled, low": min(hv) / math.log(2) * f,
            "measured, scaled, high": max(hv) / math.log(2) * f}


def wrong_lambda(t, lam_true):
    """Dose over goal behind a wall t computed with the chosen lambda, if the true one is lam_true."""
    lam = c.r("cyclotron_source")["lambda_cm"]
    return math.exp(t / lam - t / lam_true)


def two_components():
    """Two exponentials instead of one. The published dose rates of neutrons and
    capture gammas behind 270 cm are carried back with their own lengths and
    scaled to our source; returns dose(t) -> (neutrons, gammas) in mSv/h.
    Same paper as lambda itself, so NOT an independent check."""
    cs, _, q = source()
    k = data.nuclear()["concrete_neutron_layers"]["konheiser2016"]
    r_k = k["source_to_wall_cm"] + k["wall_cm"] + k["point_behind_cm"]
    r0 = (cs["r_in_m"] + 0.3) * 100
    ln, lg = k["tvl_neutron_cm"] / math.log(10), k["tvl_gamma_cm"] / math.log(10)

    def one(rate_uSv_h, lam):
        s = rate_uSv_h / 1000.0 * r_k ** 2 * math.exp(k["wall_cm"] / lam) / k["Q_n_per_s"]
        return lambda t: q * s * math.exp(-t / lam) / (r0 + t) ** 2
    n, g = one(k["neutron_uSv_h"], ln), one(k["capture_gamma_uSv_h"], lg)
    return lambda t: (n(t), g(t))


def solve_two(goal_mSv_a):
    cs, _, _ = source()
    f, lo, hi = two_components(), 0.0, 1000.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if sum(f(mid)) * cs["beam_hours_per_year"] > goal_mSv_a else (lo, mid)
    return lo


def konheiser_case(lam):
    """Our wall formula put on the published case (uSv/h)."""
    k = data.nuclear()["concrete_neutron_layers"]["konheiser2016"]
    h = c.r("cyclotron_source")["h_pSv_cm2"]
    return 1000.0 * m.vault_dose_rate_mSv_h(k["Q_n_per_s"], h, k["source_to_wall_cm"] / 100, k["wall_cm"], lam,
                                            outside_m=k["point_behind_cm"] / 100), k


def self_shielded_annual_mSv(ss, hours, extra_t_cm=0.0, lam=None):
    lam = c.r("cyclotron_source")["lambda_cm"] if lam is None else lam
    return ss["leak_uSv_per_h_at_1m"] / ss["r_to_point_m"] ** 2 * hours / 1000.0 * math.exp(-extra_t_cm / lam)


def main():
    cs, i_ua, q = source()
    lam, hrs = cs["lambda_cm"], cs["beam_hours_per_year"]
    rep = Report()
    rep.line("Cyclotron room, both F-18 targets on beam")
    rep.kv("beam current, both targets (uA)", i_ua, ".0f")
    rep.kv("neutrons per second, whole water targets", q, ".3e")
    qm = ch32_rate_per_target() * data.reg("cyclotron.beams")
    rep.kv("neutrons per second, main reaction only", qm, ".3e")
    rep.kv("ratio", q / qm, ".2f")
    rep.kv("h*(10) folded, MCNP6 / FLUKA spectrum (pSv cm2)",
           f"{m.hstar_folded('MCNP6'):.0f} / {m.hstar_folded('FLUKA'):.0f}")
    r0 = (cs["r_in_m"] + 0.3) * 100
    rep.kv("fluence rate at 2.3 m, no wall (1/(cm2 s))", q / (4 * math.pi * r0 ** 2), ".3e")
    rep.kv("dose rate there (mSv/h)", rate(0.0), ".0f")
    rep.kv("a year there (mSv)", rate(0.0) * hrs, ".3e")
    rep.line()
    rep.line("attenuation lengths of concrete (cm)")
    for k_, v in lambdas().items():
        rep.line(f"  {k_:32s} {v:6.2f}   HVL {v * math.log(2):5.2f}   TVL {v * math.log(10):5.1f}")
    ss_, k = konheiser_case(lam)
    rep.kv("our formula on Konheiser's case, lambda 14 (uSv/h)", ss_, ".3f")
    rep.kv("  published neutrons + capture gammas (uSv/h)", k["neutron_uSv_h"] + k["capture_gamma_uSv_h"], ".3f")
    rep.kv("  published with the target's own gammas (uSv/h)",
           k["neutron_uSv_h"] + k["capture_gamma_uSv_h"] + k["target_gamma_uSv_h"], ".3f")
    rep.kv("  capture gamma / neutron dose behind 270 cm", k["capture_gamma_uSv_h"] / k["neutron_uSv_h"], ".0f")
    rep.line()
    rep.line("wall (cm) for the goal, T = 1")
    rep.line("lambda  goal 1 mSv/a   goal 0.1 mSv/a   dose x if lambda is 20 % longer (a, b)")
    for la in (1 / c.key(33, "removal.concrete.sigma_R.H_0.01wt"), 26.3 / math.log(10), 14.0, 32.8 / math.log(10), 15.0):
        ta, tb = wall_thickness(q, cs, c.P_A, 1.0, la), wall_thickness(q, cs, c.P_B, 1.0, la)
        rep.line(f"{la:6.2f} {ta:10.1f} {tb:16.1f} {rate(ta, 1.2 * la) / rate(ta, la):18.1f} {rate(tb, 1.2 * la) / rate(tb, la):8.1f}")
    ta, tb = wall_thickness(q, cs, c.P_A, 1.0), wall_thickness(q, cs, c.P_B, 1.0)
    rep.kv("one decade in the goal costs (cm)", tb - ta, ".1f")
    rep.kv("half the goal costs, zone a (cm)", wall_thickness(q, cs, c.P_A / 2, 1.0) - ta, ".1f")
    rep.kv("wall for the main reaction only, zone a (cm)", wall_thickness(qm, cs, c.P_A, 1.0), ".1f")
    rep.kv("  thinner by (cm)", ta - wall_thickness(qm, cs, c.P_A, 1.0), ".1f")
    rep.kv("source twice as strong: thicker by (cm)", wall_thickness(2 * q, cs, c.P_A, 1.0) - ta, ".1f")
    rep.kv("wall built for lambda 11.4, true 14.2: dose / goal, zone a",
           rate(wall_thickness(q, cs, c.P_A, 1.0, 26.3 / math.log(10)), 32.8 / math.log(10)) * hrs / c.P_A, ".1f")
    rep.line()
    rep.line("by hand, zone a: x0 = lambda ln(H0/goal), then the 1/r2 correction")
    H0, goal = rate(0.0), c.P_A / hrs
    x = lam * math.log(H0 / goal)
    rep.line(f"  step 0: {x:.1f}")
    for i in range(1, 5):
        x = lam * math.log(H0 / goal * (r0 / (r0 + x)) ** 2)
        rep.line(f"  step {i}: {x:.1f}")
    rep.line()
    rep.line("published lengths at our density 2.3: value, wall a, wall b (cm),")
    rep.line("dose / goal behind the 14 cm walls a, b")
    for k_, v in list(lambdas_scaled().items()) + [("15 cm", 15.0)]:
        rep.line(f"  {k_:24s} {v:6.2f} {wall_thickness(q, cs, c.P_A, 1.0, v):7.1f} {wall_thickness(q, cs, c.P_B, 1.0, v):7.1f}"
                 f" {wrong_lambda(ta, v):6.2f} {wrong_lambda(tb, v):6.2f}")
    rep.line()
    rep.line("two exponentials, published rates carried back (same paper, not independent)")
    f2 = two_components()
    x_eq = next(t / 10 for t in range(0, 3000) if f2(t / 10)[1] >= f2(t / 10)[0])
    rep.kv("neutrons and capture gammas equal at (cm)", x_eq, ".0f")
    n2, g2 = f2(ta)
    rep.kv("gamma share behind the zone-a wall", g2 / (n2 + g2), ".2f")
    rep.kv("wall a / b with two exponentials (cm)", f"{solve_two(c.P_A):.1f} / {solve_two(c.P_B):.1f}")
    rep.line()
    ss = c.r("self_shielded")
    ann = self_shielded_annual_mSv(ss, hrs)
    rep.line("self-shielded unit (teaching leakage figure)")
    rep.kv("annual dose at the point (mSv)", ann, ".3f")
    for goal in (c.P_A, c.P_B):
        rep.kv(f"extra concrete for goal {goal} (cm)", max(0.0, lam * math.log(ann / goal)), ".1f")
    rep.kv("one metre further from a unit of radius 1 m (uSv/h)", ss["leak_uSv_per_h_at_1m"] * (2.0 / 3.0) ** 2, ".2f")
    rep.kv("leakage measured twice as high: extra for 0.1 (cm)", lam * math.log(2 * ann / c.P_B), ".1f")
    rep.save("companion/ch34/expected/l_vault.txt")


if __name__ == "__main__":
    main()
