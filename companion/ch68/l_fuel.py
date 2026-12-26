r"""Lesson e-fuel: the spent fuel the plant must be rid of first: Chapter 14 count, Chapter 22 power, Chapter 32
photon power.  Elements are assumed discharged uniformly in time (A-1346 is not used here).

Ages beyond the 10 a the Chapter 22 PRINTED TABLE reaches used to be a bare slope extension.  They are now also
evaluated with Chapter 22's OWN MODEL (`ch22_element_W` below), which is the exact route that produced that
printed table, so the width of the lower bound is MEASURED and not escaped: what the book holds past 10 a is
Chapter 22's model, not a stored number."""
import math

import common as c
import model as m

_C22: dict = {}
EXT_AGES_A = [11.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0]
CH22_FIT_T_MAX_S = float(c.data.reg("ch22.dh_settings")["fit_t_max_s"])   # 1e9 s = 31.7 a


def ch22_element_W(t_days):
    """Decay power (W) of ONE standard element t_days after discharge, from Chapter 22's own model: its 34
    ENDF/B-VIII.0 decay-heat groups plus the U-239/Np-239 chain, superposed over the same ten Chapter 14 cycles
    at the element's power share (23 of 551 plates).  This is the route that PRINTED
    companion/ch22/expected/l_storage_a.txt -- the lesson output reproduces its six rows to the last digit -- so
    it is not a new model but the published table evaluated at ages the table does not print."""
    if not _C22:
        import numpy as np
        c22, m22 = c.load(22, "common"), c.load(22, "model")
        lam, a_h, _ = c22.groups()
        net = c22.network()
        share = int(c.data.reg("hrr.plates_standard")) / int(c.data.reg("hrr_safety13.plates_total"))
        _C22.update(np=np, m22=m22, lam=lam, a_h=a_h, Q=c22.q_fission_MeV(), P0=c22.P_NOM, net=net,
                    iu=net.index("U-239"), inp=net.index("Np-239"), R=c22.u238_capture_per_fission(),
                    seg=c22.cycle_segments(int(c22.ch22("storage")["cycles_in_core"]), frac=share))
    d = _C22
    t = d["np"].atleast_1d(d["np"].asarray(t_days, float)) * 86400.0
    fp = d["m22"].exp_history(t, d["seg"], d["a_h"], d["lam"], d["Q"])
    p1, p2 = d["m22"].u239_np239_power(t, d["seg"][-1][0], d["R"], d["net"].lam[d["iu"]], d["net"].lam[d["inp"]],
                                       d["net"].e_tot[d["iu"]], d["net"].e_tot[d["inp"]], d["Q"])
    return float(((fp + (p1 + p2) * d["seg"][-1][1]) * d["P0"])[0])

C22 = "companion/ch22/expected/l_storage_a.txt"
LABELS = [("1", "d", 1.0, "cooling_1_d"), ("1", "week", 7.0, "cooling_7_d"), ("30", "d", 30.0, "cooling_30_d"),
          ("100", "d", 100.0, "cooling_100_d"), ("1", "a", 365.25, "cooling_1_a"), ("10", "a", 3652.5, "cooling_10_a")]
T_D = [x[2] for x in LABELS]
P_TOT = [float(c.read_row2(C22, a, b)[2]) for a, b, _, _ in LABELS]
P_PHOTON = [c.ho(32, f"spent.photon_power_per_element.{k}") for _, _, _, k in LABELS]
RATE = c.ELEMENTS_PER_YEAR            # elements per year (Chapter 14)
YEARS_STORED = c.STORAGE_A            # teaching storage time (Chapter 14)


def pool_power_W(t_after_shutdown_a=0.0, extend=True):
    """Total decay power of the stored elements, W: RATE x integral over ages [1 d, 10 a] (+ time after shutdown)."""
    lo = 1.0 + t_after_shutdown_a * 365.25
    hi = YEARS_STORED * 365.25 + t_after_shutdown_a * 365.25
    pts_t, pts_p = list(T_D), list(P_TOT)
    if hi > pts_t[-1]:
        if not extend:
            return float("nan")
        s = math.log(pts_p[-1] / pts_p[-2]) / math.log(pts_t[-1] / pts_t[-2])
        t_new = hi * 1.0
        pts_t.append(t_new)
        pts_p.append(pts_p[-1] * (t_new / pts_t[-2]) ** s)
    return RATE / 365.25 * m.interp_loglog_power_integral(pts_t, pts_p, lo, hi)


def _pool_with_tail(t_after_shutdown_a, tail):
    """Same quadrature as pool_power_W (log-log power-law pieces between consecutive points), with the points
    beyond the table's 10 a row supplied by `tail(age_days) -> W` instead of the continued 1-to-10 a slope."""
    lo = 1.0 + t_after_shutdown_a * 365.25
    hi = YEARS_STORED * 365.25 + t_after_shutdown_a * 365.25
    pts_t, pts_p = list(T_D), list(P_TOT)
    for a in EXT_AGES_A:
        t = a * 365.25
        if t > T_D[-1]:
            pts_t.append(t)
            pts_p.append(tail(t))
    if pts_t[-1] < hi:
        pts_t.append(hi)
        pts_p.append(tail(hi))
    return RATE / 365.25 * m.interp_loglog_power_integral(pts_t, pts_p, lo, hi)


def pool_power_ch22_model_W(t_after_shutdown_a=0.0):
    """Pool power with the tail beyond 10 a read from Chapter 22's own 34-group model."""
    return _pool_with_tail(t_after_shutdown_a, ch22_element_W)


def cs137_tail_W(t_days):
    """Second route to the same tail from ONE datum: the table's 10 a value continued as a single exponential at
    the half-life of Cs-137 (the book's decay data), the nuclide the lesson's own paragraph names.  Different
    data and a different implementation from the group summation; it shares only the 10 a anchor."""
    lam_per_d = math.log(2.0) / (c.half_a("Cs-137") * 365.25)
    return P_TOT[-1] * math.exp(-lam_per_d * (t_days - T_D[-1]))


def pool_power_cs137_W(t_after_shutdown_a=0.0):
    return _pool_with_tail(t_after_shutdown_a, cs137_tail_W)


def ext_slope():
    """The 1 a to 10 a log-log slope this chapter used to continue past the table."""
    return math.log(P_TOT[-1] / P_TOT[-2]) / math.log(T_D[-1] / T_D[-2])


if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson e-fuel: decay power of one standard element and of the pool")
    r.kv("physical elements per year (Ch 14)", RATE, ".2f")
    r.kv("storage time (Ch 14)", YEARS_STORED, ".0f", "a")
    r.kv("elements stored after it (Ch 14)", c.ELEMENTS_STORED, ".0f")
    r.kv("rate x time (consistency)", RATE * YEARS_STORED, ".1f")
    r.line()
    rows = [[f"{a} {b}", pt, pp, pp / pt] for (a, b, _, _), pt, pp in zip(LABELS, P_TOT, P_PHOTON)]
    r.table(["after discharge", "total W (Ch22)", "photon W (Ch32)", "photon/total"], rows,
            ["s", ".1f", ".2f", ".3f"])
    r.line("photon/total: base = Chapter 22 TOTAL decay power of one element")
    r.line("(same ten-cycle history in both chapters)")
    r.line()
    s = [math.log(P_TOT[i + 1] / P_TOT[i]) / math.log(T_D[i + 1] / T_D[i]) for i in range(len(T_D) - 1)]
    r.kv("log-log slope 1 a to 10 a", s[-1], ".3f")
    r.kv("log-log slope 100 d to 1 a", s[-2], ".3f")
    r.line()
    exact = m.interp_loglog_power_integral(T_D, P_TOT, 1.0, 3652.5) * RATE / 365.25
    trap = m.trapezoid_integral(T_D, P_TOT, 1.0, 3652.5) * RATE / 365.25
    r.kv("pool power at shutdown, exact power-law pieces", exact, ".1f", "W")
    r.kv("same, trapezoid on the log-log curve", trap, ".1f", "W")
    r.kv("trapezoid / exact - 1", trap / exact - 1.0, ".2e")
    r.kv("all elements at the 10 a value", c.ELEMENTS_STORED * P_TOT[-1], ".1f", "W")
    r.line()
    rows = []
    for t in (0.0, 5.0, 10.0, 20.0):
        p = pool_power_W(t)
        rows.append([t, p, p / exact])
    r.table(["a after shutdown", "pool W (extended)", "fraction of shutdown value"], rows, [".0f", ".1f", ".3f"])
    r.line("ages beyond 10 a continue the 1 a to 10 a slope (an extension, not data)")
    r.line()
    # how much of the extended pool power rests on the extension, and how it moves if the slope beyond 10 a
    # were shallower (fission products of about 30 a half-life); a sensitivity, not a measured looseness
    s_base = s[-1]
    t_end = 3652.5

    def pool_split(dt_a, slope):
        lo = 1.0 + dt_a * 365.25
        hi = t_end + dt_a * 365.25
        pt, pp = list(T_D), list(P_TOT)
        pt.append(hi)
        pp.append(pp[-1] * (hi / t_end) ** slope)
        data = m.interp_loglog_power_integral(pt, pp, lo, t_end) if lo < t_end else 0.0
        ext = m.interp_loglog_power_integral(pt, pp, max(lo, t_end), hi)
        k = RATE / 365.25
        return k * data, k * ext

    rows = []
    for dt in (5.0, 10.0, 20.0):
        d0, e0 = pool_split(dt, s_base)
        d1, e1 = pool_split(dt, -0.8)
        d2, e2 = pool_split(dt, -0.5)
        rows.append([dt, d0 + e0, e0 / (d0 + e0), (d1 + e1) / (d0 + e0), (d2 + e2) / (d0 + e0)])
    r.table(["a after", "pool W", "extension share", "slope -0.8", "slope -0.5"], rows,
            [".0f", ".1f", ".3f", ".3f", ".3f"])
    r.line("slope columns: pool power over base pool power, slope beyond 10 a replaced")
    r.line()
    # ---- the extension's width, MEASURED with Chapter 22's own model instead of escaped
    r.line("Chapter 22 model reproducing its own printed table (the route named)")
    rows = [[f"{a} {b}", pp, ch22_element_W(td), ch22_element_W(td) / pp - 1.0]
            for (a, b, td, _), pp in zip(LABELS, P_TOT)]
    r.table(["after discharge", "printed W", "model W", "model/printed - 1"], rows, ["s", ".1f", ".4f", ".1e"])
    r.line()
    r.kv("Chapter 22 decay-heat fit range fit_t_max_s (A-420)", CH22_FIT_T_MAX_S, ".3g", "s")
    r.kv("  the same in years", CH22_FIT_T_MAX_S / (365.25 * 86400.0), ".1f", "a")
    r.kv("  life of this chapter over that range", c.LIFE_A / (CH22_FIT_T_MAX_S / (365.25 * 86400.0)), ".2f")
    r.line()
    r.line("one element past the printed table: three routes")
    rows = []
    for a in (10.0, 15.0, 20.0, 30.0, 40.0):
        td = a * 365.25
        ext = P_TOT[-1] * (td / T_D[-1]) ** ext_slope()
        mod = ch22_element_W(td)
        rows.append([a, ext, mod, cs137_tail_W(td), mod / ext, cs137_tail_W(td) / mod - 1.0])
    r.table(["age a", "slope ext W", "Ch22 model W", "Cs-137 W", "model/ext", "Cs/model-1"], rows,
            [".0f", ".4f", ".4f", ".4f", ".3f", "+.3f"])
    r.line("slope ext: the 1 a to 10 a slope continued past the table")
    r.line()
    rows = []
    for a in (10.0, 15.0, 20.0, 30.0):
        rows.append([a, math.log(ch22_element_W(a * 365.25 * 2.0) / ch22_element_W(a * 365.25)) / math.log(2.0)])
    r.table(["from age a", "model slope over the next octave"], rows, [".0f", "+.3f"])
    r.line()
    rows = []
    p0 = pool_power_ch22_model_W(0.0)
    for dt in (0.0, 5.0, 10.0, 15.0, 20.0, 30.0):
        pe, pm, pc = pool_power_W(dt), pool_power_ch22_model_W(dt), pool_power_cs137_W(dt)
        rows.append([dt, pe, pm, pc, pm / pe, pm / p0])
    r.table(["a after", "slope ext W", "Ch22 model W", "Cs-137 W", "model/ext", "of shutdown"],
            rows, [".0f", ".1f", ".1f", ".1f", ".3f", ".4f"])
    r.line("base of model/ext: this chapter's slope-extension value at the same time")
    r.line()
    r.line("the slope band of the table above against the model")
    rows = []
    for dt, fac in ((5.0, -0.8), (5.0, -0.5), (10.0, -0.8), (10.0, -0.5), (20.0, -0.8), (20.0, -0.5)):
        d0, e0 = pool_split(dt, s_base)
        d1, e1 = pool_split(dt, fac)
        rows.append([dt, fac, d1 + e1, pool_power_ch22_model_W(dt), (d1 + e1) / pool_power_ch22_model_W(dt)])
    r.table(["a after", "test slope", "band W", "Ch22 model W", "band/model"], rows,
            [".0f", "+.1f", ".1f", ".1f", ".3f"])
    r.line("band/model below 1: the sensitivity band does NOT contain the model")
    c.save(r, "l_fuel")
