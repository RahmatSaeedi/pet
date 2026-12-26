r"""Lessons h-clash (with the box on numbers that travel), i-tolerance, j-asbuilt and j-turnover of Chapter 63,
and the uncertainty of a chain of three models that is published but no longer taught here.  Raw strings only."""
import math

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

CL, TO, AS, TR, H = c.CLS, c.TOL, c.ASB, c.TRN, c.CHN
TS = TO["contributors_mm"]


def clash():
    r = Report()
    s = CL["sigma_mm"] * math.sqrt(2)
    r.line("h-clash: pairs that come nearer than a margin (A-1253)")
    r.kv("standard deviation of a distance, mm", s, ".2f")
    r.table(["gap in the model", "touch when built"], [[g, m.clash_probability(g, 7, 7)] for g in (-30, -10, 0, 5, 10, 20, 30, 100)], [".0f", ".4f"])
    rows = []
    for mg in CL["margins_mm"]:
        fl, al, hit = m.clash_list(CL["pairs_per_mm"], CL["gap_from_mm"], CL["gap_to_mm"], s, mg)
        rows.append([mg, fl, hit, fl - hit, (fl - hit) / fl, al - hit, (al - hit) / al])
    r.table(["margin", "listed", "real", "false", "false/listed", "missed", "missed/real"], rows,
            [".0f", ".0f", ".1f", ".1f", ".3f", ".2f", ".3f"])
    r.line("share of false alarms if the pairs begin elsewhere (missed ones as before)")
    alt = []
    for g0 in (-60.0, -30.0, -10.0):
        x = [m.clash_list(CL["pairs_per_mm"], g0, CL["gap_to_mm"], s, mg) for mg in (0.0, 10.0, 20.0)]
        alt.append([g0] + [(f - h) / f for f, _, h in x])
    r.table(["from, mm", "margin 0", "10", "20"], alt, [".0f", ".3f", ".3f", ".3f"])
    r.line()
    r.kv("spacing of 32-bit numbers at 100 km, mm", 1000 * m.float32_spacing(1e5), ".2f")
    r.kv("  at 100 m", 1000 * m.float32_spacing(100.0), ".4f")
    r.save(c.out("l_clash"))
    c.publish(cl_miss0=rows[0][5], cl_real=rows[0][2] + rows[0][5])


def tolerance():
    r = Report()
    W, sg = sum(TS), m.sigma_uniform_sum(TS)
    r.line("i-tolerance: eight contributions to one distance (A-1254)")
    r.line("half widths, mm: " + " ".join(str(t) for t in TS))
    r.kv("sum of the half widths", W, ".1f")
    r.kv("sum of squares, standard deviation", f"{sum(t * t for t in TS):.2f}, {sg:.3f}")
    r.kv("three standard deviations, over the sum", f"{3 * sg:.2f}, {3 * sg / W:.3f}")
    r.kv("beyond three standard deviations, exact", m.p_exceed(3 * sg, TS), ".5f")
    r.kv("share of the variance from the largest", max(TS) ** 2 / sum(t * t for t in TS), ".3f")
    off = TO["offset_mm"]

    def up(g, d=0.0):
        return 1 - m.sum_uniform_cdf(g - d, TS) if g - d < W else 0.0
    r.table(["gap", "touch, centred", "offset 4 mm", "normal, centred", "normal, offset"], [[g, up(g), up(g, off), 1 - m.norm_cdf(g / sg), 1 - m.norm_cdf((g - off) / sg)]
            for g in TO["gaps_mm"] + [21.5]], [".1f", ".5f", ".5f", ".5f", ".5f"])
    r.kv("gap 12: how many times, exact and normal", f"{up(12, off) / up(12):.0f}, {(1 - m.norm_cdf((12 - off) / sg)) / (1 - m.norm_cdf(12 / sg)):.0f}")
    r.table(["n", "sum", "3 sd", "ratio"], [[n, n * TO["equal_t_mm"], 3 * m.sigma_uniform_sum([TO["equal_t_mm"]] * n),
            3 * m.sigma_uniform_sum([1.0] * n) / n] for n in TO["n_list"]], [".0f", ".1f", ".2f", ".3f"])
    r.table(["correlation", "3 sd"], [[x, 3 * m.sigma_uniform_sum(TS, x)] for x in TO["rho_list"]], [".2f", ".1f"])
    r.kv("halve the largest: 3 sd", 3 * m.sigma_uniform_sum([2.0 if t == 4.0 else t for t in TS]), ".2f")
    r.kv("halve the smallest: 3 sd", 3 * m.sigma_uniform_sum([0.5 if t == 1.0 else t for t in TS]), ".2f")
    r.save(c.out("l_tolerance"))
    c.publish(tol_sig=sg, tol_W=W, tol_exact12=up(12.0), tol_grid12=1 - m.grid_convolution_cdf(12.0, TS, 0.01))


def asbuilt():
    r = Report()
    a, b, both = AS["list_a"], AS["list_b"], AS["both"]
    N = m.chapman(a, b, both)
    ch = AS["changes_per_week"] * AS["weeks"]
    r.line("j-asbuilt: the drawing and the building (A-1255)")
    r.kv("changes on site, not written down on average", f"{ch:.0f}, {ch * (1 - AS['capture']):.1f}")
    r.kv("chance that all were written down", AS["capture"] ** ch, ".1e")
    r.kv("drawn, found, both", f"{a}, {b}, {both}")
    r.kv("only drawn, only found", f"{a - both}, {b - both}")
    r.kv("estimate of all, in neither list", f"{N:.2f}, {N - (a + b - both):.2f}")
    r.kv("share of drawn things found", both / a, ".4f")
    r.table(["documents", "all complete (0.999 each)"], [[k, m.p_all_complete(AS["c_doc"], k)] for k in AS["m_docs"]], [".0f", ".4f"])
    r.save(c.out("l_asbuilt"))
    c.publish(ab_N=N)


def turnover():
    r = Report()
    pk, nd = TR["packages"], TR["needs"]
    r.line("j-turnover: orders of handing over (A-1256)")
    small = {"VN": ["EL"], "HC": ["VN", "EL", "SD"], "PT": ["EL", "VN", "SD"]}
    r.kv("five packages: orders allowed, all", f"{m.count_linear_extensions(['EL', 'SD', 'VN', 'HC', 'PT'], small)}, 120")
    nle = m.count_linear_extensions(pk, nd)
    r.kv("ten packages: orders allowed, all", f"{nle}, {math.factorial(len(pk))}")
    r.kv("  share", nle / math.factorial(len(pk)), ".5f")
    r.line("  steps: " + " ".join(f"{k}{v}" for k, v in m.topo_levels(pk, nd).items()))
    a0, b0, _ = m.fit_loglinear(TR["punch_open"])
    r.kv("open items, slope of the logarithm per round", b0, ".4f")
    r.kv("  factor per round", math.exp(b0), ".4f")
    r.kv("  first round with less than one open on the line", next(k for k in range(50) if math.exp(a0 + b0 * k) < 1), ".0f")
    r.save(c.out("l_turnover"))
    c.publish(tn_nle=nle, tn_slope=b0)


def chain():
    """Dose rate behind lead: activity, rate, two model errors.  Relative uncertainty, first order."""
    lam = math.log(2) / data.half_life("F-18", "h")
    gam, mu = c.hv(32, "gammaK.F-18"), c.hv(34, "atten.mu_Pb_511keV_total")
    x = H["x_mm"] / 10
    lt = lam * H["t_irr_h"]
    v = {"A0": H["u_A0"], "t": lt * math.exp(-lt) / (1 - math.exp(-lt)) * H["u_t"], "Gamma": H["u_gamma"], "mu": mu * x * H["u_mu"],
         "x": mu * x * H["u_x"], "r": 2 * H["u_r"], "m1": H["m1"], "m2": H["m2"]}
    u = math.sqrt(sum(a * a for a in v.values()))
    r = Report()
    r.line("chain of three models: relative uncertainty behind the lead (A-1251)")
    for k, a in v.items():
        r.kv(k, a, ".4f")
    r.kv("together", u, ".5f")
    r.kv("rate, uGy/h", gam * m.activity(H["A0_MBq"], lam, H["t_irr_h"]) * math.exp(-mu * x) / H["r_m"] ** 2, ".3f")
    r.save(c.out("l_chain"))
    c.publish(ch_u_tot=u)


if __name__ == "__main__":
    clash()
    tolerance()
    asbuilt()
    turnover()
    chain()
