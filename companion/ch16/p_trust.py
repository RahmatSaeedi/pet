"""Lessons 16-i-depletion and 16-j (verification, validation, code-to-code)
and WE 16-3, 16-6, 16-8.

Outputs (companion/ch16/expected/): l_mms (manufactured solution, observed
order, a planted bug), we3_ce (C/E bias of 16 ICSBEP benchmarks),
we6_codes (TECDOC-233 seven-laboratory comparison and the chapter's own
method comparisons), we8_depletion (time-step study of the depletion
coupling, A-305).
"""
from __future__ import annotations

import math
import re

import numpy as np
from scipy import stats

from common import HERE, load, model, reg
from homayoun.report import Report, write_csv

AVOGADRO = 6.02214076e23


# --------------------------------------------------------------------- l_mms
def out_mms():
    a, D, sa, ns = reg("ch16.mms")
    cubic = lambda x: x * x * (a - x) / a ** 2
    s_cubic = lambda x: -D * (2 * a - 6 * x) / a ** 2 + sa * cubic(x)
    expo = lambda x: (x / a) * (1 - x / a) * np.exp(x / a)
    s_expo = lambda x: (D * (x / a) * (x / a + 3) * np.exp(x / a) / a ** 2
                        + sa * expo(x))
    r = Report()
    r.line("Manufactured solutions for -D phi'' + Sa phi = S on [0, a], phi = 0 at 0, a")
    r.kv("a, D, Sigma_a", f"{a:.1f} cm, {D:.1f} cm, {sa:.2f} 1/cm")
    r.line("(1) cubic phi = x^2 (a - x)/a^2;  (2) phi = u (1 - u) e^u, u = x/a")
    rows = []
    prev = [None, None, None]
    cases = [(cubic, s_cubic, False), (expo, s_expo, False), (expo, s_expo, True)]
    for n in ns:
        row = [n, a / n]
        for j, (f, src, bug) in enumerate(cases):
            x, phi = model.fd_dirichlet(a, n, D, sa, src, bug=bug)
            e = float(np.max(np.abs(phi - f(x))))
            if j > 0:
                p = model.observed_order(prev[j], e) if prev[j] else float("nan")
                row += [e, p]
            else:
                row += [e]
            prev[j] = e
        rows.append(row)
    r.table(["n", "h cm", "err (1)", "err (2)", "order", "err bug", "order"], rows,
            ["d", ".4f", ".1e", ".3e", ".3f", ".3e", ".3f"])
    mid = float(expo(a / 2))
    r.kv("phi(2) at x = a/2 (for scale)", mid, ".5f")
    r.line("the two meshes of the hand calculation, value and error at x = a/2:")
    for n, bug in ((2, False), (4, False), (2, True)):
        phi = float(model.fd_dirichlet(a, n, D, sa, s_expo, bug=bug)[1][n // 2])
        r.kv(f"  h = {a / n:.1f} cm{', with the mistake' if bug else ''}", f"{phi:.4f}  {phi - mid:+.4f}")
    r.save("companion/ch16/expected/l_mms.txt")


# -------------------------------------------------------------------- we3_ce
def out_ce():
    names = reg("bench16.icsbep_names")
    E, uE = np.array(reg("bench16.icsbep_E")), np.array(reg("bench16.icsbep_uE"))
    r = Report()
    r.line("WE 16-3: C/E of 16 LEU thermal ICSBEP benchmarks (MCNP 6.3)")
    sets = {}
    for lib, key in (("VIII.0", "C80"), ("VIII.1", "C81")):
        C = np.array(reg(f"bench16.icsbep_{key}"))
        uC = np.array(reg(f"bench16.icsbep_u{key}"))
        sets[lib] = model.ce_stats(C, E, uC, uE)
    rows = [[names[i], E[i], uE[i], sets["VIII.0"]["r"][i], sets["VIII.1"]["r"][i],
             sets["VIII.1"]["u"][i]] for i in range(len(names))]
    r.table(["benchmark", "E", "u_E", "C/E VIII.0", "C/E VIII.1", "u C/E"], rows,
            ["s", ".5f", ".5f", ".5f", ".5f", ".5f"])
    r.line()
    rows = []
    for lib, st in sets.items():
        n = st["n"]
        t = stats.t.ppf(0.975, n - 1)
        rows.append([lib, st["mean"], st["sd"], st["se"], t * st["se"],
                     (st["mean"] - 1) * 1e5, st["wmean"], st["chi2_dof"]])
    r.table(["library", "mean C/E", "sd", "se", "t se", "bias pcm", "wmean", "chi2/dof"],
            rows, ["s", ".5f", ".5f", ".5f", ".5f", "+.0f", ".5f", ".2f"])
    n = len(names)
    r.kv("Student t 0.975, 15 dof", stats.t.ppf(0.975, n - 1), ".4f")
    r.kv("normal z 0.975", stats.norm.ppf(0.975), ".4f")
    lct = np.array([nm.startswith("LCT") for nm in names])
    for lib, st in sets.items():
        r.kv(f"{lib} mean C/E, LCT only ({lct.sum()})", float(st["r"][lct].mean()), ".5f")
        r.kv(f"{lib} mean C/E, LST only ({(~lct).sum()})", float(st["r"][~lct].mean()), ".5f")
    d = sets["VIII.1"]["r"] - sets["VIII.0"]["r"]
    r.kv("VIII.1 - VIII.0, mean, pcm", float(d.mean()) * 1e5, "+.1f")
    cnt, mean, sd = reg("bench16.lct_summary_e80")
    r.kv("247 LCT (VIII.0): mean, sd", f"{mean:.4f}, {sd:.4f}")
    r.kv("their standard error sd/sqrt(247)", sd / math.sqrt(cnt), ".5f")
    r.save("companion/ch16/expected/we3_ce.txt")
    write_csv("diagrams/data/ch16-ce.csv", ["i", "name", "ce80", "ce81", "u"],
              [[i + 1, names[i], sets["VIII.0"]["r"][i], sets["VIII.1"]["r"][i],
                sets["VIII.1"]["u"][i]] for i in range(n)])


# ----------------------------------------------------------------- we6_codes
def drho(k_ref, k):
    return 1.0 / k_ref - 1.0 / k


def read_value(fname, label):
    """Read the first number after a label in one of this chapter's outputs."""
    with open(f"{HERE}/expected/{fname}", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(label):
                rest = line[len(label):].split(" .. ")[-1] if " .. " in line else line[len(label):]
                return float(re.findall(r"[-+]?\d+\.\d+(?:e[-+]\d+)?", rest)[0])
    raise KeyError(label)


def out_codes():
    labs = reg("bench16.labs")
    r = Report()
    r.line("WE 16-6: TECDOC-233 benchmark, seven laboratories (LEU and HEU)")
    rows = []
    stats_ = {}
    for st in ("fresh", "bol", "eol"):
        for enr in ("leu", "heu"):
            k = np.array(reg(f"bench16.keff_{enr}_{st}"))
            rho = 1 - 1 / k
            stats_[(enr, st)] = k
            rows.append([f"{enr.upper()} {st}", k.mean(), k.std(ddof=1),
                         (rho.max() - rho.min()) * 1e5, rho.std(ddof=1) * 1e5])
    r.table(["case", "mean k", "sd k", "range pcm", "sd rho pcm"], rows,
            ["s", ".5f", ".5f", ".0f", ".0f"])
    r.line()
    r.line("Delta rho of each laboratory from INTERATOM, LEU (Table 2-17 check)")
    k0 = {st: stats_[("leu", st)][0] for st in ("fresh", "bol", "eol")}
    rows = []
    for i, lab in enumerate(labs):
        rows.append([lab] + [drho(k0[st], stats_[("leu", st)][i]) * 100
                             for st in ("fresh", "bol", "eol")])
    r.table(["lab", "fresh %", "BOL %", "EOL %"], rows, ["s", "+.2f", "+.2f", "+.2f"])
    r.line()
    r.line("Reactivity loss BOL -> EOL (one 5 % burnup step), pcm")
    rows = []
    for enr in ("leu", "heu"):
        b, e = stats_[(enr, "bol")], stats_[(enr, "eol")]
        loss = (1 / e - 1 / b) * 1e5
        rows.append([enr.upper()] + list(loss) + [loss.mean(), loss.std(ddof=1)])
    r.table(["enr"] + [lab[:5] for lab in labs] + ["mean", "sd"], rows,
            ["s"] + [".0f"] * 9)
    sd_bol = (1 - 1 / stats_[("leu", "bol")]).std(ddof=1) * 1e5
    r.kv("LEU: sd of BOL rho vs sd of loss, pcm", f"{sd_bol:.0f} vs {rows[0][-1]:.0f}")
    kb = stats_[("leu", "bol")]
    r.kv("the same in per cent: of mean k, of the mean loss",
         f"{kb.std(ddof=1) / kb.mean() * 100:.1f} vs {rows[0][-1] / rows[0][-2] * 100:.1f}")
    r.line()
    r.line("ANL: Monte Carlo (VIM, 1e5 histories) vs diffusion (Table 2-18)")
    rows = []
    for name, (km, s, kd) in zip(["HEU fresh", "LEU fresh", "HEU EOL*", "LEU EOL*", "LEU EQ*"],
                                 reg("bench16.anl_mc_vs_diff")):
        rows.append([name, km, s, kd, (km - kd) / kd * 1e5, (km - kd) / s])
    r.table(["case", "k MC", "sigma", "k diff", "diff pcm", "z"], rows,
            ["s", ".3f", ".4f", ".5f", "+.0f", "+.2f"])
    zs = np.array([row[5] for row in rows])
    r.kv("mean z of the five cases", zs.mean(), "+.2f")
    r.kv("chance of mean z this large if z ~ N(0,1)",
         2 * (1 - stats.norm.cdf(abs(zs.mean()) * math.sqrt(len(zs)))), ".4f")
    r.line("* without lumped fission products")
    r.line("diff pcm = (k MC - k diff)/k diff x 1e5 (relative)")
    # the chapter's own comparisons
    r.line()
    r.line("This chapter's chains (same data where stated)")
    k_moc = read_value("l_moc.txt", "k-infinity ......")
    k_mc = read_value("we2_cell.txt", "k-infinity Monte Carlo")
    s_mc = read_value("we2_cell.txt", "standard deviation")
    k_row_mc = read_value("we5_trap.txt", "k (collision estimator)")
    with open(f"{HERE}/expected/we5_trap.txt", encoding="utf-8") as fh:
        txt = fh.read()
    s_row_mc = float(re.search(r"k \(collision estimator\)[ .]*\d\.\d+ \+- (\d\.\d+)", txt).group(1))
    k_row_fd = read_value("we5_trap.txt", "k diffusion, same data")
    k_nod = read_value("l_fdcost.txt", "nodal k (any node size")
    bench = reg("bench16.cell_kinf_leu")
    rows = [["cell MOC vs MC", "same", "same", k_moc, k_mc, (k_mc - k_moc) / k_moc * 1e5, (k_mc - k_moc) / s_mc],
            ["cell chain vs ANL", "other", "other", k_moc, bench[0], (bench[0] - k_moc) / k_moc * 1e5, float("nan")],
            ["cell chain vs EIR", "other", "other", k_moc, bench[1], (bench[1] - k_moc) / k_moc * 1e5, float("nan")],
            ["row FD vs nodal", "same", "same", k_row_fd, k_nod, (k_nod - k_row_fd) / k_row_fd * 1e5, float("nan")],
            ["row diffusion vs MC", "same", "trans.", k_nod, k_row_mc, (k_row_mc - k_nod) / k_nod * 1e5,
             (k_row_mc - k_nod) / s_row_mc]]
    for row in rows:
        row[-1] = "-" if math.isnan(row[-1]) else f"{row[-1]:+.2f}"
    r.table(["comparison", "data", "eq.", "k A", "k B", "B-A pcm", "z"], rows,
            ["s", "s", "s", ".5f", ".5f", "+.0f", "s"])
    r.line("B-A pcm = (k B - k A)/k A x 1e5 (relative)")
    # one laboratory, one core, two element models (TECDOC-643 Vol. 3, G-1)
    r.line()
    r.line("ANL, safety benchmark (aluminium-block trap), LEU BOL: one thing changed")
    sep, hom = reg("hrr_control15.peaking_leu_separate"), reg("hrr_control15.peaking_leu_homogenized")
    rows = []
    for name, tab in (("separate regions (Table 9)", sep), ("homogenized (Table 9a)", hom)):
        k1, k2 = tab["None"][3], tab["CFE-1"][3]
        rows.append([name, k1, k2, drho(k1, k2) * 1e5])
    r.table(["element model", "k", "k, fresh CFE-1", "rise pcm"], rows, ["s", ".5f", ".5f", "+.0f"])
    r.kv("level: homogenized - separate, pcm", drho(rows[0][1], rows[1][1]) * 1e5, "+.0f")
    r.kv("rise: homogenized - separate, pcm", rows[1][3] - rows[0][3], "+.0f")
    # the two benchmark reports hold two cores: water trap, aluminium-block trap
    with open(f"{HERE}/../../research/ch15-montecarlo/results-k.txt", encoding="utf-8") as fh:
        res = {m.group(1): (float(m.group(2)), float(m.group(3))) for m in re.finditer(
            r"trap=(\w+) rods= .*?k = (\d\.\d+) \+- (\d\.\d+)", fh.read())}
    (kw, sw), (ka, sa) = res["w"], res["al"]
    r.kv("our MC, trap water -> Al block, pcm (2e7 hist. each)",
         f"{drho(kw, ka) * 1e5:+.0f} +- {math.hypot(sw / kw**2, sa / ka**2) * 1e5:.0f}")
    gr, mesh = reg("bench16.anl_groups_leu"), reg("bench16.anl_mesh_peaking_heu")
    r.kv("groups: k with 10, with 5, difference pcm",
         f"{gr['10']:.5f}, {gr['5']:.5f}, {drho(gr['10'], gr['5']) * 1e5:+.0f}")
    r.kv("mesh: HEU local peak at cell centres", ", ".join(f"{m}: {v[0]:.3f}" for m, v in mesh.items()))
    r.save("companion/ch16/expected/we6_codes.txt")
    write_csv("diagrams/data/ch16-codes.csv", ["lab", "fresh", "bol", "eol"],
              [[labs[i]] + [stats_[("leu", st)][i] for st in ("fresh", "bol", "eol")]
               for i in range(len(labs))])
    # mean k of each LEU state, drawn as a line in the figure ch16-codes
    write_csv("diagrams/data/ch16-codes-mean.csv", ["x", "fresh", "bol", "eol"],
              [[x] + [float(np.mean(stats_[("leu", st)])) for st in ("fresh", "bol", "eol")]
               for x in (0.5, len(labs) + 0.5)])


# ------------------------------------------------------------- we8_depletion
def depletion_inputs():
    days, steps = reg("ch16.depletion")
    p_el = reg("hrr.power") * 1e6 / 25.0         # MW -> W per element
    fr = p_el * reg("hrr.fissions_per_joule")
    xs = reg("hrr_lattice.xs3g_leu")[2]
    ratio = xs[0] / xs[1]
    n0 = reg("hrr.u235_per_standard") / 235.0439 * AVOGADRO
    return {"days": days, "steps": steps, "P_el": p_el, "F": fr, "ratio": ratio,
            "c": ratio * fr, "N0": n0, "sa": xs[0], "sf": xs[1]}


def out_depletion():
    d = depletion_inputs()
    T = d["days"] * 86400.0
    exact = model.depl_exact(d["N0"], d["c"], T)
    r = Report()
    r.line("WE 16-8: depletion coupling, one standard element at constant power")
    r.kv("element power", d["P_el"] / 1e6, ".3f", "MW")
    r.kv("fission rate", d["F"], ".4e", "1/s")
    r.kv("sigma_a/sigma_f U-235 (ANL thermal)", d["ratio"], ".5f")
    r.kv("U-235 removal rate c", d["c"], ".4e", "1/s")
    r.kv("U-235 atoms at start", d["N0"], ".4e")
    r.kv("period", d["days"], ".0f", "days")
    r.kv("exact N(T) = N0 - c T", exact, ".6e")
    r.kv("fraction of U-235 removed", 1 - exact / d["N0"], ".5f")
    r.kv("flux rise factor N0/N(T)", d["N0"] / exact, ".5f")
    rows = []
    prev = {"bos": None, "pc": None}
    for s in d["steps"]:
        nb = model.depl_bos(d["N0"], d["c"], T, s)
        npc = model.depl_pc(d["N0"], d["c"], T, s)
        eb, ep = (nb - exact) / exact, (npc - exact) / exact
        ob = (model.observed_order(abs(prev["bos"][1]), abs(eb), s / prev["bos"][0])
              if prev["bos"] else float("nan"))
        op = (model.observed_order(abs(prev["pc"][1]), abs(ep), s / prev["pc"][0])
              if prev["pc"] else float("nan"))
        prev = {"bos": (s, eb), "pc": (s, ep)}
        rows.append([s, d["days"] / s, eb, ob, ep, op])
    r.table(["steps", "dt d", "err BOS", "order", "err PC", "order"], rows,
            ["d", ".1f", "+.3e", ".2f", "+.3e", ".2f"])
    r.save("companion/ch16/expected/we8_depletion.txt")
    write_csv("diagrams/data/ch16-depletion.csv", ["steps", "bos", "pc"],
              [[row[0], abs(row[2]), abs(row[4])] for row in rows])


def main():
    out_mms()
    out_ce()
    out_codes()
    out_depletion()


if __name__ == "__main__":
    main()
