"""Chapter 17, the chapter's puzzle and the pictures drawn from computed data.

1. Three published trap fluxes of one benchmark core (ANL, EIR, CNEA;
   register groups hrr_anl and hrr_benchmark_labs, tag b): mean, scatter.
2. The error that the three share, from a calculation by another method:
   the book's Monte Carlo of the same core (register ch17.trap_monte_carlo,
   computed in research/ch17-montecarlo).
3. The chain from the mean trap flux to the Lu-177 activity with a budget
   of independent parts (register ch17.trap_budget, tag c): scatter of the
   three / sqrt(3), method factor, nuclear data (R_t of the slab), the
   conversion to the conventional flux, power; then the Lu-176 data of WE
   17-2 and the capture in Lu-177 (Chapter 25's teaching value, corrected).
4. CSV files of the figures that have no program of their own.
Output: expected/l_labs.txt, l_step.txt, l_montecarlo.txt, l_chain.txt, diagrams/data/ch17-*.csv."""
from __future__ import annotations

import math
import os

import numpy as np
from scipy import stats

import common as c
import model
import we2_lu177
from homayoun import data
from homayoun.chapters import load
from homayoun.report import ROOT, Report
from lessons_bc import write_csv

T95 = stats.norm.ppf(0.95)


def labs() -> dict:
    """Thermal flux of the trap centre and the mean over the fuel, axial
    averages at 10 MW, start of cycle (1/cm2/s)."""
    a = c.R("hrr_anl.flux_leu_bol")
    e = c.R("hrr_benchmark_labs.eir_flux_leu_bol")
    n = c.R("hrr_benchmark_labs.cnea_flux_leu_bol")
    return {"ANL": (a[3], a[5]), "EIR": (e[2], e[7]), "CNEA": (n[3], n[5])}


def spread(x) -> dict:
    x = np.asarray(x, float)
    s = x.std(ddof=1)
    return {"mean": x.mean(), "s": s, "rel": s / x.mean(),
            "rel_mean": s / x.mean() / math.sqrt(len(x)),
            "range": x.max() / x.min() - 1}


def burnup_step() -> dict:
    """Reactivity (pcm) of the LEU benchmark core at the start and the end of
    the cycle from seven laboratories (register bench16, tag b), and their
    difference: the level scatters, the step does not."""
    kb = np.array(c.R("bench16.keff_leu_bol"))
    ke = np.array(c.R("bench16.keff_leu_eol"), float)
    # EIR prints six digits elsewhere; four digits would round it to 1
    ke[c.R("bench16.labs").index("EIR")] = c.R("hrr_benchmark_labs.eir_be_leu_eol")[0]
    # whole pcm: the fourth decimal of k is worth 10 pcm
    rb, re_ = np.round(1e5 * (1 - 1 / kb)), np.round(1e5 * (1 - 1 / ke))
    return {"labs": c.R("bench16.labs"), "kb": kb, "ke": ke, "rb": rb,
            "re": re_, "step": rb - re_, "r": float(np.corrcoef(rb, re_)[0, 1])}


def monte_carlo() -> dict:
    """The book's own Monte Carlo of the benchmark core (register
    ch17.trap_monte_carlo, from research/ch17-montecarlo) against the
    published diffusion calculations: the same quantity each time."""
    mc = c.R("ch17.trap_monte_carlo")
    L = labs()
    centre = np.mean([v[1] for v in L.values()])
    ratio = np.mean([v[1] / v[0] for v in L.values()])
    tm = trap_means()
    pair = (tm["ANL"] + tm["CNEA"]) / 2      # EIR averages another region
    parts = {k: mc["u_" + k] for k in
             ("composition", "energy_per_fission", "statistics")}
    return {"mc": mc, "f_centre": mc["phi2_centre"] / centre, "pair": pair,
            "f_mean": mc["phi2_trap_mean"] / pair,
            "f_ratio": mc["centre_over_fuel"] / ratio, "ratio": ratio,
            "centre": centre, "parts": parts,
            "u_tested": math.sqrt(sum(v * v for v in parts.values()))}


def trap_means() -> dict:
    """Thermal flux averaged over the trap volume (1/cm2/s)."""
    return {"ANL": c.R("hrr_anl.flux_leu_bol")[4],
            "EIR": c.R("hrr_benchmark_labs.eir_flux_leu_bol")[5],
            "CNEA": c.R("hrr_benchmark_labs.cnea_flux_leu_bol")[4]}


def folded() -> dict:
    """Second way to the activity: the spectrum that the Monte Carlo counted
    in the middle of the trap (research/ch17-montecarlo/out, four runs, 40
    energy steps per decade) folded with the Lu-176 capture curve of the
    ENDF/B-VIII.0 resonance parameters (Chapter 6), and scaled to the mean
    over the trap. Uses neither the conversion factor nor the f of Chapter 6
    nor the published fluxes."""
    m6 = load(6, "model")
    res = load(6, "we3_hogdahl").inp.resonances("Lu-176")
    e = 10 ** (-5 + (np.arange(480) + 0.5) / 40)
    t_k = c.R("hrr.inlet_temperature") + 273.15
    sub = 10 ** (-5 + (np.arange(480)[:, None] + np.linspace(0.02, 0.98, 25)) / 40)
    sg = m6.doppler_capture(sub.ravel(), res["rows"], res["awr"], res["spin"],
                            t_k).reshape(sub.shape).mean(axis=1)
    sp = np.zeros(480)
    for run in ("base1", "base2", "base11", "base12"):
        path = os.path.join(ROOT, "research", "ch17-montecarlo", "out", run + ".txt")
        one, fis = np.zeros(480), 0.0
        for line in open(path, encoding="utf-8"):
            q = line.split()
            if q[0] == "sp":
                one[int(q[1])] = float(q[2])
            elif q[0] == "fu":
                fis += float(q[8])           # fissions in the fuel class
        sp += one / fis / 4
    th = e < 0.625
    ep = (e > 0.625) & (e < 5530.0)
    nv0 = (sp * np.sqrt(0.0253 / e))[th].sum()
    per_u = sp[ep].sum() / math.log(5530.0 / 0.625)
    mc = c.R("ch17.trap_monte_carlo")
    phi = mc["phi2_trap_mean"] * mc["nv0_over_phi2_thermal"]
    rate = phi * (sp * sg)[th].sum() / nv0 * model.BARN \
        + mc["epithermal_per_lethargy_mean"] * (sp * sg)[~th].sum() / per_u * model.BARN
    _, _, lam, t, atoms, _ = we2_lu177.inputs()
    act = [lam * atoms * model.lu177_per_atom(rate, lam, t, b) / 1e12
           for b in (0.0, sigma_burn() * model.BARN * phi)]
    s0 = float(m6.doppler_capture(np.array([0.0253]), res["rows"], res["awr"],
                                  res["spin"], t_k)[0])
    return {"phi": phi, "rate": rate, "A0": act[0], "A": act[1], "s0": s0}


def sigma_burn() -> float:
    """Capture cross section of Lu-177 (b), Chapter 25's teaching value."""
    return float(data.nuclear()["activation_ch25"]["sigma_lu177"]["value"])


def chain() -> dict:
    """Best value and budget of the Lu-177 activity (per mg Lu-176)."""
    lab = {k: v[1] for k, v in labs().items()}
    sp = spread(list(lab.values()))
    b = c.R("ch17.trap_budget")
    q = b["method_factor"]
    parts = {
        "scatter": sp["rel_mean"],
        "method": b["method_rel"],
        "data": math.sqrt(model.sandwich(c.sens_ratio_ext(), c.covariance_ext())),
        "conversion": b["conversion_rel"],
        "power": b["power_rel"],
    }
    uphi = math.sqrt(sum(v * v for v in parts.values()))
    x, u, lam, t, atoms, _ = we2_lu177.inputs()
    A0, _ = we2_lu177.activity(x, lam, t, atoms)
    fac = sp["mean"] / lab["ANL"] * q
    y = dict(x)
    y["phi"] = x["phi"] * fac
    Anc, w = we2_lu177.activity(y, lam, t, atoms)       # capture neglected
    burn = sigma_burn() * model.BARN * y["phi"]
    per_atom = model.lu177_per_atom(w, lam, t, burn)
    A = lam * atoms * per_atom
    Sw = model.lu177_dlnA_dlnr(w, lam + burn, t)        # to the rate omega
    Sb = model.lu177_dlnA_dlnburn(w, lam, t, burn)      # to the capture rate
    S = Sw + Sb                                         # to the flux, f kept
    th = y["g"] * y["s0"] / (y["g"] * y["s0"] + y["i0"] / y["f"])
    lu = {"g": Sw * th * u["g"], "sigma0": Sw * th * u["s0"],
          "I0 and f": Sw * (1 - th) * math.hypot(u["f"], u["i0"])}
    ulu = math.sqrt(sum(v * v for v in lu.values()))
    ucap = abs(Sb) * b["capture_rel"]
    uA = math.sqrt((S * uphi) ** 2 + ulu ** 2 + ucap ** 2)
    return {"lab": lab, "sp": sp, "q": q, "parts": parts, "uphi": uphi,
            "fac": fac, "A0": A0 / 1e12, "Anc": Anc / 1e12, "A": A / 1e12,
            "S": S, "Sw": Sw, "Sb": Sb, "th": th, "phi": y["phi"],
            "phi0": x["phi"], "w": w, "burn": burn, "lam": lam, "t": t,
            "atoms": atoms, "per_atom": per_atom, "ulu": ulu, "lu": lu,
            "ucap": ucap, "uA": uA,
            "sig_eff": w / y["phi"] / model.BARN}


def sampled(n: int = 400000) -> dict:
    """The whole chain by sampling (lognormal factors), the check of the
    linear rule for the final answer."""
    d = chain()
    b = c.R("ch17.trap_budget")
    x, u, lam, t, atoms, _ = we2_lu177.inputs()
    rng = np.random.default_rng(c.R("ch17.sampling")["seed"] + 17)

    def f(rel):
        mu, s = model.lognormal_params(1.0, rel)
        return np.exp(mu + s * rng.standard_normal(n))
    phi = d["phi"] * f(d["uphi"])
    w = phi * (x["g"] * f(u["g"]) * x["s0"] * f(u["s0"])
               + x["i0"] * f(u["i0"]) / (x["f"] * f(u["f"]))) * model.BARN
    loss = lam + phi * sigma_burn() * model.BARN * f(b["capture_rel"])
    A = lam * atoms * w / (loss - w) * (np.exp(-w * t) - np.exp(-loss * t)) / 1e12
    return {"mean": A.mean(), "u": A.std() / d["A"], "q": np.quantile(A, [0.025, 0.05, 0.975])}


def main():
    r = Report()
    r.line("three published calculations of one core (10 MW, start of cycle):")
    L = labs()
    r.table(["lab", "fuel mean", "trap centre", "ratio"],
            [[k, v[0], v[1], v[1] / v[0]] for k, v in L.items()],
            ["s", ".4e", ".4e", ".3f"])
    for name, col in (("trap-centre flux", [v[1] for v in L.values()]),
                      ("ratio centre/fuel", [v[1] / v[0] for v in L.values()])):
        s = spread(col)
        r.kv(f"{name}: mean, sd", f"{s['mean']:.4g}  {s['s']:.3g}")
        r.kv("  sd, sd/sqrt(3), max/min - 1 (%)",
             f"{100 * s['rel']:.2f}  {100 * s['rel_mean']:.2f}  {100 * s['range']:.2f}")
    r.save("companion/ch17/expected/l_labs.txt")

    q = burnup_step()
    r = Report()
    r.line("benchmark core (LEU), reactivity 1 - 1/k in pcm, seven laboratories:")
    r.table(["lab", "k BOL", "k EOL", "rho BOL", "rho EOL", "step"],
            [[q["labs"][i], q["kb"][i], q["ke"][i], q["rb"][i], q["re"][i],
              q["step"][i]] for i in range(len(q["kb"]))],
            ["s", ".4f", ".4f", ".0f", ".0f", ".0f"])
    sd = [float(np.std(q[n], ddof=1)) for n in ("rb", "re", "step")]
    r.kv("mean (pcm): BOL, EOL, step",
         "  ".join(f"{np.mean(q[n]):.0f}" for n in ("rb", "re", "step")))
    r.kv("sample sd (pcm): BOL, EOL, step", "  ".join(f"{v:.0f}" for v in sd))
    r.kv("range (pcm): BOL, EOL, step",
         "  ".join(f"{np.ptp(q[n]):.0f}" for n in ("rb", "re", "step")))
    r.kv("sample correlation of BOL and EOL", q["r"], ".4f")
    r.kv("sd of the step if independent (pcm)", math.hypot(sd[0], sd[1]), ".0f")
    r.save("companion/ch17/expected/l_step.txt")
    write_csv("diagrams/data/ch17-step.csv", ["y", "bol", "eol", "dx"],
              [[i + 1, q["rb"][i], q["re"][i], q["re"][i] - q["rb"][i]]
               for i in range(len(q["kb"]))])

    g = monte_carlo()
    mc = g["mc"]
    r = Report()
    r.line("the book's Monte Carlo of the same core (research/ch17-montecarlo):")
    r.kv("phi2 centre of the trap, statistical error",
         f"{mc['phi2_centre']:.4e}  {mc['phi2_centre_unc']:.1e}")
    r.kv("mean of the three published centres", g["centre"], ".4e")
    r.kv("factor, centre", g["f_centre"], ".4f")
    r.kv("phi2 mean over the trap, statistical error",
         f"{mc['phi2_trap_mean']:.4e}  {mc['phi2_trap_mean_unc']:.1e}")
    r.kv("mean of ANL and CNEA, trap mean", g["pair"], ".4e")
    r.kv("factor, trap mean", g["f_mean"], ".4f")
    tm, L3 = trap_means(), labs()
    r.kv("centre / trap mean: ANL, EIR, CNEA",
         "  ".join(f"{L3[k][1] / tm[k]:.3f}" for k in ("ANL", "EIR", "CNEA")))
    r.kv("centre (2 x 2 cm) / trap mean, Monte Carlo", mc["square_over_trap_mean"], ".3f")
    r.kv("ratio centre/fuel: Monte Carlo, mean of three, factor",
         f"{mc['centre_over_fuel']:.3f}  {g['ratio']:.3f}  {g['f_ratio']:.4f}")
    r.line("parts of the uncertainty of the factor (%):")
    for k, v in g["parts"].items():
        r.kv("  " + k, 100 * v, ".1f")
    r.kv("together (%), taken (%)",
         f"{100 * g['u_tested']:.2f}  {100 * c.R('ch17.trap_budget')['method_rel']:.1f}")
    r.kv("n v0 / phi2 of the trap mean: thermal, all energies",
         f"{mc['nv0_over_phi2_thermal']:.4f}  {mc['nv0_over_phi2_all']:.4f}")
    r.save("companion/ch17/expected/l_montecarlo.txt")

    d = chain()
    r = Report()
    r.kv("mean of three / ANL", d["sp"]["mean"] / d["lab"]["ANL"], ".4f")
    r.kv("method factor (Monte Carlo)", d["q"], ".2f")
    r.kv("flux factor on the WE 17-2 flux", d["fac"], ".4f")
    r.kv("phi_th before, after (1/cm2/s)", f"{d['phi0']:.4e}  {d['phi']:.4e}")
    r.line("parts of the flux uncertainty (%):")
    for k, v in d["parts"].items():
        r.kv("  " + k, 100 * v, ".3f")
    r.kv("u(flux) (%)", 100 * d["uphi"], ".3f")
    r.line("the activity step by step:")
    r.kv("effective cross section of Lu-176 (b)", d["sig_eff"], ".1f")
    r.kv("omega, capture rate per Lu-176 atom (1/s)", d["w"], ".4e")
    r.kv("sigma_b phi, capture rate per Lu-177 atom (1/s)", d["burn"], ".4e")
    r.kv("lambda, Lambda = lambda + sigma_b phi (1/s)",
         f"{d['lam']:.4e}  {d['lam'] + d['burn']:.4e}")
    r.kv("omega t, Lambda t", f"{d['w'] * d['t']:.4f}  {(d['lam'] + d['burn']) * d['t']:.4f}")
    r.kv("Lu-177 per initial Lu-176 atom", d["per_atom"], ".4f")
    r.kv("Lu-176 atoms in 1 mg", d["atoms"], ".4e")
    r.kv("A without capture in Lu-177 (TBq/mg)", d["Anc"], ".4f")
    r.kv("effect of the capture (%)", 100 * (d["A"] / d["Anc"] - 1), "+.2f")
    r.kv("A before, after (TBq/mg)", f"{d['A0']:.4f}  {d['A']:.4f}")
    r.kv("S of A to omega, to sigma_b phi", f"{d['Sw']:.4f}  {d['Sb']:+.4f}")
    r.kv("S of A to the flux (after)", d["S"], ".4f")
    r.kv("S u(flux) (%)", 100 * d["S"] * d["uphi"], ".3f")
    for k, v in d["lu"].items():
        r.kv(f"  Lu data: {k} (%)", 100 * v, ".3f")
    r.kv("Lu data together (%)", 100 * d["ulu"], ".3f")
    r.kv("capture in Lu-177 (%)", 100 * d["ucap"], ".3f")
    r.kv("u(A) (%), u(A) (TBq/mg)", f"{100 * d['uA']:.3f}  {d['A'] * d['uA']:.4f}")
    r.kv("A (1 - 1.645 u) (TBq/mg)", d["A"] * (1 - T95 * d["uA"]), ".4f")
    r.kv("A -+ 1.96 u (TBq/mg)",
         f"{d['A'] * (1 - 1.96 * d['uA']):.4f}  {d['A'] * (1 + 1.96 * d['uA']):.4f}")
    z = (d["A0"] / d["A"] - 1) / d["uA"]
    r.kv("first guess above the best value (u)", z, ".2f")
    tot = d["uA"] ** 2
    r.line("share of the variance of A:")
    for k, v in d["parts"].items():
        r.kv("  " + k, (d["S"] * v) ** 2 / tot, ".3f")
    r.kv("  lutetium data", d["ulu"] ** 2 / tot, ".3f")
    r.kv("  capture in Lu-177", d["ucap"] ** 2 / tot, ".3f")
    same = 1 - (d["S"] * d["parts"]["power"]) ** 2 / tot
    r.kv("the same every month (all but the power)", same, ".3f")
    r.line("what would make u(A) smaller (%):")
    for name, cut in (("ten more sheets, scatter 4.4/sqrt(13)",
                       {"scatter": d["sp"]["rel"] / math.sqrt(13)}),
                      ("no scatter at all", {"scatter": 0.0}),
                      ("method factor known exactly", {"method": 0.0})):
        p = {**d["parts"], **cut}
        uf = math.sqrt(sum(v * v for v in p.values()))
        r.kv("  " + name, 100 * math.sqrt((d["S"] * uf) ** 2 + d["ulu"] ** 2
                                          + d["ucap"] ** 2), ".2f")
    r.kv("  lutetium data half as uncertain",
         100 * math.sqrt(tot - 0.75 * d["ulu"] ** 2), ".2f")
    r.line("checks:")
    s = sampled()
    r.kv("sampling, 400000: mean, u (%)", f"{s['mean']:.4f}  {100 * s['u']:.3f}")
    r.kv("sampling: 2.5, 5, 97.5 % quantiles",
         "  ".join(f"{v:.4f}" for v in s["q"]))
    k = folded()
    r.kv("Monte Carlo spectrum x ENDF/B-VIII.0: A without, with",
         f"{k['A0']:.4f}  {k['A']:.4f}")
    r.kv("  sigma_0 of that curve (b), n v0 of the trap mean",
         f"{k['s0']:.0f}  {k['phi']:.4e}")
    z0 = we2_lu177.solve()
    r.kv("WE 17-2 with 10 % flux: u(A) (%)",
         100 * math.sqrt(model.sandwich(z0[8], z0[9])), ".3f")
    r.save("companion/ch17/expected/l_chain.txt")
    # bars of the two budget pictures, in the order in which they are drawn
    write_csv("diagrams/data/ch17-chain.csv", ["i", "u"],
              [[q + 1, 100 * v] for q, v in enumerate(
                  [abs(d["S"]) * v for v in d["parts"].values()]
                  + [d["ulu"], d["ucap"], d["uA"]])])

    figures(d)


def figures(d):
    # centre flux and ratio centre/fuel: diffusion calculations and Monte Carlo
    m, L = monte_carlo(), labs()
    write_csv("diagrams/data/ch17-method.csv", ["y", "flux", "ratio"],
              [[4 - q, L[n][1] / 1e14, L[n][1] / L[n][0]]
               for q, n in enumerate(("ANL", "EIR", "CNEA"))]
              + [[1, m["mc"]["phi2_centre"] / 1e14, m["mc"]["centre_over_fuel"]]])
    write_csv("diagrams/data/ch17-method-mean.csv", ["y", "flux", "ratio"],
              [[y, m["centre"] / 1e14, m["ratio"]] for y in (0.5, 4.5)])
    # activity against flux, both relative to the base point
    x, u, lam, t, atoms, _ = we2_lu177.inputs()
    A0, w0 = we2_lu177.activity(x, lam, t, atoms)
    S = model.lu177_dlnA_dlnr(w0, lam, t)
    rows = []
    for e in np.linspace(0.0, 3.0, 61):
        A = we2_lu177.activity({**x, "phi": x["phi"] * max(e, 1e-9)}, lam, t, atoms)[0]
        rows.append([e, A / A0, 1 + S * (e - 1), e])
    write_csv("diagrams/data/ch17-lucurve.csv", ["x", "A", "tangent", "prop"], rows)
    # correlated cloud from independent numbers, r = 0.9 (Sigma_12 pair)
    rng = np.random.default_rng(1707)
    z = rng.standard_normal((160, 2))
    L = model.cholesky_2x2(1.0, 0.9, 1.0)
    y = z @ L.T
    write_csv("diagrams/data/ch17-cloud.csv", ["z1", "z2", "x1", "x2"],
              [[*a, *b] for a, b in zip(z, y)])
    # correlation matrix of the twelve constants, for the table picture
    sd, P = model.corr_from_cov(c.covariance())
    write_csv("diagrams/data/ch17-corr.csv", ["i", "j", "r"],
              [[i + 1, j + 1, P[i, j]] for i in range(c.NP) for j in range(c.NP)])
    # contributions |S u| to k and to R, with the variance shares
    C = c.covariance_ext()
    for nm, Sv in (("sk", c.sens_k_ext()), ("sr", c.sens_ratio_ext())):
        uu = np.sqrt(np.diag(C))
        tot = model.sandwich(Sv, C)
        sh = Sv * (C @ Sv) / tot
        write_csv(f"diagrams/data/ch17-{nm}.csv", ["i", "S", "Su", "share"],
                  [[i + 1, Sv[i], 100 * Sv[i] * uu[i], sh[i]] for i in range(c.NP_EXT)])
    # two views of one sample (normal draws of the thirteen inputs): the
    # response against one input, 250 points
    st = c.R("ch17.sampling")
    rng = np.random.default_rng(st["seed"])
    F = model.sample_normal(np.ones(c.NP), c.covariance(), 250, rng)
    nu = c.nubar_weight_factors(F, "normal", st["seed"] + 3)
    dR = (F - 1) @ c.sens_ratio_ext()[:12] + (nu - 1)
    j = c.LABELS.index("fuel S12")
    write_csv("diagrams/data/ch17-rank.csv", ["s12", "d2", "dR"],
              [[100 * (F[n, j] - 1), 100 * (F[n, c.LABELS.index("water D2")] - 1),
                100 * dR[n]] for n in range(len(F))])
    # prior, measurement, posterior of the scalar adjustment (S12, E2)
    up, s, v, dev = 1.5811, -0.7438, 2.0, -3.0
    g = [(0.0, up)]
    g.append((dev / s, abs(v / s)))
    W = 1 / up ** 2 + (s / v) ** 2
    m = (dev * s / v ** 2) / W
    g.append((m, 1 / math.sqrt(W)))
    write_csv("diagrams/data/ch17-adjust.csv", ["x", "prior", "meas", "post"],
              [[xx] + [float(stats.norm.pdf(xx, a, b)) for a, b in g]
               for xx in np.linspace(-6, 12, 181)])
    # posterior uncertainty against representativity for three measurements
    uE = 0.921
    write_csv("diagrams/data/ch17-represent.csv", ["r", "v0", "v1", "v2"],
              [[r] + [math.sqrt(1 - r * r * uE ** 2 / (uE ** 2 + vv ** 2))
                      for vv in (0.0, 0.5, 1.5)] for r in np.linspace(0, 1, 101)])
    # change and uncertainty of the thirteen inputs after both experiments
    ex = c.R("ch17.experiments")
    import lessons_g
    Sx = lessons_g.sensitivities()[0]
    xp, Cp, _, _ = model.gls_update(
        np.zeros(c.NP_EXT), C, np.vstack([Sx["E1"], Sx["E2"]]),
        np.diag([ex["E1_unc"] ** 2, ex["E2_unc"] ** 2]),
        np.array([ex["E1_dev"], ex["E2_dev"]]))
    write_csv("diagrams/data/ch17-gls.csv", ["i", "dx", "u0", "u1"],
              [[q + 1, 100 * xp[q], 100 * math.sqrt(C[q, q]),
                100 * math.sqrt(Cp[q, q])] for q in range(c.NP_EXT)])
    # density of the m-th smallest of N runs, from the reference sample of
    # WE 17-7: P(bound <= x) is the confidence formula with F(x) for 1 - gamma
    import we7_bepu
    ref = np.sort(we7_bepu.reference(we7_bepu.onb_inputs()))
    xs = np.arange(5.0, 46.0, 1.0)
    F0 = np.searchsorted(ref, xs) / len(ref)
    cdf = {(N, m): np.array([model.coverage_conf(N, 1 - q, m) if q < 1 else 1.0
                             for q in F0]) for N, m in ((59, 1), (93, 2), (124, 3))}
    write_csv("diagrams/data/ch17-bounds.csv", ["x", "n59", "n93", "n124"],
              [[(xs[q] + xs[q + 1]) / 2] + [float(v[q + 1] - v[q]) for v in cdf.values()]
               for q in range(len(xs) - 1)])
    # density of a normal population for the tolerance picture
    write_csv("diagrams/data/ch17-normal.csv", ["z", "pdf"],
              [[zz, float(stats.norm.pdf(zz))] for zz in np.linspace(-4, 4, 161)])


if __name__ == "__main__":
    main()
