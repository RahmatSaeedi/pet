"""Lessons sec-ch14-g-batches, sec-ch14-g-hrr and sec-ch14-g-shuffle.

(1) Linear fit of the ANL k_inf(B) table over 5-50 % (A-262), the core
    non-leakage factor P_NL from the ANL BOL keff and the BOL burnup map
    (k form of the linear reactivity model), the single-batch burnup B1 and
    the N-batch cycle and discharge burnups (eq-ch14-bc, eq-ch14-bd).
(2) The HRR cycle: energy and full-power days of the benchmark 5 % step,
    the reactivity swing BOL -> EOL (ANL, rods withdrawn), its slope per
    full-power day, cycles per year with the teaching outage (A-263), and
    the excess reactivity over two cycles with the startup xenon and the
    samarium of the outage (plot data).
(3) Importance-weighted cycle burnup (A-273) for three-batch in-out and
    out-in patterns, and a power-share proxy for the peak at BOC.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import data, model
from homayoun.report import Report, write_csv
from l_coreworth import W_CORE
from l_burnup import energy_inputs, units_table


# [start: lrm]
def lrm_k_form():
    """k_inf ~ k0 - a B on 5-50 %; P_NL from the ANL BOL core; B1."""
    b, k = c.kinf_table()
    k0, slope, res = model.linear_fit(b[1:], k[1:])
    a = -slope                                     # per % burnup
    core = c.bol_core()
    kin_bol = np.mean([c.kinf_of_b(x[0]) for x in core])
    p_nl = c.anl_keff("bol") / kin_bol
    b1 = model.lrm_single_batch(k0, a, p_nl)
    return dict(k0=k0, a=a, res=res, kin_bol=kin_bol, p_nl=p_nl, b1=b1)
# [end: lrm]


def batches(l: dict, days_per_pct: float, n_max: int = 10):
    rows = []
    for n in range(1, n_max + 1):
        bc = model.lrm_cycle_burnup(l["b1"], n)
        bd = model.lrm_discharge(l["b1"], n)
        rows.append([n, bc, bd, bc * days_per_pct, c.equivalent_elements() / n])
    return rows


def hrr_cycle(e: dict, u: dict) -> dict:
    rb, re = model.rho(c.anl_keff("bol")), model.rho(c.anl_keff("eol"))
    fpd = u["step_fpd"]
    slope = (rb - re) / fpd
    outage = float(c.reg14("operating_pattern")["outage_d"])
    per_year = 365.25 / (fpd + outage)
    return dict(rb=rb, re=re, fpd=fpd, slope=slope, outage=outage,
                per_year=per_year, fpd_year=per_year * fpd,
                cf=fpd / (fpd + outage),
                mwd_year=per_year * u["step_mwd"],
                days_per_pct=u["step_fpd"] / u["step"])


def excess_history(cyc: dict, n_cycles: int = 2, dt_h: float = 2.0,
                   scale: float = 1.0):
    """Excess reactivity (pcm) over n cycles: linear burnup loss, the xenon
    deficit after each startup from a clean core, the samarium left by the
    outage; zero power during the outage (xenon decays, samarium grows)."""
    xe, sm = c.xenon(), c.samarium()
    phi = c.anl_flux("bol")[2]
    fiss = 1.0                                     # worth ratios only
    i_eq, x_eq = xe.equilibrium(fiss, phi)
    p_eq, s_eq = sm.equilibrium(fiss, phi)
    nu = c.nu_u235()
    rho_x_eq = model.worth_equilibrium(xe.gp + xe.gx, nu, phi,
                                       model.phi_x(xe.lx, xe.sx))
    rho_s_eq = -sm.gp / nu
    rho_x_eq, rho_s_eq = scale * rho_x_eq, scale * rho_s_eq
    t_all, rho_all, state = [], [], "run"
    i0 = x0 = 0.0
    p0, s0 = p_eq, s_eq                            # samarium at equilibrium
    t0, burn_h = 0.0, 0.0
    for _ in range(n_cycles):
        for on, dur_d in ((True, cyc["fpd"]), (False, cyc["outage"])):
            tt = np.arange(0.0, dur_d * 24 + 1e-9, dt_h) * model.HOUR
            f_, ph = (fiss, phi) if on else (0.0, 0.0)
            ii, xx = xe.step(i0, x0, f_, ph, tt)
            pp, ss = sm.step(p0, s0, f_, ph, tt)
            for k in range(len(tt)):
                bh = burn_h + (tt[k] / model.HOUR if on else 0.0)
                r = cyc["rb"] - cyc["slope"] * bh / 24.0
                r += rho_x_eq * (xx[k] / x_eq - 1.0) + rho_s_eq * (ss[k] / s_eq - 1.0)
                t_all.append((t0 + tt[k]) / model.DAY)
                rho_all.append(r if on else float("nan"))
            i0, x0, p0, s0 = float(ii[-1]), float(xx[-1]), float(pp[-1]), float(ss[-1])
            if on:
                burn_h += dur_d * 24
            t0 += dur_d * model.DAY
        burn_h = 0.0                               # refuelled: back to BOL
    return np.array(t_all), np.array(rho_all), rho_x_eq, rho_s_eq


def shuffle(l: dict, days_per_pct: float):
    w = c.reg14("importance_weights")
    pats = {"equal": [1.0, 1.0, 1.0],
            "in-out": [w["high"], w["mid"], w["low"]],
            "out-in": [w["low"], w["mid"], w["high"]]}
    out = {}
    for name, ws in pats.items():
        bc = model.lrm_cycle_weighted(l["b1"], ws)
        # BOC burnups of the three batches (0, Bc, 2Bc); power share proxy:
        # w_i x (1 - B_i/100) relative to the core mean
        b_boc = [0.0, bc, 2 * bc]
        p = [wi * (1 - bi / 100) for wi, bi in zip(ws, b_boc)]
        peak = max(p) / np.mean(p)
        out[name] = dict(w=ws, bc=bc, days=bc * days_per_pct,
                         bd=3 * bc, peak=peak)
    return out


def main():
    e = energy_inputs()
    u = units_table(e)
    l = lrm_k_form()
    cyc = hrr_cycle(e, u)

    r = Report()
    r.line("Linear reactivity model in the k form (ANL k_inf table, 5-50 %)")
    r.kv("k0 (intercept of the fit)", l["k0"], ".5f")
    r.kv("a (loss of k_inf per % burnup)", l["a"], ".6f")
    r.kv("max |residual| of the fit", l["res"], ".5f")
    r.kv("<k_inf> of the BOL map (25 elements)", l["kin_bol"], ".5f")
    r.kv("ANL keff BOL", c.anl_keff("bol"), ".5f")
    r.kv("P_NL = keff/<k_inf>", l["p_nl"], ".5f")
    r.kv("1/P_NL (k_inf needed for keff 1)", 1 / l["p_nl"], ".5f")
    r.kv("single-batch burnup B1", l["b1"], ".2f", "%")
    r.kv("core days per % burnup (10 MW)", cyc["days_per_pct"], ".4f", "d")
    r.line()
    r.table(["N", "Bc %", "Bd %", "cycle FPD", "elements/cycle"],
            batches(l, cyc["days_per_pct"]), ["d", ".2f", ".2f", ".1f", ".2f"])
    r.kv("limit N -> infinity: Bd = 2 B1", 2 * l["b1"], ".2f", "%")
    r.save("companion/ch14/expected/l_batches.txt")
    write_csv("diagrams/data/ch14-batches.csv", ["n", "bc", "bd"],
              [[x[0], x[1], x[2]] for x in batches(l, cyc["days_per_pct"], 20)])

    r = Report()
    r.line("The HRR cycle (benchmark 5 % step, ANL keff rods withdrawn)")
    r.kv("energy per cycle", u["step_mwd"], ".1f", "MWd")
    r.kv("full-power days per cycle", cyc["fpd"], ".2f", "d")
    r.kv("rho BOL, rho EOL (ANL)", f"{1e5 * cyc['rb']:.0f}, {1e5 * cyc['re']:.0f}",
         "", "pcm")
    r.kv("swing over the cycle", 1e5 * (cyc["rb"] - cyc["re"]), ".0f", "pcm")
    r.kv("mean loss per full-power day", 1e5 * cyc["slope"], ".1f", "pcm/d")
    r.kv("  in dollars (ANL 0.007275)", cyc["slope"] / 0.007275, ".4f", "$/d")
    r.kv("teaching outage between cycles", cyc["outage"], ".0f", "d")
    r.kv("cycles per year", cyc["per_year"], ".3f")
    r.kv("full-power days per year", cyc["fpd_year"], ".1f", "d")
    r.kv("time fraction at power", cyc["cf"], ".4f")
    r.kv("energy per year", cyc["mwd_year"], ".0f", "MWd")
    t, rho, rxe, rsm = excess_history(cyc)
    r.kv("equilibrium Xe, Sm worth (one group)", f"{1e5 * rxe:.0f}, {1e5 * rsm:.0f}",
         "", "pcm")
    ok = ~np.isnan(rho)
    r.kv("excess at clean startup (no Xe)", 1e5 * rho[ok][0], ".0f", "pcm")
    k_end = np.where(ok)[0]
    half = int(np.searchsorted(t, cyc["fpd"] + cyc["outage"] - 1e-9))
    first = k_end[k_end < half]
    r.kv("excess 2 d after the first startup",
         1e5 * float(np.interp(2.0, t[first], rho[first])), ".0f", "pcm")
    r.kv("excess at the end of cycle 1", 1e5 * rho[first][-1], ".0f", "pcm")
    second = k_end[k_end >= half]
    r.kv("excess at the restart of cycle 2", 1e5 * rho[second][0], ".0f", "pcm")
    # the same history with the worth of the two poisons in the core
    _, core, cxe, csm = excess_history(cyc, scale=W_CORE)
    r.line()
    r.line(f"With the worth in the core ({W_CORE} x the one-group worth)")
    r.kv("core worth: equilibrium Xe, Sm", f"{1e5 * cxe:.0f}, {1e5 * csm:.0f}",
         "", "pcm")
    r.kv("core worth: excess at clean startup", 1e5 * core[ok][0], ".0f", "pcm")
    r.kv("core worth: excess 2 d after it",
         1e5 * float(np.interp(2.0, t[first], core[first])), ".0f", "pcm")
    r.kv("core worth: excess at the restart of cycle 2",
         1e5 * core[second][0], ".0f", "pcm")
    r.save("companion/ch14/expected/l_hrr_cycle.txt")
    burn = np.where(t < cyc["fpd"] + cyc["outage"] - 1e-9, t,
                    t - cyc["fpd"] - cyc["outage"])
    line = 1e5 * (cyc["rb"] - cyc["slope"] * burn)
    write_csv("diagrams/data/ch14-cycle.csv",
              ["t_d", "rho_pcm", "core_pcm", "line_pcm"],
              [[a, 1e5 * b, 1e5 * d, g] for a, b, d, g in zip(t, rho, core, line)
               if b == b])

    s = shuffle(l, cyc["days_per_pct"])
    r = Report()
    r.line("Three-batch core with teaching importance weights")
    r.kv("single-batch burnup B1", l["b1"], ".2f", "%")
    r.table(["pattern", "w1 w2 w3", "Bc %", "cycle FPD", "Bd %", "peak/mean"],
            [[k, " ".join(f"{x:.1f}" for x in v["w"]), v["bc"], v["days"],
              v["bd"], v["peak"]] for k, v in s.items()],
            ["s", "s", ".2f", ".1f", ".2f", ".3f"])
    r.line("w_i: weight of the position of the batch in its i-th cycle")
    r.line("peak/mean: w_i (1 - B_i/100) at BOC over its mean (proxy)")
    r.save("companion/ch14/expected/l_shuffle.txt")


if __name__ == "__main__":
    main()
