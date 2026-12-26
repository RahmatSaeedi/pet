"""WE 4-6 (A/M): the total Mo-99 -> Tc-99m feeding fraction derived from the
ENSDF level scheme, which prints only the direct beta feeding, and then
compared with an evaluation that does print the total (DDEP/LNHB).

Data: data/nuclear.d/ch04.yml (beta feedings and placed gamma transitions
of the Mo-99 decay, ENSDF via LiveChart). A transition carries I(1 + alpha)
decays per 100 Mo-99 decays: photons plus conversion electrons.
"""
from __future__ import annotations

import inputs
from inputs import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    beta, bunc, gam, gunc, target = inputs.mo99_scheme()
    est = model.feeding_estimates(beta, gam, target)
    into = sorted((g for g in gam if round(g.to, 3) == round(target, 3)),
                  key=lambda g: -g.flow)
    reach = {lv: model.reach_probability(lv, target, gam) for lv, _ in beta}
    mean, sd = model.feeding_mc(beta, bunc, gam, gunc, target, n=4000)
    return beta, gam, target, est, into, reach, mean, sd
# [end: solve]


def ground_floor(gam, target):
    """Per 100 decays: all that reaches the 140.5 keV level or the ground
    state without passing Tc-99m (the outflows of level 181.1 are in it)."""
    return sum(g.flow for g in gam if g.frm > target and g.to < target - 1.0)


def checks(beta, gam, target):
    """The balance of two levels, the fourth count, and what they become with
    the conversion coefficient that DDEP adopts for the 40.6 keV transition."""
    ddep = data.nuclear()["level_schemes"]["Mo-99"]["ddep_comparison"]
    alpha = float(ddep["alpha_total_40p6_keV"]["value"])
    gam_d = [model.Gamma(g.e, g.i, g.frm, g.to,
                         alpha if abs(g.e - 40.583) < 0.01 else g.alpha)
             for g in gam]
    out = lambda gs, lv: sum(g.flow for g in gs if abs(g.frm - lv) < 1e-2)  # noqa: E731
    into = lambda gs, lv: sum(g.flow for g in gs if abs(g.to - lv) < 1e-2)  # noqa: E731
    o920 = out(gam, 920.637)
    beta2 = [(lv, o920 if abs(lv - 920.637) < 1e-2 else b) for lv, b in beta]
    return dict(ddep=ddep, alpha=alpha, in181=into(gam, 181.0939),
                out181=out(gam, 181.0939), out181_d=out(gam_d, 181.0939),
                out920=o920, balanced=model.feeding_estimates(beta2, gam, target),
                ddep_est=model.feeding_estimates(beta, gam_d, target),
                fourth=100.0 - ground_floor(gam, target),
                fourth_d=100.0 - ground_floor(gam_d, target))


def main():
    beta, gam, target, est, into, reach, mean, sd = solve()
    r = Report()
    r.kv("target level (Tc-99m)", target, ".4f", "keV")
    r.kv("sum of beta feedings", est["beta_total"], ".2f", "%")
    r.kv("direct beta feeding of the target", est["direct"], ".1f", "%")
    r.line()
    r.line("Transitions that end on the target level:")
    r.table(["E_gamma keV", "from keV", "I %", "alpha", "I(1+alpha) %"],
            [[g.e, g.frm, g.i, g.alpha, g.flow] for g in into],
            [".3f", ".3f", ".5f", ".2e", ".5f"])
    r.line()
    r.line("Beta-fed levels and the probability of reaching the target:")
    r.table(["level keV", "beta %", "P(reach)", "contribution %"],
            [[lv, b, reach[lv], b * reach[lv]] for lv, b in beta],
            [".3f", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("estimate 1: inflow", est["inflow"], ".2f", "%")
    r.kv("estimate 2: bypass", est["bypass"], ".2f", "%")
    r.kv("estimate 3: path by path", est["propagated"], ".2f", "%")
    r.kv("scaled to beta sum 100: 1, 2, 3",
         f"{est['inflow_norm']:.2f}, {est['bypass_norm']:.2f}, "
         f"{est['propagated_norm']:.2f}", unit="%")
    r.kv("Monte Carlo mean, scaled estimate 3", mean, ".2f", "%")
    r.kv("Monte Carlo standard deviation", sd, ".2f", "%")
    c = checks(beta, gam, target)
    r.line()
    r.line("Where the spread of the three comes from: level 920.6")
    r.kv("level 920.6: in (beta), out", f"16.40, {c['out920']:.2f}")
    e = c["balanced"]
    r.kv("with 16.57 in place of 16.40: 1, 2, 3",
         f"{e['inflow_norm']:.2f}, {e['bypass_norm']:.2f}, "
         f"{e['propagated_norm']:.2f}", unit="%")
    r.line()
    r.line("Fourth count, from the ground floor: 100 minus all that arrives")
    r.line("below Tc-99m without passing it (level 181.1 counts here)")
    r.kv("level 181.1: in, out", f"{c['in181']:.2f}, {c['out181']:.2f}")
    r.kv("estimate 4", c["fourth"], ".2f", "%")
    r.line()
    r.line("DDEP/LNHB evaluation of Mo-99 (comparison, read 2026-12-11)")
    d = c["ddep"]
    r.kv("total feeding, tables file",
         f"{d['feed_total']['value']:.3f}({d['feed_total']['unc'] * 1e3:.0f})")
    r.kv("total feeding, comments file",
         f"{d['feed_total_pct_comments']['value']:.2f}"
         f"({d['feed_total_pct_comments']['unc'] * 100:.0f})", unit="%")
    r.kv("its alpha for the 40.6 keV transition", c["alpha"], ".2f")
    r.kv("level 181.1 out, with that alpha", c["out181_d"], ".2f")
    r.kv("estimate 4, with that alpha", c["fourth_d"], ".2f", "%")
    e = c["ddep_est"]
    r.kv("estimates 1, 2, 3, with that alpha (no change)",
         f"{e['inflow_norm']:.2f}, {e['bypass_norm']:.2f}, "
         f"{e['propagated_norm']:.2f}", unit="%")
    r.save("companion/ch04/expected/we6_feeding.txt")


if __name__ == "__main__":
    main()
