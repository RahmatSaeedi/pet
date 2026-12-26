"""DS-II task 4: kinetics parameters and reactivity feedback.

Owner chapters (called by name):
  Ch 12 deliverables.solve (beta_eff, Lambda, delays, inhour unit, periods),
        common.hrr and model.one_group_lambda / stable_period;
  Ch 13 coeff_tables.solve (ANL water-temperature, density and Doppler
        coefficients) and power_coeff.solve (power defect, coefficient);
  Ch 11 / Ch 13 printed outputs: worth of the tellurium teaching target.
New arithmetic: the small-reactivity period estimate set beside the inhour root,
the final-state power change per pcm and per target, the feedback in $.

Writes expected/ds2_kinetics.txt.
"""
from __future__ import annotations

from ds2_lib import R, Report, load, read_row

BETA = R("hrr.beta_eff")


# [start: kinetics]
def kinetics():
    d = dict(load(12, "deliverables").solve())     # Chapter 12 owns these
    kin = load(12, "common").hrr()
    m12 = load(12, "model")
    lam = m12.one_group_lambda(kin)                 # lambda-bar = beta / sum
    ell = kin.Lam + d["sum_bl"]                     # ell_eff, eq-ch12-period-small
    d["lam_bar"], d["ell_eff"] = lam, ell
    d["T01_small"] = ell / (0.1 * BETA)              # small-rho estimate
    d["T001"] = m12.stable_period(0.01 * BETA, kin)
    d["T001_small"] = ell / (0.01 * BETA)
    d["T05"] = m12.stable_period(0.5 * BETA, kin)
    return d
# [end: kinetics]


def feedback():
    tabs, (_, b, _) = load(13, "coeff_tables").solve()
    rows, pc, pc_half = load(13, "power_coeff").solve()
    al = {k: float(tabs[k]["slopes"][50.0]) for k in ("water T", "density", "Doppler")}
    iso = sum(al.values())
    defect = [x[5] for x in rows if x[0] == 10.0][0]
    return dict(alpha=al, iso=iso, b_sqrt=b, pc=pc, pc_half=pc_half, defect=defect)


def targets():
    te = float(read_row(11, "we3_targets", "Te")[5])          # drho, absorption
    return dict(te=te)


def solve() -> dict:
    k, fb, tg = kinetics(), feedback(), targets()
    mw_per_pcm = 1.0 / abs(fb["pc"] * 1e5)                  # MW per pcm
    rho = abs(tg["te"])
    kin = load(12, "common").hrr()
    T_te = load(12, "model").stable_period(rho, kin)        # before feedback
    return dict(k=k, fb=fb, te=tg["te"], mw_per_pcm=mw_per_pcm,
                dp_te=rho / abs(fb["pc"]), T_te=T_te,
                T_te_small=k["ell_eff"] / rho)


def main():
    d = solve()
    k, fb = d["k"], d["fb"]
    r = Report()
    r.line("DS-II task 4: kinetics parameters and feedback (owner Ch 12, 13)")
    r.line()
    r.line("(a) Kinetics, ANL LEU benchmark data (book dollar)")
    r.kv("beta_eff", k["beta"], ".6f")
    r.kv("Lambda", k["Lam_us"], ".2f", "us")
    r.kv("one dollar", k["pcm_per_dollar"], ".1f", "pcm")
    r.kv("mean delay of delayed neutrons", k["delay"], ".3f", "s")
    r.kv("sum beta_i / lambda_i", k["sum_bl"], ".5f", "s")
    r.kv("lambda-bar = beta / sum", k["lam_bar"], ".4f", "1/s")
    r.kv("Lambda / beta (prompt time scale)", k["prompt_ms"], ".3f", "ms")
    r.kv("inhour unit (period 1 h)", k["inhour_pcm"], ".3f", "pcm")
    r.kv("stable period at +0.1 $ (inhour)", k["T_01"], ".2f", "s")
    r.kv("  small-rho estimate ell_eff/rho", k["T01_small"], ".1f", "s")
    r.kv("Lambda in s; sum to 7 digits", f"{k['Lam_us'] * 1e-6:.8f}, {k['sum_bl']:.7f}",
         "", "s")
    r.kv("ell_eff = Lambda + sum", k["ell_eff"], ".7f", "s")
    r.kv("stable period at +0.01 $ (inhour)", k["T001"], ".0f", "s")
    r.kv("  small-rho estimate ell_eff/rho", k["T001_small"], ".0f", "s")
    r.kv("stable period at +0.5 $", k["T05"], ".3f", "s")
    r.kv("period at exactly 1 $", k["T_pc_ms"], ".1f", "ms")
    r.kv("1/lambda_1, longest family", k["inv_lam1"], ".2f", "s")
    r.kv("negative period after -10 $", k["T_m10"], ".2f", "s")
    r.line()
    r.line("(b) Feedback, ANL LEU tables 38 -> 50 C (Ch 13)")
    a = fb["alpha"]
    r.kv("water temperature", 1e5 * a["water T"], ".2f", "pcm/K")
    r.kv("water density", 1e5 * a["density"], ".2f", "pcm/K")
    r.kv("fuel temperature (Doppler)", 1e5 * a["Doppler"], ".2f", "pcm/K")
    r.kv("isothermal sum", 1e5 * fb["iso"], ".2f", "pcm/K")
    r.kv("  in cents per kelvin", 100 * fb["iso"] / BETA, ".2f", "c/K")
    r.kv("Doppler sqrt(T) fit, b", 1e5 * fb["b_sqrt"], ".2f", "pcm/sqrt(K)")
    r.kv("power coefficient (two-node)", 1e5 * fb["pc"], ".2f", "pcm/MW")
    r.kv("  at half flow", 1e5 * fb["pc_half"], ".2f", "pcm/MW")
    r.kv("power defect 0 -> 10 MW", 1e5 * fb["defect"], ".1f", "pcm")
    r.kv("  in dollars", fb["defect"] / BETA, ".3f", "$")
    r.line()
    r.line("(c) What the feedback means for targets (final-state theorem)")
    r.kv("power change per pcm at 10 MW", d["mw_per_pcm"], ".4f", "MW")
    r.kv("Te target absorption worth (Ch 11)", 1e5 * d["te"], ".2f", "pcm")
    r.kv("  in cents", 100 * d["te"] / BETA, ".3f", "c")
    r.kv("  power change if only it is removed", d["dp_te"], ".2f", "MW")
    r.kv("  stable period of that step, no feedback", d["T_te"], ".0f", "s")
    r.kv("  small-rho estimate ell_eff/rho", d["T_te_small"], ".0f", "s")
    r.save("companion/ch18/expected/ds2_kinetics.txt")


if __name__ == "__main__":
    main()
