"""Lessons f-*: setpoint METHOD on an invented variable (register A-1043, tag c).

Nothing here is a setpoint of any facility. The variable is in arbitrary
units (a.u.), its 'analytical limit' is invented, and the numbers exist only to
show how uncertainty, drift and delay propagate into a margin."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

S = c.SP
AL = S["al_au"]
terms = {"reference accuracy": S["ref_accuracy_2s"], "calibration": S["calibration_2s"],
         "drift (one interval)": S["drift_2s_at_ref_interval"],
         "temperature effect": S["temperature_2s"], "process effect": S["process_2s"],
         "rack and electronics": S["rack_2s"], "as-left tolerance": S["as_left_2s"]}
bias = S["bias_known"]
r = Report()
r.line("invented variable, arbitrary units; AL = %.1f a.u. (A-1043, tag c)" % AL)
r.line()
r.line("independent terms, each a 2-sigma value")
rows = [[k, v, v * v] for k, v in terms.items()]
r.table(["term", "2 sigma", "square"], rows, ["", ".2f", ".3f"], [22, 8, 8])
vals = list(terms.values())
srss2 = m.srss(vals)
lin = sum(vals)
r.kv("sum of squares", sum(v * v for v in vals), ".4f")
r.kv("SRSS (2 sigma)", srss2, ".4f", "a.u.")
r.kv("linear sum of the same terms", lin, ".4f", "a.u.")
r.kv("linear / SRSS", lin / srss2, ".4f")
r.kv("sigma of the channel", srss2 / 2, ".4f", "a.u.")
r.kv("known bias (one-sided)", bias, ".2f", "a.u.")
csa = srss2 + bias
r.kv("channel statistical allowance", csa, ".4f", "a.u.")
r.line()
r.line("sampling check: one-sided exceedance of the SRSS value")
sig_i = np.array(vals) / 2.0
rng = np.random.default_rng(530)
NS, NREP = 4_000_000, 5
for dist in ("normal", "uniform"):
    hits = 0
    for _ in range(NREP):
        if dist == "normal":
            x = rng.normal(0.0, sig_i, (NS, len(vals)))
        else:
            hw = sig_i * math.sqrt(3.0)
            x = rng.uniform(-hw, hw, (NS, len(vals)))
        hits += int((x.sum(axis=1) > srss2).sum())
    p_hat = hits / (NS * NREP)
    se = math.sqrt(p_hat * (1 - p_hat) / (NS * NREP))
    r.line("%-8s terms: P(sum > SRSS) = %.5f  se %.1e  histories %d" % (dist, p_hat, se, NS * NREP))
    if dist == "normal":
        c.publish(sp_mc_p=p_hat, sp_mc_se=se, sp_mc_n=NS * NREP)
r.kv("exact normal tail Q(2)", 0.5 * math.erfc(2 / math.sqrt(2)), ".5f")
r.line("same model: the exact tail of the normal sum against a sampled one")
r.kv("sum of squares with bias inside", sum(v * v for v in vals) + bias ** 2, ".4f")
r.kv("SRSS with bias inside the squares", math.sqrt(sum(v * v for v in vals) + bias ** 2), ".4f", "a.u.")
r.kv("bias wrongly squared: added effect", math.sqrt(sum(v * v for v in vals) + bias ** 2) - srss2, ".4f", "a.u.")
corr = sum(v * v for v in vals) - vals[0] ** 2 - vals[1] ** 2 + (vals[0] + vals[1]) ** 2
r.kv("SRSS, reference+calibration fully correlated", math.sqrt(corr), ".4f", "a.u.")
r.kv("  relative to independent SRSS", math.sqrt(corr) / srss2 - 1, ".4f")
v2 = list(vals)
v2[2] = vals[2] / 2
r.kv("SRSS with drift term halved", m.srss(v2), ".4f", "a.u.")
r.kv("  relative to base SRSS", m.srss(v2) / srss2 - 1, ".4f")
v3 = [v for k, v in terms.items() if k not in ("temperature effect", "as-left tolerance")]
r.kv("SRSS without temperature and as-left", m.srss(v3), ".4f", "a.u.")
r.kv("  relative to base SRSS", m.srss(v3) / srss2 - 1, ".4f")
r.kv("trip level if the linear sum is used", AL - lin - bias - sum(c.RESP.values()) * S["ramp_au_per_s"], ".4f", "a.u.")
r.line()
rs = c.RESP
D_sum = sum(rs.values())
D_rss = math.sqrt(sum(v * v for v in rs.values()))
dyn_sum = S["ramp_au_per_s"] * D_sum
dyn_rss = S["ramp_au_per_s"] * D_rss
r.kv("dynamic allowance r D (sum)", dyn_sum, ".4f", "a.u.")
tsp = AL - csa - dyn_sum
r.kv("trip level = AL - CSA - r D", tsp, ".4f", "a.u.")
r.kv("window to normal maximum", tsp - S["normal_max_au"], ".4f", "a.u.")
r.line()
r.line("what the dynamic allowance protects against")
worst_at_trip = tsp + csa
r.kv("worst actual level when the trip fires", worst_at_trip, ".4f", "a.u.")
r.kv("level when the action completes, design ramp", worst_at_trip + dyn_sum, ".4f", "a.u.")
for fr in (2.0, 4.0):
    r.kv("overshoot of AL if the ramp is x%.0f (worst error)" % fr,
         worst_at_trip + fr * dyn_sum - AL, ".4f", "a.u.")
r.kv("largest ramp factor with a nominal channel", (AL - tsp) / dyn_sum, ".3f")
tsp_rss = AL - csa - dyn_rss
r.kv("trip level if the delays were combined by RSS", tsp_rss, ".4f", "a.u.")
r.kv("  AL overshoot with the true delay and worst error",
     tsp_rss + csa + dyn_sum - AL, ".4f", "a.u.")
lag = S["ramp_au_per_s"] * c.RESP["sensor_tau_s"]
r.kv("sensor lag r tau (already inside r D)", lag, ".4f", "a.u.")
r.kv("  lost window if it were charged a second time", lag / (tsp - S["normal_max_au"]), ".4f")
r.line()
r.line("as-found tolerance (terms visible in a bench check) and allowable value")
found = m.srss([terms["reference accuracy"], terms["calibration"], terms["drift (one interval)"],
                terms["as-left tolerance"]])
r.kv("SRSS of 4 bench-visible terms", found, ".4f", "a.u.")
# IAEA SSG-39 fig. 3: the allowable value lies between the trip set point and the analytical limit
r.kv("allowable value = trip level + tolerance", tsp + found, ".4f", "a.u.")
r.kv("  left to the analytical limit", AL - tsp - found, ".4f", "a.u.")
r.line()
r.line("drift allowance against proof-test interval (random-walk model)")
rows = []
for Tn in (1095.0, 2190.0, 4380.0, 8760.0, 17520.0):
    dr = m.drift_allowance(S["drift_2s_at_ref_interval"], S["drift_ref_interval_h"], Tn)
    v2 = [v for k, v in terms.items() if not k.startswith("drift")] + [dr]
    cs = m.srss(v2) + bias
    rows.append([Tn, dr, cs, AL - cs - dyn_sum])
r.table(["T (h)", "drift 2s", "CSA", "trip level"], rows,
        [".0f", ".4f", ".4f", ".4f"], [8, 9, 9, 10])
r.line()
r.line("same table if the drift were linear in T (systematic ageing)")
rows = []
for Tn in (1095.0, 2190.0, 4380.0, 8760.0, 17520.0):
    dl = S["drift_2s_at_ref_interval"] * Tn / S["drift_ref_interval_h"]
    v2 = [v for k, v in terms.items() if not k.startswith("drift")] + [dl]
    cs = m.srss(v2) + bias
    rows.append([Tn, dl, cs, AL - cs - dyn_sum])
r.table(["T (h)", "drift 2s", "CSA", "trip level"], rows,
        [".0f", ".4f", ".4f", ".4f"], [8, 9, 9, 10])
rest = sum(v * v for k, v in terms.items() if not k.startswith("drift"))
r.kv("sum of squares without drift", rest, ".4f")
# longest interval at which the trip level stays above the normal maximum
lo, hi = 1.0, 1.0e6
for _ in range(200):
    mid = 0.5 * (lo + hi)
    dr = m.drift_allowance(S["drift_2s_at_ref_interval"], S["drift_ref_interval_h"], mid)
    if AL - (math.sqrt(rest + dr * dr) + bias) - dyn_sum > S["normal_max_au"]:
        lo = mid
    else:
        hi = mid
r.kv("interval where trip level meets normal max (sqrt T)", lo, ".0f", "h")
r.kv("  in years", lo / c.HOURS_PER_YEAR, ".2f")
d_need = math.sqrt((AL - dyn_sum - bias - S["normal_max_au"]) ** 2 - rest)
r.kv("linear model: drift 2s at which window closes", d_need, ".4f", "a.u.")
r.kv("linear model: interval where window closes",
     d_need * S["drift_ref_interval_h"] / S["drift_2s_at_ref_interval"], ".0f", "h")
r.kv("interval of a quarter of T_proof: gain in trip level",
     (AL - (math.sqrt(rest + (S["drift_2s_at_ref_interval"] / 2) ** 2) + bias) - dyn_sum) - tsp, ".4f", "a.u.")
r.line()
r.line("coverage: k sigma channel allowance against its exceedance probability")
sig = srss2 / 2
rows = []
for kk in (1.0, 2.0, 3.0):
    cs_k = kk * sig + bias
    t_k = AL - cs_k - dyn_sum
    p_ex = m.q_normal(kk)
    rows.append([kk, cs_k, t_k, p_ex, t_k - S["normal_max_au"]])
r.table(["k", "CSA_k", "trip lvl", "P(exceed)", "window"], rows,
        [".1f", ".4f", ".4f", ".4e", ".4f"], [4, 8, 9, 11, 8])
r.line("P(exceed) = P(channel error beyond k sigma) on one side")
r.line()
r.line("two-sided window: the late side against the spurious side")
sn, rate = S["noise_sigma_au"], S["reading_rate_per_s"]
per_year = rate * 3.15576e7
r_max = S["spurious_target_per_a"]
# per-reading probability that makes one channel trip r_max times per year
p_read = r_max / per_year
lo, hi = 0.0, 12.0
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if m.q_normal(mid) > p_read:
        lo = mid
    else:
        hi = mid
z_s = 0.5 * (lo + hi)
U = AL - dyn_sum
L_s = S["normal_max_au"] + z_s * sn
r.kv("tolerated spurious rate per channel", r_max, ".2f", "1/a")
r.kv("readings per year", per_year, ".4e")
r.kv("per-reading probability", p_read, ".4e")
r.kv("z with Q(z) = that probability", z_s, ".4f")
r.kv("lowest acceptable actual level L_s", L_s, ".4f", "a.u.")
r.kv("highest acceptable actual level U", U, ".4f", "a.u.")
r.kv("width of the window U - L_s", U - L_s, ".4f", "a.u.")
r.kv("channel sigma", sig, ".4f", "a.u.")
r.kv("width / channel sigma", (U - L_s) / sig, ".4f")
r.line()
rows = []
best = None
for tl in np.arange(97.0, 99.01, 0.25):
    a = tl + bias
    p_late = m.q_normal((U - a) / sig)
    p_prone = 1.0 - m.q_normal((L_s - a) / sig)
    rows.append([float(tl), p_late, p_prone, p_late + p_prone])
    if best is None or p_late + p_prone < best[1]:
        best = (float(tl), p_late + p_prone)
r.table(["set level", "P(late)", "P(prone)", "sum"], rows, [".2f", ".3e", ".3e", ".3e"], [9, 10, 10, 10])
r.kv("best set level in the table", best[0], ".2f", "a.u.")
r.kv("smallest sum", best[1], ".4f")
r.line("P(late): actual level above U;  P(prone): actual level below L_s")
a_des = tsp + bias
r.kv("design level (2-sigma CSA): P(late)", m.q_normal((U - a_des) / sig), ".4f")
r.kv("design level (2-sigma CSA): P(prone)", 1.0 - m.q_normal((L_s - a_des) / sig), ".4f")
f_pr = 1.0 - m.q_normal((L_s - (98.5 + bias)) / sig)
r.kv("at set level 98.50: fraction of channels spurious-prone", f_pr, ".4f")
r.kv("  2oo3 group with at least two such channels", 3 * f_pr ** 2 * (1 - f_pr) + f_pr ** 3, ".4f")
r.kv("  1oo2 group with at least one such channel", 1 - (1 - f_pr) ** 2, ".4f")
r.line("sensitivity of L_s to the tolerated spurious rate per channel")
rows = []
for tgt in (0.01, 0.1, 1.0, 10.0):
    lo_, hi_ = 0.0, 12.0
    for _ in range(200):
        mid_ = 0.5 * (lo_ + hi_)
        if m.q_normal(mid_) > tgt / per_year:
            lo_ = mid_
        else:
            hi_ = mid_
    zz = 0.5 * (lo_ + hi_)
    Lq = S["normal_max_au"] + zz * sn
    rows.append([tgt, zz, Lq, (U - Lq) / sig])
r.table(["rate 1/a", "z", "L_s", "width/sig"], rows, [".2f", ".4f", ".4f", ".3f"], [9, 8, 9, 10])
w_sig = (U - L_s) / sig
r.kv("closed form, set mid-window: 2 Q(w/2)", 2.0 * m.q_normal(w_sig / 2), ".4f")
r.kv("mid-window actual trip level (L_s + U)/2", 0.5 * (L_s + U), ".4f", "a.u.")
r.kv("  the set level that puts it there", 0.5 * (L_s + U) - bias, ".4f", "a.u.")
r.kv("width needed for a sum of 5 percent, in sigma", 2 * 1.959964, ".3f")
r.kv("  in a.u. at the present sigma", 2 * 1.959964 * sig, ".4f", "a.u.")
r.line()
r.line("what closes the window (set level re-optimised on a fine grid)")
def best_sum(sg, noise):
    zl = z_s
    Ls = S["normal_max_au"] + zl * noise
    bb = 9.0
    for tl in np.arange(95.0, 100.0, 0.005):
        a = tl + bias
        s_ = m.q_normal((U - a) / sg) + (1.0 - m.q_normal((Ls - a) / sg))
        bb = min(bb, s_)
    return bb
base = best_sum(sig, sn)
rows = [["as given", sig, sn, base]]
dr_half = m.drift_allowance(S["drift_2s_at_ref_interval"], S["drift_ref_interval_h"], c.T_PROOF / 4)
v2 = [v for k, v in terms.items() if not k.startswith("drift")] + [dr_half]
sig_h = m.srss(v2) / 2
rows.append(["interval / 4", sig_h, sn, best_sum(sig_h, sn)])
rows.append(["noise / 2", sig, sn / 2, best_sum(sig, sn / 2)])
rows.append(["both", sig_h, sn / 2, best_sum(sig_h, sn / 2)])
r.table(["change", "sigma_ch", "noise", "best sum"], rows, ["", ".4f", ".3f", ".4e"], [14, 9, 7, 11])
r.save(c.out("l_setpoint"))
c.publish(sp_srss2=srss2, sp_lin=lin, sp_csa=csa, sp_dyn_sum=dyn_sum, sp_dyn_rss=dyn_rss, sp_tsp=tsp,
          sp_found=found, sp_av=tsp + found, sp_zs=z_s, sp_Ls=L_s, sp_U=U, sp_best=best[1], sp_base=base)
