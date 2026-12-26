"""Decay heat by summation over ENDF/B-VIII.0 (the chapter's reference
calculation). Writes the plot data and the decay-heat groups that the later
programs read by name:
  diagrams/data/ch22-pulse.csv     t, t f(t) for U-235 and the HRR mixture
  diagrams/data/ch22-history.csv   P/P0 after infinite, one-cycle, 1-day
  companion/ch22/expected/dh_core.txt
  companion/ch22/expected/dh_groups.txt  (23 exponential groups, by name)
Runs in about a minute (stiff BDF integrations of the 923-nuclide network).
"""
import numpy as np

import common as c
import model as m
from homayoun.report import Report, write_csv

s = c.ch22("dh_settings")
net = c.network()
Q = c.q_fission_MeV()
mixes = {"U-235": c.mix_u235(), "HRR": c.mix_hrr()}
t = np.logspace(np.log10(s["t_min_s"]), np.log10(s["t_max_s"]), int(s["n_grid"]))

r = Report()
r.line("Decay heat by summation: ENDF/B-VIII.0 decay + NFY sublibraries")
r.kv("radioactive nuclides in the network", len(net.names))
r.kv("energy per fission Q (benchmark)", Q, ".2f", "MeV")
sh = c.fission_shares()
r.line("HRR fission mixture (ANL EOL shares, Ch 14 WE 14-8):")
r.line("  " + ", ".join(f"{k} {v:.4f}" for k, v in sh.items()))

pulse = {}
for name, mix in mixes.items():
    pulse[name] = m.pulse_heat(net, mix, t)
r.line()
r.line("Decay energy released after one fission, summed over all time")
r.table(["mixture", "beta MeV", "gamma MeV", "total MeV"],
        [[k] + list(m.total_decay_energy(net, mix)) for k, mix in mixes.items()],
        ["", ".3f", ".3f", ".3f"])
r.line("released within 1e13 s (decay power at shutdown after 1e13 s, per")
r.line("fission/s); the rest belongs to Zr-96, Nd-144, Mo-100, Sm-147 ...:")
for k, mix in mixes.items():
    N13 = m.history_inventory(net, mix, [(m.T_INF, 1.0)])
    r.kv(f"  {k}", net.heat(N13)[2], ".3f", "MeV")
r.line("excess all time minus 1e13 s (U-235), by component:")
a_ = m.total_decay_energy(net, mixes["U-235"])
b_ = net.heat(m.history_inventory(net, mixes["U-235"], [(m.T_INF, 1.0)]))
r.line(f"  light particles {a_[0] - b_[0]:.4f}, photons {a_[1] - b_[1]:.4f}, "
       f"heavy {(a_[2] - a_[0] - a_[1]) - (b_[2] - b_[0] - b_[1]):.4f} MeV")

write_csv(c.csv("pulse"), ["t", "tf_u235", "tf_hrr", "tf_beta_u235",
                           "tf_gamma_u235", "tf_ww"],
          [[ti, ti * a[2], ti * b[2], ti * a[0], ti * a[1],
            ti * float(m.way_wigner_pulse(ti))]
           for ti, a, b in zip(t, pulse["U-235"], pulse["HRR"])])

# --- groups: fit the HRR-mixture pulse, check on U-235 too
lam = np.logspace(np.log10(s["lam_min"]), np.log10(s["lam_max"]), int(s["n_groups"]))
sel = (t >= s["fit_t_min_s"]) & (t <= s["fit_t_max_s"])
groups = {}
for name in mixes:
    groups[name] = m.fit_exponentials(t[sel], pulse[name][sel, 2], lam)

# --- histories (HRR mixture), cooling times
F = c.fission_rate()
cyc = c.cycle()
T1 = cyc["fpd"] * 86400.0
tc = np.concatenate(([0.0], np.logspace(-1, 9, 61)))
hist = {}
Ninf = m.history_inventory(net, mixes["HRR"], [(m.T_INF, F)])   # "infinite" = 1e13 s
hist["inf"] = m.cooling_heat(net, Ninf, tc)[:, 2] * c.MEV / c.P_NOM
N1 = m.history_inventory(net, mixes["HRR"], [(T1, F)])
hist["cycle"] = m.cooling_heat(net, N1, tc)[:, 2] * c.MEV / c.P_NOM
Nd = m.history_inventory(net, mixes["HRR"], [(86400.0, F)])
hist["day"] = m.cooling_heat(net, Nd, tc)[:, 2] * c.MEV / c.P_NOM
write_csv(c.csv("history"), ["t", "inf", "cycle", "day", "ww_cycle"],
          [[max(ti, 1e-2), a, b, d, float(m.way_wigner_ratio(max(ti, 1e-2), T1))]
           for ti, a, b, d in zip(tc, hist["inf"], hist["cycle"], hist["day"])])

r.line()
r.line(f"P/P0 after operation at {c.P_NOM/1e6:.0f} MW (HRR mixture, no U-239/Np-239)")
pick = [0.0, 1.0, 10.0, 100.0, 1000.0, 3600.0, 86400.0, 864000.0, 3.1536e7]
rows = []
for x in pick:
    i = int(np.argmin(abs(tc - x))) if x > 0 else 0
    if x > 0:
        vals = [float(np.interp(np.log(x), np.log(tc[1:]), h[1:])) for h in
                (hist["inf"], hist["cycle"], hist["day"])]
    else:
        vals = [hist["inf"][0], hist["cycle"][0], hist["day"][0]]
    rows.append([f"{x:.4g}"] + vals)
r.table(["t s", "1e13 s", f"{cyc['fpd']:.2f} FPD", "1 day"], rows,
        ["", ".5f", ".5f", ".5f"])
r.save(c.out("dh_core"))

g = Report()
g.line("Decay-heat groups of Chapter 22 (fit of the summation pulse)")
g.line(f"f(t) = sum alpha_k exp(-lam_k t), MeV/s per fission; "
       f"{int(s['n_groups'])} groups")
g.table(["k", "lam_k 1/s", "alpha HRR", "alpha U-235"],
        [[k + 1, lam[k], groups["HRR"][k], groups["U-235"][k]]
         for k in range(len(lam))], ["d", ".4e", ".4e", ".4e"])
for name in mixes:
    fit = m.exp_pulse(t[sel], groups[name], lam)
    err = fit / pulse[name][sel, 2] - 1.0
    g.kv(f"max |fit/sum - 1| {name}", float(np.max(abs(err))), ".4f")
    g.kv(f"sum alpha/lam {name}", float(np.sum(groups[name] / lam)), ".4f", "MeV")
g.save(c.out("dh_groups"))
