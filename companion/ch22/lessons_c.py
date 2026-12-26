"""Lessons c (summation, Way-Wigner, groups, actinides, cycle, scram):
l_summation, l_waywigner, l_groups, l_actinides, l_cycle, l_scram.
Run dh_core.py first (plot data and dh_groups.txt)."""
import math

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, write_csv

net = c.network()
Q = c.q_fission_MeV()
P0 = c.P_NOM
F = c.fission_rate()
cyc = c.cycle()
T1 = cyc["fpd"] * 86400.0
T_out = cyc["outage_d"] * 86400.0
pulse = c.load_csv("pulse")
hist = c.load_csv("history")
mix = c.mix_hrr()


def groups():
    """The chapter's decay-heat groups, read by name from dh_groups.txt."""
    lam, a_h, a_u = [], [], []
    for ln in open(c.ROOT_OUT("dh_groups"), encoding="utf-8"):
        p = ln.split()
        if len(p) == 4 and p[0].isdigit():
            lam.append(float(p[1])); a_h.append(float(p[2])); a_u.append(float(p[3]))
    return np.array(lam), np.array(a_h), np.array(a_u)


def h_at(col, t):
    if t <= 0:
        return float(hist[0, col])
    return float(np.exp(np.interp(np.log(t), np.log(hist[1:, 0]),
                                  np.log(hist[1:, col]))))


def tf_at(col, t):
    return float(np.exp(np.interp(np.log(t), np.log(pulse[:, 0]),
                                  np.log(pulse[:, col]))))


lam, a_hrr, a_u = groups()

# ---------------------------------------------------------- l_summation
r = Report()
r.line("The summation network (ENDF/B-VIII.0)")
lib = data.nuclear()["decay_heat_library"]
r.kv("rows in the library table", len(lib["table"].strip().splitlines()))
r.kv("radioactive nuclides (network)", len(net.names))
r.kv("stable end products (sinks)", len(lib["table"].strip().splitlines()) - len(net.names))
r.kv("nonzero entries of the matrix A", net.A.nnz)
r.kv("  diagonal, off-diagonal", f"{len(net.names)}, {net.A.nnz - len(net.names)}")
r.kv("  off-diagonal per nuclide (parents)", (net.A.nnz - len(net.names)) / len(net.names), ".2f")
imax, imin = int(np.argmax(net.lam)), int(np.argmin(net.lam))
r.kv("largest decay constant", f"{net.lam[imax]:.3e} 1/s ({net.names[imax]})")
r.kv("smallest decay constant", f"{net.lam[imin]:.3e} 1/s ({net.names[imin]})")
r.kv("  stiffness ratio", net.lam[imax] / net.lam[imin], ".1e")
r.line("independent yield of products missing from the decay sublibrary:")
for k, v in lib["missing_yield_sum"].items():
    r.kv(f"  {k}", float(v), ".5f", "per fission")
r.kv("sum of U-235 independent yields", float(net.y["U-235"].sum() +
                                               net.stable_yield["U-235"]), ".5f")
r.save(c.out("l_summation_a"))
r = Report()
N1 = m.history_inventory(net, mix, [(T1, F)])
r.line(f"Largest contributors after the Ch 14 cycle ({cyc['fpd']:.2f} FPD)")
for lab, t in [("10 s", 10.0), ("1 h", 3600.0), ("1 d", 86400.0),
               ("30 d", 2.592e6)]:
    N = m._ode(net, N1, (0.0, t), [t])[:, -1]
    b, g, tot = net.heat(N)
    top = m.contributors(net, N, 5)
    r.line(f"t = {lab}: P/P0 {tot * c.MEV / P0:.5f}, gamma share "
           f"{g / tot:.3f}")
    r.line("  " + ", ".join(f"{n} {s:.3f}" for n, s in top))
iLa, iBa = net.index("La-140"), net.index("Ba-140")
y140 = sum(net.y["U-235"][k] for k, nm in enumerate(net.names)
           if nm.endswith("-140") and nm.split("-")[0] in ("Ba", "Cs", "Xe", "I", "Te", "Sb", "Sn"))
r.kv("La-140 energy per decay", net.e_tot[iLa], ".3f", "MeV")
r.kv("Ba-140 half-life", math.log(2) / net.lam[iBa] / 86400, ".2f", "d")
r.kv("U-235 yield of chain 140 up to Ba-140", y140, ".4f")
r.save(c.out("l_summation_b"))
r = Report()
r.line("Beta and gamma shares of the pulse (U-235)")
rows = []
for t in [1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7]:
    i = int(np.argmin(abs(pulse[:, 0] - t)))
    rows.append([f"{pulse[i, 0]:.3g}", pulse[i, 3] / pulse[i, 1], pulse[i, 4] / pulse[i, 1]])
r.table(["t s", "beta", "gamma"], rows, ["", ".3f", ".3f"])
r.save(c.out("l_summation_c"))

# ---------------------------------------------------------- l_waywigner
r = Report()
r.line("Way-Wigner law against the summation")
r.line("pulse: t f(t) in MeV; WW = 2.66 t^-0.2 (1.26 beta + 1.40 gamma)")
rows = []
for t in [1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7]:
    s_ = tf_at(1, t)
    w = t * float(m.way_wigner_pulse(t))
    rows.append([f"{t:.0e}", s_, w, w / s_])
r.table(["t s", "summation", "WW", "WW/sum"], rows, ["", ".4f", ".4f", ".3f"])
r.save(c.out("l_waywigner_a"))
r = Report()
r.line("local exponent n = -d ln f / d ln t of the summation pulse (U-235)")
lt, lf = np.log(pulse[:, 0]), np.log(pulse[:, 1] / pulse[:, 0])
n_loc = -np.gradient(lf, lt)
rows = [[f"{pulse[i, 0]:.3g}", n_loc[i]] for i in range(0, len(lt), 8)]
r.table(["t s", "n"], rows, ["", ".3f"])
sel = (pulse[:, 0] >= 10) & (pulse[:, 0] <= 1e5)
slope = np.polyfit(lt[sel], lf[sel], 1)
r.kv("least-squares n on 10 s .. 1e5 s", -slope[0], ".3f")
r.kv("  and the coefficient a", math.exp(slope[1]), ".3f", "MeV/s")
r.save(c.out("l_waywigner_b"))
r = Report()
r.line(f"P/P0 after the cycle (T = {cyc['fpd']:.2f} d)")
rows = []
for lab, t in [("10 s", 10.0), ("100 s", 100.0), ("1 h", 3600.0),
               ("1 d", 86400.0), ("10 d", 8.64e5), ("100 d", 8.64e6)]:
    s_ = h_at(2, t)
    w = float(m.way_wigner_ratio(t, T1))
    rows.append([lab, s_, w, w / s_])
r.table(["t", "summation", "WW 0.0622", "WW/sum"], rows,
        ["", ".5f", ".5f", ".3f"])
t = 3600.0
r.line("hand check at 1 h:")
r.kv("  t^-0.2", t ** -0.2, ".5f")
r.kv("  (t+T)^-0.2", (t + T1) ** -0.2, ".5f")
r.kv("  0.0622 x difference", 0.0622 * (t ** -0.2 - (t + T1) ** -0.2), ".5f")
r.kv("coefficient from 2.66/(0.2 Q)", 2.66 / (0.2 * Q), ".4f")
r.save(c.out("l_waywigner_c"))

# ------------------------------------------------------------- l_groups
r = Report()
r.line("Exponential groups: how many terms does the pulse need?")
t = pulse[:, 0]
f = pulse[:, 2] / t
sel = t >= 0.1
rows = []
for n in [2, 4, 8, 16, 34]:
    lm = np.logspace(np.log10(1e-10), np.log10(30.0), n)
    a = m.fit_exponentials(t[sel], f[sel], lm)
    err = m.exp_pulse(t[sel], a, lm) / f[sel] - 1
    rows.append([n, float(np.max(abs(err))), float(np.sum(a / lm))])
r.table(["groups", "max rel. error", "sum a/lam MeV"], rows, ["d", ".3f", ".3f"])
r.save(c.out("l_groups_a"))
r = Report()
r.line("Two-group hand fit between 10 s and 1000 s (U-235 pulse):")
t1, t2 = 10.0, 1000.0
f1, f2 = tf_at(1, t1) / t1, tf_at(1, t2) / t2
l1, l2 = 0.1, 0.001
M = np.array([[math.exp(-l1 * t1), math.exp(-l2 * t1)],
              [math.exp(-l1 * t2), math.exp(-l2 * t2)]])
a = np.linalg.solve(M, [f1, f2])
r.kv("f(10 s), f(1000 s)", f"{f1:.4e}, {f2:.4e}", "", "MeV/s")
r.kv("lam1, lam2 chosen", f"{l1:g}, {l2:g}", "", "1/s")
r.kv("alpha1, alpha2", f"{a[0]:.4e}, {a[1]:.4e}", "", "MeV/s")
tm = 100.0
r.kv("two-term f(100 s)", float(a[0] * math.exp(-l1 * tm) + a[1] * math.exp(-l2 * tm)), ".4e", "MeV/s")
r.kv("summation f(100 s)", tf_at(1, tm) / tm, ".4e", "MeV/s")
r.save(c.out("l_groups_b"))
r = Report()
r.line("1e13 s operation from the 34 groups vs the summation (HRR):")
rows = []
for lab, x in [("0 s", 0.0), ("10 s", 10.0), ("1 h", 3600.0), ("1 d", 86400.0),
               ("30 d", 2.592e6)]:
    g_ = float(m.exp_history_ratio([x], m.T_INF, a_hrr, lam, Q)[0])
    rows.append([lab, g_, h_at(1, x), g_ / h_at(1, x)])
r.table(["t", "groups", "summation", "ratio"], rows, ["", ".5f", ".5f", ".4f"])
r.save(c.out("l_groups_c"))

# ---------------------------------------------------------- l_actinides
r = Report()
R = c.u238_capture_per_fission()
iu, inp = net.index("U-239"), net.index("Np-239")
r.line("U-239 and Np-239 after the cycle")
r.kv("U-239 atoms per fission R (ANL EOL)", R, ".4f")
r.kv("U-239 half-life", math.log(2) / net.lam[iu] / 60, ".2f", "min")
r.kv("  energy per decay (beta+gamma)", net.e_tot[iu], ".4f", "MeV")
r.kv("Np-239 half-life", math.log(2) / net.lam[inp] / 86400, ".4f", "d")
r.kv("  energy per decay (beta+gamma)", net.e_tot[inp], ".4f", "MeV")
r.kv("U-239 share of P0 at equilibrium", R * net.e_tot[iu] / Q, ".5f")
r.kv("Np-239 share of P0 at equilibrium", R * net.e_tot[inp] / Q, ".5f")
rows = []
for lab, t in [("0 s", 0.0), ("1 h", 3600.0), ("6 h", 21600.0), ("1 d", 86400.0),
               ("3 d", 259200.0), ("10 d", 8.64e5)]:
    p1, p2 = m.u239_np239_power([t], T1, R, net.lam[iu], net.lam[inp],
                                net.e_tot[iu], net.e_tot[inp], Q)
    fp = h_at(2, t)
    rows.append([lab, float(p1[0]), float(p2[0]), fp, float(p1[0] + p2[0]) / fp])
r.table(["t", "U-239", "Np-239", "fission prod.", "act./FP"], rows,
        ["", ".5f", ".5f", ".5f", ".3f"])
r.save(c.out("l_actinides"))

# -------------------------------------------------------------- l_cycle
r = Report()
r.line(f"Repeated Ch 14 cycles: {cyc['fpd']:.2f} FPD at {P0/1e6:.0f} MW, "
       f"{cyc['outage_d']:.0f} d outage")
r.line("P/P0 after the LAST cycle (34 groups; HRR mixture, no actinides)")


def cycles_ratio(t, ncyc):
    w = np.zeros_like(lam)
    for j in range(ncyc):
        # cycle j ends (ncyc - 1 - j) (T1 + T_out) before the last shutdown
        d = (ncyc - 1 - j) * (T1 + T_out)
        w += a_hrr / lam * (1 - np.exp(-lam * T1)) * np.exp(-lam * d)
    return float(np.exp(-lam * t) @ w / Q)


rows = []
for n_ in [1, 2, 5, 10, 20, 50]:
    rows.append([n_] + [cycles_ratio(t, n_) for t in (1.0, 3600.0, 86400.0, 2.592e6, 3.1536e7)])
rows.append(["1e13 s"] + [float(m.exp_history_ratio([t], m.T_INF, a_hrr, lam, Q)[0])
                          for t in (1.0, 3600.0, 86400.0, 2.592e6, 3.1536e7)])
r.table(["cycles", "1 s", "1 h", "1 d", "30 d", "1 a"], rows,
        ["", ".5f", ".5f", ".5f", ".6f", ".7f"])
r.kv("network check, 1 cycle at 1 h", h_at(2, 3600.0), ".5f")
r.line()
au = a_u
r.line("U-235 alone vs the HRR mixture (one cycle):")
for lab, t in [("1 h", 3600.0), ("1 d", 86400.0), ("30 d", 2.592e6)]:
    gu = float(m.exp_history_ratio([t], T1, au, lam, Q)[0])
    gh = float(m.exp_history_ratio([t], T1, a_hrr, lam, Q)[0])
    r.kv(f"  t = {lab}: U-235, HRR, HRR/U-235", f"{gu:.5f}, {gh:.5f}, {gh/gu:.4f}")
r.save(c.out("l_cycle"))
write_csv(c.csv("cycles"), ["t"] + [f"n{k}" for k in (1, 5, 50)],
          [[t] + [cycles_ratio(t, k) for k in (1, 5, 50)] for t in np.logspace(0, 8.5, 60)])

# -------------------------------------------------------------- l_scram
m12, kin = c.kin12()
beta = kin.beta
worth = float(data.reg("hrr_kin12.tr_scram_worth")) * beta
dur = float(data.reg("hrr_kin12.tr_scram_time"))
rho = m12.scram(worth, 0.0, dur)
te = np.concatenate(([0.0], np.logspace(-3, np.log10(600.0), 300)))
sol = m12.solve(rho, kin, 600.0, t_eval=te)
r = Report()
r.line("The first minutes after a scram: fission power vs decay power")
r.line(f"Ch 12 reference solver; -{worth/beta:.0f} $ inserted linearly in "
       f"{dur:.1f} s from {P0/1e6:.0f} MW")
d_inf = h_at(2, 0)                       # decay share at shutdown (cycle)
r.kv("prompt-jump estimate beta/(beta - rho)", beta / (beta + worth), ".4f")
rows = []
cross = None
fis = (1.0 - d_inf) * sol.n                    # fission (prompt+delayed-n) part
dec = np.array([h_at(2, x) for x in sol.t])
for x in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 60.0, 120.0, 300.0, 600.0]:
    i = int(np.argmin(abs(sol.t - x)))
    rows.append([f"{x:g}", sol.n[i], fis[i], dec[i], fis[i] + dec[i]])
r.table(["t s", "n/n0", "fission/P0", "decay/P0", "total/P0"], rows,
        ["", ".5f", ".5f", ".5f", ".5f"])
k = np.where((fis < dec) & (sol.t > 0.5))[0]
t_x = float(sol.t[k[0]]) if len(k) else math.nan
r.kv("fission power falls below decay at", t_x, ".2f", "s")
ef = np.trapezoid(fis, sol.t) * P0
ed = np.trapezoid(dec, sol.t) * P0
r.kv("fission energy after the scram (600 s)", ef / 1e6, ".2f", "MJ")
r.kv("decay energy in the same 600 s", ed / 1e6, ".2f", "MJ")
i300, i600 = int(np.argmin(abs(sol.t - 300))), int(np.argmin(abs(sol.t - 600)))
r.kv("late e-folding time of n (300-600 s)",       # actual grid times, not 300
     float((sol.t[i600] - sol.t[i300]) / math.log(sol.n[i300] / sol.n[i600])),
     ".2f", "s")
r.kv("1/lambda_1 of the longest group", 1.0 / min(kin.lam), ".2f", "s")
_b, _l = np.asarray(kin.beta_i, float), np.asarray(kin.lam, float)
_rho_end = rho(600.0)                    # reactivity after the insertion


def _inhour(w):
    return w * kin.Lam + float(np.sum(_b * w / (w + _l))) - _rho_end


from scipy.optimize import brentq        # noqa: E402
_w1 = brentq(_inhour, -min(_l) * (1 - 1e-12), -1e-12)
r.kv("slowest inhour root, -1/omega_1", -1.0 / _w1, ".2f", "s")
r.save(c.out("l_scram"))
write_csv(c.csv("scram"), ["t", "fission", "decay"],
          [[x, a_, b_] for x, a_, b_ in zip(sol.t[1:], fis[1:], dec[1:])])

# plot data for fig-ch22-sources: the sources of heat after the cycle
scram = c.load_csv("scram")                     # t, fission, decay (l_scram)
rows = []
for t in np.logspace(-1, 7.5, 86):
    p1, p2 = m.u239_np239_power([t], T1, R, net.lam[iu], net.lam[inp],
                                net.e_tot[iu], net.e_tot[inp], Q)
    fis = 0.0
    if t <= scram[-1, 0]:
        fis = float(np.interp(t, scram[:, 0], scram[:, 1]))
    rows.append([t, h_at(2, t), float(p1[0] + p2[0]), max(fis, 1e-9)])
write_csv(c.csv("sources"), ["t", "fp", "act", "fission"], rows)
