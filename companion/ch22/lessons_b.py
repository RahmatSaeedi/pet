"""Lessons b (sources, one pulse, operating history): l_sources, l_pulse,
l_history. Reads dh_core's plot data (run dh_core.py first)."""
import math

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

net = c.network()
Q = c.q_fission_MeV()
P0 = c.P_NOM
pulse = c.load_csv("pulse")
hist = c.load_csv("history")
cyc = c.cycle()
T1 = cyc["fpd"] * 86400.0


def h_at(col: int, t: float) -> float:
    """P/P0 of a history column of ch22-history.csv at cooling time t."""
    if t <= 0:
        return float(hist[0, col])
    return float(np.exp(np.interp(np.log(t), np.log(hist[1:, 0]),
                                  np.log(hist[1:, col]))))


def f_at(col: int, t: float) -> float:
    """Pulse decay power f(t) (MeV/s per fission) from ch22-pulse.csv."""
    tf = np.exp(np.interp(np.log(t), np.log(pulse[:, 0]), np.log(pulse[:, col])))
    return float(tf / t)


# ------------------------------------------------------------ l_sources
r = Report()
er = data.nuclear()["neutron_xs"]["fission"]["U-235"]["energy_release_MeV"]
r.line("Where the energy of one U-235 fission goes (ENDF/B-VIII.0 MF1/MT458)")
rows = [["fragments (EFR)", er["EFR"]["value"]],
        ["prompt neutrons (ENP)", er["ENP"]["value"]],
        ["prompt gammas (EGP)", er["EGP"]["value"]],
        ["delayed betas (EB)", er["EB"]["value"]],
        ["delayed gammas (EGD)", er["EGD"]["value"]],
        ["neutrinos (ENU, escape)", er["ENU"]["value"]],
        ["total less neutrinos (ER)", er["ER"]["value"]]]
r.table(["part", "MeV"], rows, ["", ".3f"])
dly = er["EB"]["value"] + er["EGD"]["value"]
r.kv("delayed beta + gamma", dly, ".2f", "MeV")
r.kv("  share of ER", dly / er["ER"]["value"], ".4f")
r.kv("  share of the benchmark Q", dly / Q, ".4f")
r.save(c.out("l_sources_a"))
r = Report()
tot = m.total_decay_energy(net, c.mix_u235())
r.kv("summation, all time (U-235)", tot[2], ".3f", "MeV")
r.kv("  of which beta, gamma", f"{tot[0]:.3f}, {tot[1]:.3f}", "", "MeV")
r.kv("  heavy particles (alpha, recoil)", tot[2] - tot[0] - tot[1], ".4f", "MeV")
r.kv("  heavy share of the all-time energy", (tot[2] - tot[0] - tot[1]) / tot[2], ".4f")
N1 = m.history_inventory(net, c.mix_hrr(), [(T1, c.fission_rate())])
hh = m.cooling_heat(net, N1, np.array([0.0, 10.0, 60.0]))
r.line("heavy-particle share of the decay power after the Ch 14 cycle:")
r.line("  " + ", ".join(f"{lab} {(h[2] - h[0] - h[1]) / h[2]:.2e}"
                        for lab, h in zip(("0 s", "10 s", "1 min"), hh)))
r.save(c.out("l_sources_b"))
r = Report()
r.line(f"Decay power after the Ch 14 cycle ({cyc['fpd']:.2f} FPD at "
       f"{P0/1e6:.0f} MW), summation")
rows = []
for lab, t in [("0 s", 0), ("1 s", 1), ("10 s", 10), ("1 min", 60),
               ("10 min", 600), ("1 h", 3600), ("2 h", 7200), ("1 d", 86400),
               ("1 week", 604800), ("30 d", 2.592e6), ("1 a", 3.1536e7)]:
    x = h_at(2, t)
    rows.append([lab, x, x * P0 / 1e3])
r.table(["after shutdown", "P/P0", "kW"], rows, ["", ".5f", ".1f"])
r.save(c.out("l_sources_c"))
core = c.Core()
th = core.thermal()
dTc = P0 / (2 * th["Wcp"])
dTf = (1 - th["fd"]) * P0 / th["hA"]
E_st = th["Cf"] * (dTc + dTf) + th["Cc"] * dTc
r = Report()
r.line("Heat stored above the inlet temperature at 10 MW (two-node, Ch 13)")
r.kv("coolant mean rise T_c - T_in", dTc, ".2f", "K")
r.kv("fuel above coolant T_f - T_c", dTf, ".2f", "K")
r.kv("stored in fuel node", th["Cf"] * (dTc + dTf) / 1e6, ".3f", "MJ")
r.kv("stored in channel water", th["Cc"] * dTc / 1e6, ".3f", "MJ")
r.kv("total stored", E_st / 1e6, ".3f", "MJ")
tt = np.logspace(-2, 1, 400)
E10 = (np.trapezoid([h_at(2, x) for x in tt], tt) + h_at(2, 0) * 0.01) * P0
r.kv("decay energy in the first 10 s", E10 / 1e6, ".3f", "MJ")
r.save(c.out("l_sources_d"))

# -------------------------------------------------------------- l_pulse
r = Report()
r.line("One nuclide and one pulse (ENDF/B-VIII.0 data)")
i = net.index("Cs-138")
lam, eb, eg = net.lam[i], net.e_lp[i], net.e_em[i]
r.kv("Cs-138 half-life", math.log(2) / lam / 60, ".2f", "min")
r.kv("  mean beta energy per decay", eb, ".4f", "MeV")
r.kv("  mean photon energy per decay", eg, ".4f", "MeV")
r.kv("  decay power per atom lam E", lam * (eb + eg), ".4e", "MeV/s")
r.kv("  per atom in watts", lam * (eb + eg) * c.MEV, ".4e", "W")
r.save(c.out("l_pulse_a"))
r = Report()
j = net.index("Xe-138")
y1, y2 = net.y["U-235"][j], net.y["U-235"][i]
l1, l2 = net.lam[j], net.lam[i]
r.kv("Xe-138 half-life", math.log(2) / l1 / 60, ".2f", "min")
r.kv("independent yield Xe-138 (U-235)", y1, ".5f")
r.kv("independent yield Cs-138 (U-235)", y2, ".5f")
t = 1000.0
N2 = y2 * math.exp(-l2 * t) + y1 * l1 / (l2 - l1) * (math.exp(-l1 * t) - math.exp(-l2 * t))
r.kv("Cs-138 atoms at 1000 s, two-member", N2, ".5f", "per fission")
Nfull = m._ode(net, net.yields(c.mix_u235()), (0.0, t), [t])[:, -1]
r.kv("Cs-138 atoms at 1000 s, full network", Nfull[i], ".5f", "per fission")
r.kv("Cs-138 decay power at 1000 s", N2 * lam * (eb + eg), ".4e", "MeV/s")
r.kv("whole pulse f(1000 s), summation", f_at(1, 1000.0), ".4e", "MeV/s")
r.save(c.out("l_pulse_b"))
r = Report()
t = 100.0
N = m._ode(net, net.yields(c.mix_u235()), (0.0, t), [t])[:, -1]
r.line("Largest contributors to f(100 s) after one U-235 fission")
p = net.lam * N * net.e_tot
k = np.argsort(p)[::-1][:6]
r.table(["nuclide", "T1/2 s", "atoms", "MeV/s", "share"],
        [[net.names[q], math.log(2) / net.lam[q], N[q], p[q], p[q] / p.sum()]
         for q in k], ["", ".4g", ".4e", ".4e", ".4f"])
r.kv("sum of these six", float(p[k].sum()), ".4e", "MeV/s")
r.kv("f(100 s), all 923", float(p.sum()), ".4e", "MeV/s")
r.kv("t f(t) at 100 s", float(p.sum()) * t, ".4f", "MeV")
r.save(c.out("l_pulse_c"))

# ------------------------------------------------------------ l_history
r = Report()
r.line("From the pulse to an operating history (HRR mixture)")
F = c.fission_rate()
r.kv("fission rate at 10 MW", F, ".4e", "1/s")
r.kv("energy per fission Q", Q, ".2f", "MeV")


def conv(t, T):
    """P/P0 = (1/Q) integral_t^{t+T} f(s) ds by the trapezoid rule on a
    log grid of the pulse table (s >= 0.1 s; the part below 0.1 s is
    added as f(0.1 s) x (0.1 - t) when t < 0.1)."""
    a, b = max(t, 0.1), t + T
    s = np.logspace(np.log10(a), np.log10(b), 2000)
    fs = np.array([f_at(2, x) for x in s])
    val = np.trapezoid(fs, s)
    if t < 0.1:
        val += f_at(2, 0.1) * (0.1 - t)
    return val / Q


rows = []
for lab, t in [("1 s", 1.0), ("1 min", 60.0), ("1 h", 3600.0), ("1 d", 86400.0)]:
    rows.append([lab, conv(t, T1), h_at(2, t), conv(t, 86400.0), h_at(3, t)])
r.table(["t", "conv cycle", "direct cycle", "conv 1 d", "direct 1 d"], rows,
        ["", ".5f", ".5f", ".5f", ".5f"])
r.line("(conv: integral of the pulse table; direct: network driven by the")
r.line(" history, dh_core)")
r.line()
r.line("Share of the infinite-operation value reached after T (t = 1 h)")
inf1h = h_at(1, 3600.0)
r.kv("infinite operation at 1 h (direct)", inf1h, ".5f")
rows = []
for lab, T in [("1 h", 3600.0), ("1 d", 86400.0), ("10 d", 8.64e5),
               (f"{cyc['fpd']:.2f} d", T1), ("1 a", 3.1536e7), ("10 a", 3.1536e8)]:
    rows.append([lab, conv(3600.0, T), conv(3600.0, T) / inf1h])
r.table(["T", "P/P0 at 1 h", "share of inf"], rows, ["", ".5f", ".4f"])
r.save(c.out("l_history"))
