r"""Chapter 56 worked examples 56-1 ... 56-5: numbers of their own (A-1119), hand route step by step."""
import math

import common as c
import model as m
from homayoun.report import Report

g, bar, P0 = c.G, 1.0e5, c.P0
D, Ac = c.D_TUBE, c.A_TUBE
W = c.A("worked")
pub = {}


def line(L, dp_bar, mass_g, fr, kl, passes=3):
    """Speed and time in the capsule line; returns the passes too (L m, dp bar, mass g, friction N)."""
    dpn = dp_bar * bar - fr / Ac
    rho = (P0 + dpn / 2) * c.M_AIR * 1e-3 / (c.R * c.T0)
    f, hist = 0.02, []
    for _ in range(passes):
        u = math.sqrt(2 * dpn / (rho * (f * L / D + kl)))
        re = rho * u * D / c.MU
        hist.append((f, u, re))
        f = 0.3164 * re ** -0.25
    M = mass_g * 1e-3 + rho * Ac * L
    return dict(dpn=dpn, rho=rho, hist=hist, u=u, M=M, F0=dpn * Ac, tau=M * u / (dpn * Ac), t=L / u + M * u / (dpn * Ac) * math.log(2))


# ------------------------------------------------------------- 56-1 the capsule in another line
w = W["we1"]
r = Report()
r.line("Example 1: a shorter line, a heavier capsule")
b = line(w["L_m"], w["dp_bar"], w["mass_g"], w["friction_N"], w["k_loss"])
for i, (f, u, re) in enumerate(b["hist"]):
    r.line(f"pass {i + 1}: f = {f:.5f}  u = {u:.2f} m/s  Re = {re:.0f}")
for k, x, s, unit in (("friction as pressure", w["friction_N"] / Ac, ".0f", "Pa"), ("net pressure", b["dpn"], ".0f", "Pa"), ("density", b["rho"], ".4f", "kg/m3"),
                      ("moving mass", b["M"] * 1e3, ".1f", "g"), ("force", b["F0"], ".2f", "N"), ("tau", b["tau"], ".3f", "s"),
                      ("L/u", w["L_m"] / b["u"], ".3f", "s"), ("tau ln 2", b["tau"] * math.log(2), ".3f", "s"), ("time", b["t"], ".3f", "s")):
    r.kv(k, x, s, unit)
r.kv("capsule twice as heavy", line(w["L_m"], w["dp_bar"], 2 * w["mass_g"], w["friction_N"], w["k_loss"])["t"], ".3f", "s")
r.kv("line twice as long", line(2 * w["L_m"], w["dp_bar"], w["mass_g"], w["friction_N"], w["k_loss"])["t"], ".3f", "s")
pub["we1_t"] = b["t"]
if __name__ == "__main__":
    r.save(c.out("we1"))

# ------------------------------------------------------------- 56-2 thresholds
w = W["we2"]
r = Report()
r.line("Example 2: three loads, two heights, two invented borders")
cells = [(mm, h, m.drop_energy_kJ(mm, h, g)) for mm in w["mass_kg"] for h in w["h_m"]]


def classes(lo, hi):
    return "".join(m.classify(e, lo, hi) for _, _, e in cells)


r.table(["kg", "m", "kJ", "class"], [[a, h, e, m.classify(e, 5, 100)] for a, h, e in cells], [".0f", ".1f", ".2f", "s"])
for lab, lo, hi in (("as given", 5, 100), ("lower border halved", 2.5, 100), ("lower border doubled", 10, 100), ("upper border halved", 5, 50), ("upper border doubled", 5, 200)):
    s = classes(lo, hi)
    r.kv(lab, s + "  changed " + str(sum(x != y for x, y in zip(s, classes(5, 100)))))
if __name__ == "__main__":
    r.save(c.out("we2"))

# ------------------------------------------------------------- 56-3 a workshop ring
w = W["we3"]
r = Report()
r.line("Example 3: another ring")
fac = (w["p_bar"] * bar + P0) / P0
q = [w["n"] * w["V_L"] * w["per_h"] / 60 * fac, w["bleed_n"] * w["bleed_L_min"], w["tool_L_min"] * w["tool_duty"]]
Qu = sum(q)
Qc = m.capacity_from_use(Qu, w["leak"], w["growth"])
r.kv("factor", fac, ".3f")
for n, x in zip(("actuators", "bleeds", "tools", "use", "capacity"), q + [Qu, Qc]):
    r.kv(n, x, ".1f", "L/min")
r.kv("leak in the first reading", w["leak"] * Qc, ".1f", "L/min")
r.kv("capacity, second reading", m.capacity_uplift(Qu, w["leak"], w["growth"]), ".1f", "L/min")
V6 = m.receiver_for_starts(Qc, w["window_bar"], w["starts"], P0)
r.kv("store for the starts", V6 * 1e3, ".0f", "L")
tr = m.receiver_time_s(V6, w["p_bar"], w["p_min_bar"], Qu, P0)
r.kv("the same store without the compressor", tr / 60, ".1f", "min")
r.kv("actuators at 5 bar(g): use", Qu - q[0] + q[0] * (5 * bar + P0) / P0 / fac, ".1f", "L/min")
trl = tr * Qu / (Qu + w["leak"] * Qc)
r.kv("the same, leak share counted", trl / 60, ".1f", "min")
pub.update(we3_Qu=Qu, we3_Qc=Qc, we3_V=V6 * 1e3, we3_t=tr / 60, we3_t_leak=trl / 60)
if __name__ == "__main__":
    r.save(c.out("we3"))

# ------------------------------------------------------------- 56-4 water of one day
w = W["we4"]
r = Report()
r.line("Example 4: water of one day")
Mr = c.M_H2O / c.M_AIR
pl = w["p_bar"] * bar + P0
pw = w["RH"] * c.psat(w["T_C"])
wi, wa, wc = m.mixing_ratio(pw, P0, Mr), m.mixing_ratio(c.psat(w["T_after_C"]), pl, Mr), m.mixing_ratio(c.psat(w["T_pipe_C"]), pl, Mr)
dry = (P0 - pw) * c.M_AIR * 1e-3 / (c.R * (w["T_C"] + 273.15)) * w["Q_L_min"] * 1.44 * w["duty"]
r.kv("water pressure of the intake", pw, ".0f", "Pa")
r.kv("line pressure", pl / bar, ".3f", "bar abs")
r.kv("saturation pressure after the cooler", c.psat(w["T_after_C"]), ".0f", "Pa")
r.kv("saturation pressure in the pipe", c.psat(w["T_pipe_C"]), ".0f", "Pa")
for n, x in (("intake", wi), ("after the cooler", wa), ("cold pipe", wc)):
    r.kv(n, x * 1e3, ".2f", "g/kg")
r.kv("dry air in a day", dry, ".0f", "kg")
r.kv("water in the cooler", dry * (wi - wa), ".2f", "kg")
r.kv("water in the pipe", dry * (wa - wc), ".2f", "kg")
r.kv("dry-air density", dry / (w["Q_L_min"] * 1.44 * w["duty"]), ".3f", "kg/m3")
pub.update(we4_cool=dry * (wi - wa), we4_pipe=dry * (wa - wc))
if __name__ == "__main__":
    r.save(c.out("we4"))

# ------------------------------------------------------------- 56-5 a small cylinder
w = W["we5"]
r = Report()
r.line("Example 5: a small cylinder, with and without purging")
RT = c.R * c.T0
have = (w["fill_bar"] - w["cut_bar"]) * bar * w["cyl_L"] * 1e-3 / RT
one = w["cell_bar"] * bar * (w["cell_cm3"] * 1e-6 + w["dead_L"] * 1e-3) / RT
pur = P0 * w["purge_V_L"] * 1e-3 * math.log(1 / w["residual"]) / RT
r.kv("usable", have, ".2f", "mol")
r.kv("one fill", one, ".4f", "mol")
r.kv("share of the chamber in it", 100 * w["cell_cm3"] / (w["cell_cm3"] + 1e3 * w["dead_L"]), ".0f", "%")
r.kv("fills without purging", have / one, ".0f")
r.kv("gas of one purge", w["purge_V_L"] * math.log(1 / w["residual"]), ".2f", "L")
r.kv("one purge", pur, ".3f", "mol")
r.kv("fills with purging", have / (one + pur), ".0f")
r.kv("dead volume halved, no purge", have / (w["cell_bar"] * bar * (w["cell_cm3"] * 1e-6 + w["dead_L"] * .5e-3) / RT), ".0f")
r.kv("dead volume halved, with purge", have / (w["cell_bar"] * bar * (w["cell_cm3"] * 1e-6 + w["dead_L"] * .5e-3) / RT + pur), ".0f")
pub.update(we5_a=have / one, we5_b=have / (one + pur))
if __name__ == "__main__":
    r.save(c.out("we5"))
    c.publish(**pub)
