r"""Lesson d-cycle: forty years of identical cycles, exact against the duty-average approximation."""
import math

import common as c
import inventory as inv
import model as m

r = c.Report()
r.line("Lesson d-cycle: K identical cycles, exact series against duty average")
r.kv("full-power days per cycle (Ch 14)", c.FPD_CYCLE, ".2f", "d")
r.kv("outage between cycles (Ch 14)", c.OUTAGE_D, ".1f", "d")
r.kv("cycles per year (Ch 14)", c.CYCLES_PER_YEAR, ".3f")
r.kv("life (Ch 24)", c.LIFE_A, ".1f", "a")
r.kv("cycles in the life, K", inv.K_CYCLES, "d")
r.kv("life covered by K cycles", inv.LIFE_A_EXACT, ".3f", "a")
r.kv("time fraction at power in a cycle", inv.DUTY_EXACT, ".4f")
r.kv("Chapter 14 duty (year basis)", c.DUTY, ".4f")
r.kv("full-power days/year, Ch 14 basis", c.FPD_PER_YEAR, ".1f", "d")
fpd24 = c.read_kv(c.C24_BE, "capacity factor (DS-II year)") * 365.25
r.kv("full-power days/year, Ch 24 DS-II basis", fpd24, ".1f", "d")
r.kv("fluence ratio Ch 14 basis / Ch 24 basis", c.FPD_PER_YEAR / fpd24, ".4f")
r.line()
# per atom, same unit rate 1e-10 1/s for every nuclide so that only the clock differs
p = 1.0e-10
rows = []
for n in ["Mn-54", "Fe-55", "Co-60", "H-3", "Ni-63", "C-14"]:
    lam = c.lam_s(n)
    ex = m.cycles_growth(p, lam, inv.TC_S, inv.TOFF_S, inv.K_CYCLES)
    lp = m.cycles_growth_loop(p, lam, inv.TC_S, inv.TOFF_S, inv.K_CYCLES)
    du = m.duty_growth(p, lam, inv.DUTY_EXACT, inv.LIFE_S)
    sat = p * inv.DUTY_EXACT / lam
    rows.append([n, lam * 1e9, ex / sat, ex / lp - 1.0, du / ex - 1.0, lam * inv.TC_S])
r.table(["nuclide", "lam 1e-9/s", "N/N_sat", "loop-1", "duty/exact-1", "lam*Tc"], rows,
        ["s", ".4g", ".4f", ".1e", ".2e", ".3g"])
r.line()
r.kv("Co-60 lam*(Tc+Toff)", c.lam_s("Co-60") * (inv.TC_S + inv.TOFF_S), ".4f")
r.kv("Co-60 one-cycle fraction e^{-lam Tc}", math.exp(-c.lam_s("Co-60") * inv.TC_S), ".5f")
r.line()
# the two year bases act as a different time fraction at power, same cycle period:
# exact series at Ch 14 duty against the same series at the Ch 24 DS-II duty
duty24 = fpd24 / 365.25
per_s = inv.TC_S + inv.TOFF_S
tc24 = duty24 * per_s
rows = []
for n in ["Mn-54", "Fe-55", "Co-60", "H-3", "Ni-63", "C-14"]:
    lam = c.lam_s(n)
    a14 = m.cycles_growth(p, lam, inv.TC_S, inv.TOFF_S, inv.K_CYCLES)
    a24 = m.cycles_growth(p, lam, tc24, per_s - tc24, inv.K_CYCLES)
    rows.append([n, a14 / a24, a14 / a24 / (c.FPD_PER_YEAR / fpd24)])
r.kv("time fraction at power, Ch 24 DS-II basis", duty24, ".4f")
r.table(["nuclide", "Ch14 / Ch24 basis", "over fluence ratio"], rows,
        ["s", ".4f", ".4f"])
r.line()
# epithermal share of the Co-59 capture rate at the book positions
rows = []
for i, nm in enumerate(c.POS_NAMES):
    phi, f = float(c.PHI_TH[i]), float(c.F_RATIO[i])
    th = c.SIG_CO * phi
    ep = c.I0_CO * phi / f
    rows.append([nm, phi, f, ep / th])
r.table(["position", "phi_th", "f", "epi/thermal"], rows, ["s", ".2e", ".1f", ".3f"])
r.line()
# the target is used up: activity over the saturation level of an undiminished target
r.line("use of the target: activity over (rate x time fraction)")
STY = inv.TC_S + inv.TOFF_S


def rel(part, nuc, sig_use, burn, years):
    phi, lam = inv.pos_of(part)["phi_th"], c.lam_s(nuc)
    u = m.rate_per_atom(sig_use, phi)
    k = max(1, round(years * m.YEAR / STY))
    return m.activity(m.cycles_growth_used(1.0, lam, inv.TC_S, inv.TOFF_S, k, u, m.rate_per_atom(burn, phi)), lam) / inv.DUTY_EXACT


def sig_co(part):
    q = inv.pos_of(part)
    return c.SIG_CO + c.I0_CO / q["f"]


rows = []
for y in (5, 10, 15, 20, 22, 25, 30, 40):
    rows.append([y] + [rel(q, "Co-60", sig_co(q), 0.0, y) for q in ("grid", "tubes", "reflbox")]
                + [-math.expm1(-c.lam_a("Co-60") * y), rel("grid", "Ni-63", inv.XS["ni62_ng_b"], inv.XS["ni63_ng_b"], y)])
r.table(["years", "Co grid", "Co tubes", "Co box", "Co constant", "Ni-63 grid"], rows, [".0f"] + [".4f"] * 5)
for q in ("grid", "tubes", "reflbox"):
    kk = m.rate_per_atom(sig_co(q), inv.pos_of(q)["phi_th"]) * inv.DUTY_EXACT * m.YEAR
    lam = c.lam_a("Co-60")
    r.kv(f"{q}: sigma eff, b", sig_co(q), ".2f")
    r.kv(f"{q}: k per year", kk, ".5f")
    r.kv(f"{q}: Co-59 left after the life", math.exp(-kk * inv.LIFE_A_EXACT), ".4f")
    r.kv(f"{q}: year of the largest Co-60", math.log(lam / kk) / (lam - kk), ".1f", "a")
    r.kv(f"{q}: with use / constant cobalt", rel(q, "Co-60", sig_co(q), 0.0, 40) / rel(q, "Co-60", 1e-9, 0.0, 40), ".4f")
r.kv("Ni-63 grid: with use and burning / without", rel("grid", "Ni-63", inv.XS["ni62_ng_b"], inv.XS["ni63_ng_b"], 40) / rel("grid", "Ni-63", 1e-9, 0.0, 40), ".4f")
r.kv("  use of Ni-62 only", rel("grid", "Ni-63", inv.XS["ni62_ng_b"], 0.0, 40) / rel("grid", "Ni-63", 1e-9, 0.0, 40), ".4f")
c.save(r, "l_cycle")
