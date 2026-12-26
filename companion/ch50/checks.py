r"""Chapter 50 validation pairs (D-928, D-935a, D-938, D-945).

Each pair is two routes to ONE quantity; the unrounded values go to expected/valid.json,
which gen_tables.py reads.  The `kind` of each row is authored here:
  indep   different data or different physics in the two routes
  same    same model, one route exact and the other a numerical evaluation of it
  cons    a consistency or re-run: the same equation seen twice
Every quantity is deterministic, so no standard error applies."""
from __future__ import annotations

import json
import math
import os

import common as c
import l_e, l_f, l_g, l_h
from common import m, Report, data

OUT = os.path.join(c.ROOT, "companion", "ch50", "expected", "valid.json")
H55 = json.load(open(os.path.join(c.ROOT, "companion", "ch55", "expected", "handover.json"), encoding="utf-8"))


def pbr_pair():
    gf = c.GRIESS_FACTS["value"]
    M_boe = c.M_AL + 2.0 * c.M_O + c.M_H
    pbr = m.pilling_bedworth(M_boe, gf["rho_boehmite"], c.M_AL, c.RHO_AL)
    return gf["oxide_per_penetration"], pbr * gf["retained_fraction"]


def stage_pair():
    K = c.RES["K_Na_H"]
    rQ = c.CONTACT["sites_meq_L"] * 1e-3
    C0 = c.CONTACT["C0_mmol_L"] * 1e-3
    exact = m.stage_remaining_fraction(K, C0, rQ)
    lo, hi = 1e-12, 1.0
    for _ in range(200):
        x = 0.5 * (lo + hi)
        y = C0 * (1 - x) / rQ
        g = y / (1 - y) * (1 - x) / x - K       # decreasing in x
        if g > 0:
            lo = x
        else:
            hi = x
    return exact, 0.5 * (lo + hi)


def loop_pair():
    k = m.removal_rate_per_s(c.RESIN55["removal_eff"], c.RESIN55["bypass_flow_m3_h"] / 3600.0, c.V_REG)
    t_end = 100.0 * 3600.0
    exact = math.exp(-k * t_end)
    n = 100000
    dt = t_end / n
    C = 1.0
    for _ in range(n):
        C -= dt * k * C
    return exact, C


def resin_pair():
    mine = sum(l_h.loaded_activity(l_h.m.bed_life_d(l_h.F_REP, l_h.KAPPA, l_h.V_BED, l_h.LOAD55) * 86400.0).values()) / 1e6
    return float(H55["resin.activity_at_replacement_MBq"]["value"]), mine


def inverse_pair():
    out = l_g.balance()
    n = out["out"]["Co-60"]
    lam = c.lam_of("Co-60")
    k = out["k"]
    A_back = lam * n["Ndot"] / (lam + k)
    return n["A"], A_back


def tritium_pair():
    lamT = c.lam_of("H-3")
    t = l_g.tritium()
    d = t["res"]["register"]
    s = lamT + d["kE"]
    exact = lamT * d["Nd"] * (1.0 - math.exp(-s * l_g.YEAR)) / s
    N, dt = 0.0, 600.0
    n = int(l_g.YEAR / dt)
    for _ in range(n):
        N += dt * (d["Nd"] - s * N)
    return exact, lamT * N


def ph_pair():
    co2, h, pH, _, _ = c.co2_water(25.0)
    approx = -math.log10(math.sqrt(c.co2_const(25.0)[1] * co2))          # water's own ions dropped
    return pH, approx


def npt_pair():
    """IAEA NP-T-5.2 (2011), section 4.1.4: 1.85 eq/L resin, 10 000 L of 200 uS/cm water, read as
    bicarbonate at 1.72 uS/cm per ppm there; here the same with our lambda of HCO3- plus Na+."""
    M = c.M_H + c.M_C + 3.0 * c.M_O
    theirs = 200.0 / 1.72 / 61.0 * 10000.0 / 1000.0                    # eq
    ours = 200.0 / (c.LAM["HCO3"] + c.LAM["Na"]) * 1e3 * 1e-6 * 10000.0
    return theirs, ours


NPT_PAIR = npt_pair()


def main():
    V = {}
    for key, (a, b) in dict(pbr=pbr_pair(), stage=stage_pair(), loop=loop_pair(), resin=resin_pair(),
                            inverse=inverse_pair(), tritium=tritium_pair(), ph=ph_pair(),
                            kw=(c.KWI["test_pKw"], m.pkw_iapws(c.KWI["test_T_K"], c.KWI["test_rho"], c.KWI)),
                            vh=(c.pkw(25.0) - c.pkw(38.0), c.pkw(25.0) - m.pkw(38.0, c.pkw(25.0), c.WI["dH_kJ_mol"] * 1e3, c.R_GAS)),
                            npt=NPT_PAIR).items():
        V[key] = dict(a=a, b=b)
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(V, fh, indent=1)
    r = Report()
    r.line("Chapter 50 validation pairs (unrounded values in valid.json)")
    r.line("pair        a                b              rel diff (b-a)/a")
    for k, v in V.items():
        r.line(f"{k:9s} {v['a']:16.9g} {v['b']:16.9g}  {(v['b'] - v['a']) / v['a']:+.3e}")
    r.save(c.out("checks"))
    return V


if __name__ == "__main__":
    main()
