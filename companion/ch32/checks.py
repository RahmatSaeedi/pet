"""Checks of Chapter 32. Every row pairs one result with a second route and
says in what the two differ: physics, method, data, or nothing but the run.
Output: expected/checks.txt and expected/checks.json (read by gen_tables.py)."""
from __future__ import annotations

import json
import math
import os

import numpy as np
from scipy.integrate import quad, solve_ivp

import common as c
import model as m
from common import Report, data

rows = {}
r = Report()
D = "companion/ch32/expected/"


def add(key, a, b, spec=".4g", se=None):
    """a: this chapter; b: the second route."""
    rows[key] = {"a": a, "b": b, "diff": a / b - 1, "se": se}
    r.kv(key, f"{a:{spec}} against {b:{spec}} ({a / b - 1:+.2%})")


# ---- other physics or a measurement
add("n16.flux_above_threshold", c.printed(D + "l_d_n16.txt", "flux above the threshold, shape route"),
    c.printed(D + "l_d_n16.txt", "flux above the threshold, removal route"))
rt = data.nuclear()["room_thermal"]["measured"]
whole = data.nuclear()["h218o_neutrons"]["yield_simulated"]
add("cyclotron.against_whole_target", c.printed(D + "l_h4_published.txt", "this chapter, 18O(p,n)18F only"), whole["MCNP6"])
add("cyclotron.above_5MeV_per_proton", c.printed(D + "l_h4_published.txt", "this chapter, neutrons per proton above 5 MeV"),
    c.printed_col(D + "l_h4_published.txt", "MCNP6", 6))
add("room.c", c.printed(D + "l_h_cyc.txt", "coefficient c = phi A / S of the balance"), rt["E3.35"])
# ---- published values
pub = data.nuclear()["nistir7092"]["gamma_delta"]
add("gammaK.Co-60", c.gamma_K("Co-60"), pub["Co-60"] / 1e3)
add("gammaK.Cs-137", c.gamma_K("Ba-137m") * 0.9469945, pub["Cs-137"] / 1e3)
mc = c.load(32, "l_patient_mc").result()["12"]
f_soft = c.printed(D + "l_j_patient.txt", "f = water / air (soft-tissue dose per kerma)")
add("patient.at_1m_against_tg108", mc["near_all"], data.nuclear()["tg108_quoted"]["body_factor"], se=mc["se_near"])
chest = c.load(32, "l_patient_mc").result()["chest_1m"]
q = data.nuclear()["patient_measured"]
A_ratio = c.printed_col(D + "l_j_patient.txt", "end of uptake", 2) / float(data.reg("fdg.admin_activity_MBq"))
add("patient.per_injected_against_quinn", chest["near_all"] * (100.0 / chest["ring"]) ** 2 * c.gamma_K("F-18") * A_ratio * f_soft, q["mean_1m_uSv_per_MBq_h"])
# ---- other method, same model
mu_w = c.printed_col("companion/ch02/expected/photons.txt", "water", 3)
Rt = float(c.reg("patient")["torso_radius_cm"])
T_q = quad(lambda y: (1 - math.exp(-2 * mu_w * math.sqrt(max(Rt * Rt - y * y, 0.0)))) / mu_w, -Rt, Rt,
           limit=400)[0] / (math.pi * Rt * Rt)
add("patient.uncollided_mc_against_chords", mc["far_unc"], T_q)
d4 = D + "l_d4_offaxis.txt"
add("argon.rays_against_integral", c.printed(d4, "Monte Carlo ratio (ray tracing)"),
    c.printed(d4, "exact route: integrated / disc, quadrature"), ".5f", se=c.printed(d4, "  standard error"))
add("argon.grid_against_integral", c.printed_col(d4, "120", 2), c.printed(d4, "exact route: integrated / disc, quadrature"), ".5f")
w5 = D + "we5_spent.txt"
add("spent.cs137_hand_against_network", c.printed(w5, "Cs-137 atoms at discharge, hand route"),
    c.printed(w5, "Cs-137 atoms at discharge, network"))
tot = [ln.split() for ln in c.read_ch(D + "l_g_spent.txt").splitlines() if ln.startswith("1 d ") and len(ln.split()) == 3][0][2]
add("spent.heat_against_ch22", float(tot), c.printed_col("companion/ch22/expected/l_storage_a.txt", "1 d", 1), ".5g")
# ---- the same equation solved another way
Es, sg = c.o16np()
E, chi = c.pfns()
R = float(data.reg("hrr_anl.flux_leu_bol")[0]) * m.spectrum_average(Es, sg, E, chi, E_lo=5.531e-3) * 1e-24
nO = float(data.reg("hyd20.anl_th_10mw")["rho"]) * 1e-3 * m.N_A / 18.01528
lam = c.lam("N-16")
tc = float(data.reg("hrr.active_height")) / 10.0 / (float(data.reg("hyd20.anl_th_10mw")["v_ms"]) * 100.0)
sol = solve_ivp(lambda t, y: [nO * R - lam * y[0]], (0, tc), [0.0], rtol=1e-12, atol=1e-6)
add("n16.growth_against_ode", m.n16_activity_conc(nO, R, lam, tc), lam * sol.y[0, -1], ".5g")
pz = D + "l_puzzle.txt"
add("bolt.total_against_integration", c.printed(pz, "total after the stop, bolt"), c.printed(pz, "  same by numerical integration"), ".5g")
# ---- data of one file against itself, and against another file
rr = [m.energy_per_decay_keV(c.lines(n)) / c.nuc()[n]["mean_photon_keV"] for n in ("N-16", "Co-60", "Na-24", "Ar-41", "I-131", "Lu-177")]
rows["lines.sum_against_mean"] = {"a": min(rr), "b": max(rr), "diff": 0.0, "se": None}
r.kv("lines.sum_against_mean", f"{min(rr):.4f} to {max(rr):.4f}")
lm_ = data.nuclear()["lu177m_iaea"]["lines"]
add("lines.lu177m_endf_against_ensdf", m.energy_per_decay_keV(c.lines("Lu-177m")), m.energy_per_decay_keV(lm_), ".1f")
add("n16.watt_against_table", c.printed(D + "l_d_n16.txt", "Watt / table"), 1.0)
r.save(c.out("checks"))
with open(os.path.join(c.ROOT, c.out("checks").replace(".txt", ".json")), "w", encoding="utf-8", newline="\n") as fh:
    json.dump(rows, fh, ensure_ascii=False, indent=1)
