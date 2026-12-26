"""Lesson b-mfp: distance to the first collision. Water at 38 C for a
1 eV neutron (free-atom scattering is valid there; absorption from the
1/v law), the uncollided fraction through layers (A-112), a Monte Carlo
sample of flight distances and its histogram against Sigma e^(-Sigma x)."""
from __future__ import annotations

import math

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report, write_csv

E_EV = 1.0


# [start: solve]
def water_sigma(e_ev: float):
    """Sigma_s (free atom) and Sigma_a (1/v from 0.0253 eV) of water, 1/cm."""
    rho = inp.reg("materials06.water_density_38C")
    n_w = m.number_density(rho, 2 * inp.atomic_weight("H") + inp.atomic_weight("O"))
    ss = m.macro(2 * n_w, inp.xs("H-1", "sigma_s_free")) \
        + m.macro(n_w, inp.xs("O-16", "sigma_s_free"))
    sa0 = m.macro(2 * n_w, inp.xs("H-1", "sigma_a")) \
        + m.macro(n_w, inp.xs("O-16", "sigma_a"))
    return ss, sa0 * math.sqrt(m.E0 / e_ev)


def solve():
    ss, sa = water_sigma(E_EV)
    st = ss + sa
    n = int(inp.reg("teach06.lesson_mc_samples"))
    x = m.sample_paths(st, n, int(inp.reg("teach06.lesson_mc_seed")))
    ell = 1.0 / st
    beyond1 = float(np.mean(x > ell))
    beyond2_given1 = float(np.mean(x > 2 * ell)) / beyond1
    layers = [(t, m.uncollided(st, t / 10.0)) for t in inp.reg("teach06.water_layer_mm")]
    return dict(ss=ss, sa=sa, st=st, ell=ell, x=x, mean=float(x.mean()),
                sd=float(x.std()), beyond1=beyond1, beyond2=beyond2_given1,
                layers=layers, n=n, p_abs=sa / st)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line(f"Water at 38 C, neutron energy {E_EV:g} eV")
    r.kv("Sigma_s (free-atom H and O)", s["ss"], ".4f", "1/cm")
    r.kv("Sigma_a (1/v from 0.0253 eV)", s["sa"], ".3e", "1/cm")
    r.kv("Sigma_t", s["st"], ".4f", "1/cm")
    r.kv("mean free path 1/Sigma_t", s["ell"], ".4f", "cm")
    r.kv("absorption share Sigma_a/Sigma_t", s["p_abs"], ".2e")
    r.line()
    r.line("uncollided fraction exp(-Sigma_t t) through a water layer")
    r.table(["t mm", "uncollided", "collided"],
            [[t, u, 1 - u] for t, u in s["layers"]], [".3g", ".4f", ".4f"])
    r.line()
    r.line(f"Monte Carlo: {s['n']} flight distances x = -ln(1 - xi)/Sigma_t")
    r.kv("mean x", s["mean"], ".4f", "cm")
    r.kv("standard deviation of x", s["sd"], ".4f", "cm")
    r.kv("share with x > 1/Sigma_t", s["beyond1"], ".4f")
    r.kv("exp(-1)", math.exp(-1.0), ".4f")
    r.kv("share x > 2/Sigma_t among x > 1/Sigma_t", s["beyond2"], ".4f")
    r.save("companion/ch06/expected/lesson_mfp.txt")
    edges = np.linspace(0.0, 4.0 * s["ell"], 41)
    h, _ = np.histogram(s["x"], bins=edges, density=True)
    mid = 0.5 * (edges[1:] + edges[:-1])
    write_csv("diagrams/data/ch06-beam.csv", ["x", "mc", "pdf", "unc"],
              [[a, b, s["st"] * math.exp(-s["st"] * a), math.exp(-s["st"] * a)]
               for a, b in zip(mid, h)], ".5g")


if __name__ == "__main__":
    main()
