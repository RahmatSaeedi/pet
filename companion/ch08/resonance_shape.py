"""Lesson 8-e: the 6.67 eV resonance of U-238 in the HRR-like mixture.

Resonance constants (ENDF/B-VIII.0 parameters, Ch 6 data), the dilution
cross section of the mixture per U-238 atom, and the flux across the
resonance: NR and WR approximations against the ultra-fine numerical
solution of the slowing-down equation (H, O, Al and U-238; only this
resonance; 293.6 K Doppler broadening; source at 100 eV).
"""
from __future__ import annotations

import math

import numpy as np

from common import (MASS_RATIO, data, dilution_u238, mixture, model, nxv, u238_resonances,
                    xs_func)
from homayoun.report import Report, write_csv

E_TOP = 100.0
E_BOT = 3.0


def local_problem(res, awr, R, T, mix, du=2.0e-5):
    u = model.make_mesh(E_TOP, E_BOT, [(E_BOT, du)])
    lo, hi = u[:-1], u[1:]
    E = E_TOP * np.exp(-0.5 * (lo + hi))
    cap, el, sp = model.slbw(E, res, awr, R, T)
    sc = [(MASS_RATIO["H-1"], mix["H-1"] * model.BARN * xs_func("H-1")(E)),
          (MASS_RATIO["O-16"], mix["O-16"] * model.BARN * xs_func("O-16")(E)),
          (MASS_RATIO["Al-27"], np.full(len(E), mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_s_free"))),
          (MASS_RATIO["U-238"], mix["U-238"] * model.BARN * el)]
    src = np.zeros(len(E))
    src[0] = 1.0
    phi, q, _ = model.slowing_down(u, sc, mix["U-238"] * model.BARN * cap, src)
    return u, E, cap, el, sp, phi, q, sc


# [start: solve]
def solve():
    T = float(data.reg("slowing08.temperature_K"))
    mix = mixture()
    rows, awr, R = u238_resonances()
    E0, Gn, Gg = rows[0]
    G = Gn + Gg
    s0 = model.peak_sigma0(E0, Gn, Gg, awr)
    dop = model.doppler_width(E0, awr, T)
    # dilution per U-238 atom: moderator + Al scattering at 6.67 eV
    s_d = dilution_u238(mix, E0)
    u, E, cap, el, sp, phi, q, sc = local_problem([rows[0]], awr, R, T, mix)
    xs = sum(model.xi(A) * s for A, s in sc)
    ref = q / 1.0            # q per source neutron at each edge
    # flux relative to the asymptotic flux q/(xi Sigma_s) above the resonance
    k_ref = np.searchsorted(-E, -10.0)
    phi_rel = phi * xs[k_ref] / q[k_ref]
    nr = (sp + s_d) / (cap + el + s_d)
    wr = s_d / (cap + s_d)
    lnE = np.log(E)
    I_num = float(abs(np.trapezoid(cap * phi_rel, lnE)))
    I_nr = model.ri_numeric(E, cap, el, sp, s_d, "NR")
    I_wr = model.ri_numeric(E, cap, el, sp, s_d, "WR")
    I_inf = float(abs(np.trapezoid(cap, lnE)))
    p_num = q[-1] / q[k_ref]
    return dict(E0=E0, Gn=Gn, Gg=Gg, G=G, s0=s0, dop=dop, zeta=G / dop, sp=sp,
                s_d=s_d, E=E, phi=phi_rel, nr=nr, wr=wr, cap=cap,
                I=(I_inf, I_nr, I_wr, I_num), p_num=p_num, T=T,
                lam=(1 - model.alpha(awr)) * E0)
# [end: solve]


def main():
    d = solve()
    r = Report()
    r.kv("E0", d["E0"], ".5f", "eV")
    r.kv("Gamma_n, Gamma_gamma", f"{d['Gn'] * 1e3:.4f}, {d['Gg'] * 1e3:.3f}", "", "meV")
    r.kv("sigma_0 (peak, 0 K)", d["s0"], ".4g", "b")
    r.kv(f"Doppler width Delta at {d['T']:g} K", d["dop"] * 1e3, ".2f", "meV")
    r.kv("zeta = Gamma/Delta", d["zeta"], ".3f")
    r.kv("potential scattering sigma_p", d["sp"], ".3f", "b")
    r.kv("dilution sigma_d per U-238 atom", d["s_d"], ".1f", "b")
    r.kv("largest energy loss on U-238", d["lam"], ".4f", "eV")
    r.kv("practical width G*sqrt(s0/s_d)", d["G"] * math.sqrt(d["s0"] / d["s_d"]), ".4f", "eV")
    r.line()
    r.line("Flux per unit lethargy relative to the flux just above (10 eV)")
    probes = [6.0, 6.5, 6.6, 6.65, 6.67428, 6.70, 6.75, 7.0, 8.0]
    E = d["E"]
    r.table(["E (eV)", "numeric", "NR", "WR"],
            [[f"{p:.5g}"] + [float(np.interp(p, E[::-1], y[::-1]))
                             for y in (d["phi"], d["nr"], d["wr"])] for p in probes],
            ["s", ".4f", ".4f", ".4f"])
    r.line()
    I_inf, I_nr, I_wr, I_num = d["I"]
    r.table(["resonance integral (b)", "value"],
            [["infinite dilution", I_inf], ["NR", I_nr], ["WR", I_wr], ["numeric", I_num]],
            ["s", ".3f"])
    r.kv("escape probability across it", d["p_num"], ".5f")
    r.save("companion/ch08/expected/resonance_shape.txt")
    m = (E > 6.0) & (E < 7.4)
    idx = np.where(m)[0][::20]
    write_csv("diagrams/data/ch08-resonance-flux.csv", ["E", "num", "nr", "wr"],
              [[E[i], d["phi"][i], d["nr"][i], d["wr"][i]] for i in idx])


if __name__ == "__main__":
    main()
