"""Chapter 9 lesson outputs: the numbers each lesson computes by hand, checked
by code, and the plot data of the teaching figures (power iteration,
lumping). One output file per lesson: companion/ch09/expected/lesson_*.txt.

Inputs: register keys of the HRR benchmark (tag b) and the lesson settings
A-174 (tag c); neutron data of Chapters 6-8 through common.py."""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import solveh_banded
from scipy.special import expn

from common import (cell_widths, extra_vf, h_elastic_epi, meat_anl, model,
                    o_elastic_epi, al_sigma_s_epi, awr, other_n, reg,
                    sigma_p_regions, sigma_pot_u, thermal_cp, thermal_regions,
                    u238_table, xi_sigma_v, xs, leakage)
from homayoun.report import Report, write_csv


# ------------------------------------------------------------------ L1
# [start: cycle]
def cycle():
    """Generations per second and growth for a few k; source multiplication."""
    lam = reg("hrr.generation_time") * 1e-6          # s, prompt neutrons
    k_up, k1, k2 = reg("ch09.lesson_k_values")
    gens = 1.0 / lam
    growth = math.exp(gens * math.log(k_up))
    sums = {k: [sum(k ** g for g in range(n)) for n in (10, 50, 200)]
            for k in (k1, k2)}
    return lam, gens, k_up, growth, sums
# [end: cycle]


# ------------------------------------------------------------------ L5
def f_shares():
    meat = meat_anl("leu")
    tr = thermal_regions(meat)
    w, sa = tr["widths"], tr["sa"]
    rows = [("U in meat", tr["sa_u"], w[0]),
            ("Al in meat", sa[0] - tr["sa_u"], w[0]),
            ("clad", sa[1], w[1]), ("water", sa[2], w[2]), ("extra", sa[3], w[3])]
    tot = sum(s * t for _, s, t in rows)
    return rows, tot


# ------------------------------------------------------------------ L6
def p_parts():
    meat = meat_anl("leu")
    on = other_n()
    w = cell_widths()
    vw, va = extra_vf()
    # hydrogen and oxygen of the water of the whole half cell (cm of water)
    wat = w[2] + vw * w[3]
    al_cm = w[1] + va * w[3]                 # Al of clad and extra
    mats = [("H", on["NH"] * wat, h_elastic_epi(), model.xi(awr("H-1"))),
            ("O", on["NO"] * wat, o_elastic_epi(), model.xi(awr("O-16"))),
            ("Al clad+extra", on["NAl_clad"] * al_cm, al_sigma_s_epi(),
             model.xi(awr("Al-27"))),
            ("Al meat", meat["NAl"] * w[0], al_sigma_s_epi(), model.xi(awr("Al-27"))),
            ("U meat", (meat["N5"] + meat["N8"]) * w[0], sigma_pot_u(),
             model.xi(awr("U-238")))]
    xsv = xi_sigma_v(meat)
    s = sigma_p_regions(meat)
    scat = (s["meat_other"] * w[0] + s["clad"] * w[1] + s["water"] * w[2]
            + s["extra"] * w[3])
    sb = scat / (meat["N8"] * w[0])
    g = reg("ch09.res_grid")
    i_res = model.i_res_homogeneous(u238_table(reg("ch09.fuel_temp_K")), sb,
                                    sigma_pot_u(), int(g[0]), g[1])
    tail = model.i_one_over_v(xs("U-238", "sigma_g"), 0.625)
    n8w = meat["N8"] * w[0]
    p = model.resonance_escape(n8w, i_res + tail, xsv)
    return mats, xsv, scat, sb, i_res, tail, n8w, p


# ------------------------------------------------------------------ L7
def eps_parts():
    """epsilon of the LEU fuel and the flux ratio it rests on (what the
    four-factor split leaves out is in missing.py)."""
    from common import FLUX_KEY, epsilon_estimate
    fl = reg(FLUX_KEY["leu"])
    return {"phi1/phith": fl[0] / fl[3], "phi2/phith": fl[1] / fl[3],
            "eps": epsilon_estimate("leu", meat_anl("leu"), FLUX_KEY["leu"])}


# ------------------------------------------------------------------ L9
def six():
    """Six-factor product against the exact two-group bare k; the two-group
    constants read as factors (p2, (eta f)2, eps2); the Gaussian form of the
    fast non-leakage with the two-group area and with Chapter 8's age."""
    lk = leakage()
    two = lk["two_group"]
    g = reg("hrr_xs2g.fuel_leu_bu0")
    d1, d2, a1, a2, f1, f2, s12 = g[:7]
    prod = two["kinf"] * lk["P_FNL"] * lk["P_TNL"]
    fast_share = f1 / (f1 + f2 * s12 / a2)
    b2 = lk["B2"]
    age8 = reg("ch09.lesson_ch08_age")
    m = {"p2": s12 / (a1 + s12), "etaf2": f2 / a2,
         "eps2": 1.0 + f1 * a2 / (f2 * s12),
         "pf_exp_L1": math.exp(-two["tau"] * b2),
         "pf_exp_age": math.exp(-age8 * b2), "age8": age8}
    m["k_exp_L1"] = two["kinf"] * m["pf_exp_L1"] * lk["P_TNL"]
    m["k_exp_age"] = two["kinf"] * m["pf_exp_age"] * lk["P_TNL"]
    return lk, prod, fast_share, m


# ------------------------------------------------------------------ L16
def resonance_numbers():
    meat = meat_anl("leu")
    t_k = reg("ch09.fuel_temp_K")
    e0, s0, gam, gg, xi_ = u238_table(t_k)[0]
    p0 = float(model.psi(0.0, xi_))
    peak0 = s0 * gg / gam
    peak_t = peak0 * p0
    i1 = math.pi / 2 * s0 * gg / e0
    return {"E0": e0, "s0": s0, "G": gam, "Gg": gg, "Gn": gam - gg,
            "Delta": gam / xi_, "psi0": p0, "peak0": peak0, "peakT": peak_t,
            "Sig0": meat["N8"] * peak0, "SigT": meat["N8"] * peak_t,
            "mfp0": 1 / (meat["N8"] * peak0), "mfpT": 1 / (meat["N8"] * peak_t),
            "I1": i1, "N8": meat["N8"], "T": t_k}


# ------------------------------------------------------------------ L10
def buckling():
    two = leakage()["two_group"]
    kinf, m2 = two["kinf"], two["M2"]
    bm2 = (kinf - 1.0) / m2
    nx, ny = reg("ch09.lesson_box_elements")
    px, py = (float(v) / 10.0 for v in reg("hrr.pitch").split("x"))
    a, b = nx * px, ny * py
    h = reg("hrr.active_height") / 10.0
    bx, by, bz = (math.pi / a) ** 2, (math.pi / b) ** 2, (math.pi / h) ** 2
    b2 = bx + by + bz
    g = reg("hrr_xs2g.fuel_leu_bu0")
    k_box = model.k_two_group_bare(g, b2)["k"]
    cube = math.pi * math.sqrt(3.0 / bm2)
    # the ANL buckling read as a square core with the axial savings
    b_anl = reg("hrr.anl_buckling_cm2")
    h_ext = h + 2.0 * reg("hrr.axial_reflector_savings_cm")
    br2 = b_anl - (math.pi / h_ext) ** 2
    side = math.pi * math.sqrt(2.0 / br2)
    dx = 0.7104 * 3.0 * g[0]                  # fast-group extrapolation
    b2x = ((math.pi / (a + 2 * dx)) ** 2 + (math.pi / (b + 2 * dx)) ** 2
           + (math.pi / (h + 2 * dx)) ** 2)
    k_ext = kinf / (1 + m2 * b2x)
    return {"kinf": kinf, "M2": m2, "Bm2": bm2, "a": a, "b": b, "h": h,
            "dx": dx, "B2x": b2x, "k_ext": k_ext,
            "k_ext_two": model.k_two_group_bare(g, b2x)["k"],
            "Bx2": bx, "By2": by, "Bz2": bz, "B2": b2,
            "k_one": kinf / (1 + m2 * b2), "k_two": k_box, "cube": cube,
            "B_anl": b_anl, "h_ext": h_ext, "Br2": br2, "side": side,
            "k_anl_one": kinf / (1 + m2 * b_anl)}


# ------------------------------------------------------------------ L11
# [start: iteration]
def power_iteration(width, cells, iters, kinf, m2, phi0=None):
    """One-group bare slab, -M2 phi'' + phi = (kinf/k) phi, zero flux at
    both faces; cell-centred finite differences; flat first guess unless
    phi0 is given."""
    h = width / cells
    n = cells
    band = np.zeros((2, n))         # upper diagonal and diagonal of the operator
    band[0, 1:] = -m2 / h ** 2
    band[1] = 1.0 + 2.0 * m2 / h ** 2
    band[1, 0] += m2 / h ** 2       # phi = 0 on the face, half a cell out
    band[1, -1] += m2 / h ** 2
    phi = np.ones(n) if phi0 is None else np.asarray(phi0, float)
    k, ks = 1.0, []
    for _ in range(iters):
        new = solveh_banded(band, kinf * phi / k)
        k = k * new.sum() / phi.sum()
        phi = new
        ks.append(k)
    return ks, phi
# [end: iteration]


def shape_error(phi, ref):
    """Largest relative deviation of the normalized flux from the converged
    shape over the slab (both normalized to the same total)."""
    phi, ref = phi / phi.sum(), ref / ref.sum()
    return float(np.max(np.abs(phi / ref - 1.0)))


def iteration():
    two = leakage()["two_group"]
    kinf, m2 = two["kinf"], two["M2"]
    width, cells, iters = reg("ch09.lesson_slab_iteration")
    cells, iters = int(cells), int(iters)
    ks, phi = power_iteration(width, cells, iters, kinf, m2)
    left = np.where(np.arange(cells) < cells // 2, 1.0, 0.0)
    ks_l, _ = power_iteration(width, cells, iters, kinf, m2, left)
    k_n = [kinf / (1 + m2 * (n * math.pi / width) ** 2) for n in (1, 2, 3)]
    # the converged discrete eigenvalue and shape (many more iterations)
    conv_k, ref = power_iteration(width, cells, 400, kinf, m2)
    shapes = [(shape_error(power_iteration(width, cells, i, kinf, m2)[1], ref),
               shape_error(power_iteration(width, cells, i, kinf, m2, left)[1], ref))
              for i in range(1, iters + 1)]
    return width, cells, kinf, m2, ks, ks_l, k_n, conv_k[-1], shapes


def stopping(width, cells, kinf, m2, tol=1e-5, itmax=600):
    """Stop when |k_i - k_(i-1)|/k_i < tol; return the step and the flux
    shape error left at that step (flat first guess)."""
    ks, ref = power_iteration(width, cells, itmax, kinf, m2)
    for i in range(1, len(ks)):
        if abs(ks[i] - ks[i - 1]) / ks[i] < tol:
            phi = power_iteration(width, cells, i + 1, kinf, m2)[1]
            y = m2 * (math.pi / width) ** 2
            return i + 1, shape_error(phi, ref), (1 + y) / (1 + 9 * y)
    raise RuntimeError("no convergence")


# ------------------------------------------------------------------ L15
def cp_parts():
    meat = meat_anl("leu")
    tr = thermal_regions(meat)
    cp = thermal_cp(meat)
    w = tr["widths"]
    tau = tr["st"][0] * 2 * w[0]
    tau_m = sum(tr["st"][i] * 2 * w[i] for i in (1, 2, 3))
    taus = sorted([0.0, 0.01, tau, 0.1, 0.5, tau_m, 1.0, 2.0])
    e3 = [float(model.e3(max(t, 1e-300))) if t > 0 else 0.5 for t in taus]
    pesc = float(model.p_escape_slab(tau))
    rel = [a / cp["avg"][0] for a in cp["avg"]]
    absr = [tr["sa_u"] * w[0] * rel[0], (tr["sa"][0] - tr["sa_u"]) * w[0] * rel[0],
            tr["sa"][1] * w[1] * rel[1], tr["sa"][2] * w[2] * rel[2],
            tr["sa"][3] * w[3] * rel[3]]
    return tau, taus, e3, pesc, rel, absr, cp["f"], tr


def cp_two_region():
    """Two-region (meat, volume-averaged moderator) thermal cell: the closed
    form zeta = 1 + (Sa_F/St_F) P_FF/P_FM - Sa_F V_F/(St_M V_M) with three
    values of P_FF (single slab, Dancoff re-entry estimate, image sum)."""
    tr = thermal_regions(meat_anl("leu"))
    w, st, ss, sa, q = tr["widths"], tr["st"], tr["ss"], tr["sa"], tr["q"]
    wm = sum(w[1:])
    avg = lambda v: sum(v[i] * w[i] for i in (1, 2, 3)) / wm
    stm, ssm, qm = avg(st), avg(ss), avg(q)
    _, phi, _, _, P = model.slab_cp_flux([w[0], wm], [st[0], stm], [ss[0], ssm],
                                         [0.0, qm], [1, 1], reg("ch09.cp_periods"))
    t_f, t_m = st[0] * 2 * w[0], stm * 2 * wm
    pesc = float(model.p_escape_slab(t_f))
    c_m, t_tr = 2 * float(model.e3(t_m)), 2 * float(model.e3(t_f))
    pff = {"single slab": 1 - pesc,
           "Dancoff re-entry estimate": 1 - pesc + pesc * c_m * (1 - t_tr) / (1 - c_m * t_tr),
           "image sum (program)": float(P[0, 0])}
    a_t, last = sa[0] / st[0], sa[0] * w[0] / (stm * wm)
    zeta = {k: 1 + a_t * v / (1 - v) - last for k, v in pff.items()}
    # four-region CP: volume average of the moderator regions; diffusion zeta
    cp = thermal_cp(meat_anl("leu"))
    rel = [a / cp["avg"][0] for a in cp["avg"]]
    z_cp = sum(rel[i] * w[i] for i in (1, 2, 3)) / wm
    sa_m = avg(sa)
    d_f, d_m = 1 / (3 * st[0]), 1 / (3 * stm)
    z_d = model.disadvantage_slab(w[0], sa[0], d_f, wm, sa_m, d_m)["zeta"]
    z_d10 = model.disadvantage_slab(10 * w[0], sa[0], d_f, wm, sa_m, d_m)["zeta"]
    # meat thickness factor at which diffusion reaches the CP drop
    lo, hi = 1.0, 20.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        z = model.disadvantage_slab(mid * w[0], sa[0], d_f, wm, sa_m, d_m)["zeta"]
        lo, hi = (mid, hi) if z < z_cp else (lo, mid)
    return {"t_f": t_f, "t_m": t_m, "pesc": pesc, "C": c_m, "T": t_tr,
            "a_t": a_t, "last": last, "pff": pff, "zeta": zeta,
            "P": P, "z_cp": z_cp, "z_d": z_d, "z_d10": z_d10, "s_eq": lo}


_FF = {}


def four_factor_cached():
    if not _FF:
        from common import four_factor
        _FF.update(four_factor("leu"))
    return _FF


def main():
    # ---- L1
    lam, gens, k_up, growth, sums = cycle()
    r = Report()
    r.kv("prompt generation time (ANL, LEU)", lam * 1e6, ".2f", "us")
    r.kv("generations per second", gens, ".0f")
    r.kv(f"growth in 1 s at k = {k_up}", growth, ".3e")
    r.kv("ln of that growth", math.log(growth), ".2f")
    r.line()
    r.line("Source neutrons plus all their descendants, per source neutron")
    r.table(["k", "10 gen", "50 gen", "200 gen", "1/(1-k)"],
            [[k, *v, 1 / (1 - k)] for k, v in sums.items()],
            [".2f", ".3f", ".3f", ".3f", ".3f"])
    r.save("companion/ch09/expected/lesson_cycle.txt")

    # ---- L5
    rows, tot = f_shares()
    r = Report()
    r.table(["absorber", "Sigma_a 1/cm", "width cm", "Sigma_a w", "share"],
            [[n, s, t, s * t, s * t / tot] for n, s, t in rows],
            ["s", ".5f", ".4f", ".6f", ".4f"])
    r.kv("sum of Sigma_a w", tot, ".6f", "per cm2 / cm2")
    r.kv("f (flat flux) = U share", rows[0][1] * rows[0][2] / tot, ".4f")
    q = thermal_regions(meat_anl("leu"))["const"]
    r.kv("1/v factor of the cell spectrum", q["inv_v"], ".4f")
    r.kv("sigma_a U-235, U-238, Al", f"{q['sa5']:.1f}, {q['sa8']:.3f}, {q['sa_al']:.4f} b")
    r.save("companion/ch09/expected/lesson_f.txt")

    # ---- L6
    mats, xsv, scat, sb, i_res, tail, n8w, p = p_parts()
    r = Report()
    r.line("Slowing-down power of the half cell, resonance range")
    r.table(["material", "N t (1/b)", "sigma_p b", "xi", "xi Sp t"],
            [[n, nt, s, x, nt * s * x] for n, nt, s, x in mats],
            ["s", ".5f", ".3f", ".4f", ".5f"])
    r.kv("sum xi Sigma_p t (half cell)", xsv, ".5f")
    r.kv("Sigma_p t without U-238 (dilution)", scat, ".5f")
    r.kv("N8 t of the meat", n8w, ".4e", "1/b")
    r.kv("sigma_b per U-238 atom, homogenized", sb, ".0f", "b")
    r.kv("I_eff resonances (< 1 keV)", i_res, ".2f", "b")
    r.kv("I_eff 1/v tail above 0.625 eV", tail, ".2f", "b")
    r.kv("exponent N8 t I / sum xi Sp t", n8w * (i_res + tail) / xsv, ".5f")
    r.kv("p (homogenized cell)", p, ".5f")
    r.save("companion/ch09/expected/lesson_p.txt")

    # ---- L7
    e = eps_parts()
    r = Report()
    r.kv("epsilon (U-238 fast fission only)", e["eps"], ".5f")
    r.kv("phi_1 / phi_M (ANL groups, core, BOL)", e["phi1/phith"], ".4f")
    r.kv("phi_2 / phi_M (ANL groups, core, BOL)", e["phi2/phith"], ".4f")
    r.save("companion/ch09/expected/lesson_eps.txt")

    # ---- L9
    lk, prod, fs, m = six()
    r = Report()
    r.line("Two-group constants read as factors (EIR, LEU fresh)")
    r.kv("p2 = S12/(Sa1+S12)", m["p2"], ".5f")
    r.kv("(eta f)2 = nuSf2/Sa2", m["etaf2"], ".5f")
    r.kv("eps2 = 1 + nuSf1 Sa2/(nuSf2 S12)", m["eps2"], ".5f")
    r.kv("k_inf = eps2 p2 (eta f)2", m["eps2"] * m["p2"] * m["etaf2"], ".5f")
    r.kv("share of k_inf from fast-group fission", fs, ".4f")
    r.line()
    r.line(f"Leakage, ANL buckling {lk['B2']:.4e} 1/cm2")
    r.kv("L1^2 = D1/(Sa1+S12)", lk["tau"], ".2f", "cm2")
    r.kv("L2^2 = D2/Sa2", lk["L2"], ".3f", "cm2")
    r.kv("P_FNL = 1/(1+L1^2 B2)", lk["P_FNL"], ".5f")
    r.kv("P_TNL = 1/(1+L2^2 B2)", lk["P_TNL"], ".5f")
    r.kv("k_inf P_FNL P_TNL", prod, ".5f")
    r.kv("k_eff exact two-group bare", lk["two_group"]["k"], ".5f")
    r.kv("P_FNL = exp(-L1^2 B2)", m["pf_exp_L1"], ".5f")
    r.kv("k with exp(-L1^2 B2)", m["k_exp_L1"], ".5f")
    r.kv(f"P_FNL = exp(-tau B2), Ch 8 age {m['age8']:.2f} cm2", m["pf_exp_age"], ".5f")
    r.kv("k with exp(-tau B2), Ch 8 age", m["k_exp_age"], ".5f")
    r.line()
    r.line("One generation, per 1000 fission neutrons (heterogeneous factors)")
    ff = four_factor_cached()
    n = 1000.0
    steps = [("born fast", n)]
    n *= ff["eps"]; steps.append(("after fast fission x eps", n))
    n *= lk["P_FNL"]; steps.append(("not leaked fast x P_FNL", n))
    n *= ff["p"]; steps.append(("escaped resonances x p", n))
    n *= lk["P_TNL"]; steps.append(("not leaked thermal x P_TNL", n))
    n *= ff["f"]; steps.append(("absorbed in uranium x f", n))
    n *= ff["eta"]; steps.append(("new fission neutrons x eta", n))
    r.table(["step", "neutrons"], [[s, v] for s, v in steps], ["s", ".1f"])
    r.save("companion/ch09/expected/lesson_six.txt")

    # ---- L16
    q = resonance_numbers()
    r = Report()
    r.kv("E0 of the first U-238 resonance", q["E0"], ".3f", "eV")
    r.kv("sigma0 (peak of the natural line)", q["s0"], ".0f", "b")
    r.kv("Gamma, Gamma_gamma, Gamma_n", f"{q['G']*1e3:.2f}, {q['Gg']*1e3:.2f}, "
         f"{q['Gn']*1e3:.2f} meV")
    r.kv("Doppler width at T", q["Delta"] * 1e3, ".1f", "meV")
    r.kv("psi(0) at T", q["psi0"], ".4f")
    r.kv("peak sigma_gamma, 0 K", q["peak0"], ".0f", "b")
    r.kv("peak sigma_gamma at T", q["peakT"], ".0f", "b")
    r.kv("Sigma_gamma at the peak in the meat, T", q["SigT"], ".1f", "1/cm")
    r.kv("mean free path at the peak, T", q["mfpT"] * 10, ".3f", "mm")
    r.kv("mean free path at the peak, 0 K", q["mfp0"] * 10, ".4f", "mm")
    r.kv("dilute I of this line (pi/2) s0 Gg/E0", q["I1"], ".2f", "b")
    r.save("companion/ch09/expected/lesson_res.txt")

    # ---- L10
    d = buckling()
    r = Report()
    r.kv("k_inf (EIR two-group, LEU fresh)", d["kinf"], ".5f")
    r.kv("migration area M2", d["M2"], ".2f", "cm2")
    r.kv("material buckling (k_inf-1)/M2", d["Bm2"], ".5e", "1/cm2")
    r.kv("critical bare cube side", d["cube"], ".1f", "cm")
    r.line()
    r.line(f"Bare box {d['a']:.1f} x {d['b']:.1f} x {d['h']:.1f} cm (25 elements)")
    r.kv("(pi/a)^2", d["Bx2"], ".5e", "1/cm2")
    r.kv("(pi/b)^2", d["By2"], ".5e", "1/cm2")
    r.kv("(pi/H)^2", d["Bz2"], ".5e", "1/cm2")
    r.kv("geometric buckling B2", d["B2"], ".5e", "1/cm2")
    r.kv("k = k_inf/(1 + M2 B2)", d["k_one"], ".4f")
    r.kv("k two-group bare", d["k_two"], ".4f")
    r.kv("fast extrapolation distance 0.7104*3*D1", d["dx"], ".2f", "cm")
    r.kv("B2 with that distance on every face", d["B2x"], ".5e", "1/cm2")
    r.kv("k = k_inf/(1 + M2 B2), extrapolated", d["k_ext"], ".4f")
    r.kv("k two-group bare, extrapolated", d["k_ext_two"], ".4f")
    r.line()
    r.kv("ANL buckling of the reflected core", d["B_anl"], ".4e", "1/cm2")
    r.kv("k = k_inf/(1 + M2 B2), ANL B2", d["k_anl_one"], ".4f")
    r.kv("height with axial savings", d["h_ext"], ".1f", "cm")
    r.kv("radial part of the ANL buckling", d["Br2"], ".4e", "1/cm2")
    r.kv("side of the equivalent bare square", d["side"], ".1f", "cm")
    r.save("companion/ch09/expected/lesson_buckling.txt")

    # ---- L11
    width, cells, kinf, m2, ks, ks_l, k_n, k_conv, shapes = iteration()
    r = Report()
    r.kv("slab width / mesh cells", f"{width:.0f} cm / {cells}")
    r.kv("k_1, k_2, k_3 analytic", f"{k_n[0]:.5f}, {k_n[1]:.5f}, {k_n[2]:.5f}")
    r.kv("dominance ratio k_2/k_1", k_n[1] / k_n[0], ".4f")
    r.kv("k_3/k_1 (symmetric source)", k_n[2] / k_n[0], ".4f")
    r.kv("flat source: a_1, a_3 = 4/pi, -4/(3 pi)", f"{4 / math.pi:.4f}, {-4 / (3 * math.pi):.4f}")
    r.kv("converged discrete k (400 iterations)", k_conv, ".5f")
    r.kv("k from the left-half guess equals k from the flat guess",
         str(max(abs(a - b) for a, b in zip(ks, ks_l)) < 1e-12))
    r.line()
    r.line("k error and flux-shape error; first guess flat or left half only")
    rows = []
    prev = None
    for i, (k, (sf, sl)) in enumerate(zip(ks, shapes), 1):
        e = k - k_conv
        rows.append([i, k, e, (e / prev) if prev else float("nan"), sf, sl])
        prev = e
    r.table(["iter", "k", "k error", "ratio", "shape flat", "shape left"], rows,
            ["d", ".6f", "+.2e", ".3f", ".1e", ".1e"])
    r.line()
    r.line("Stopping when |k_i - k_(i-1)|/k_i < 1e-5 (flat first guess)")
    big = reg("ch09.lesson_slab_large")
    srow = []
    for w_, c_ in ((width, cells), (big[0], int(big[1]))):
        it_, dev, k3k1 = stopping(w_, c_, kinf, m2)
        srow.append([f"{w_:.0f} cm", k3k1, it_, dev])
    r.table(["slab", "k3/k1", "stop at", "flux shape error"], srow,
            ["s", ".4f", "d", ".1e"])
    r.save("companion/ch09/expected/lesson_iteration.txt")
    write_csv("diagrams/data/ch09-power-iter.csv", ["it", "ek", "sflat", "sleft"],
              [[i, abs(k - k_conv) / k_conv, sf, sl]
               for i, (k, (sf, sl)) in enumerate(zip(ks, shapes), 1)])

    # ---- L14
    tr = thermal_regions(meat_anl("leu"))
    w = tr["widths"]
    wm = sum(w[1:])
    sa_m = sum(tr["sa"][i] * w[i] for i in (1, 2, 3)) / wm
    st_m = sum(tr["st"][i] * w[i] for i in (1, 2, 3)) / wm
    d_f, d_m = 1 / (3 * tr["st"][0]), 1 / (3 * st_m)
    an = model.disadvantage_slab(w[0], tr["sa"][0], d_f, wm, sa_m, d_m)
    kf, km = math.sqrt(tr["sa"][0] / d_f), math.sqrt(sa_m / d_m)
    fuel_u = tr["sa_u"] * w[0]
    f_an = fuel_u / (tr["sa"][0] * w[0] + an["zeta"] * sa_m * wm)
    r = Report()
    r.kv("meat: Sigma_a, D", f"{tr['sa'][0]:.5f} 1/cm, {d_f:.5f} cm")
    r.kv("moderator (clad+water+extra) width", wm, ".4f", "cm")
    r.kv("moderator: Sigma_a, Sigma_tr", f"{sa_m:.6f}, {st_m:.5f} 1/cm")
    r.kv("moderator: D", d_m, ".5f", "cm")
    r.kv("kappa_F, kappa_M", f"{kf:.4f}, {km:.5f} 1/cm")
    r.kv("kappa_F w_F, kappa_M w_M", f"{kf * w[0]:.5f}, {km * wm:.5f}")
    r.kv("lattice function F", an["F"], ".6f")
    r.kv("lattice function E", an["E"], ".6f")
    r.kv("R = Sa_F w_F / (Sa_M w_M)", an["R"], ".4f")
    r.kv("zeta (diffusion)", an["zeta"], ".5f")
    r.kv("f (diffusion, two regions)", f_an, ".5f")
    r.kv("transport mean free path, water", 1 / tr["st"][2], ".3f", "cm")
    r.save("companion/ch09/expected/lesson_diff.txt")

    # ---- L15
    tau, taus, e3, pesc, rel, absr, f_cp, tr = cp_parts()
    r = Report()
    r.table(["tau", "E3(tau)"], [[t, e] for t, e in zip(taus, e3)], [".4f", ".5f"])
    r.kv("2 E3 at the meat thickness: share that crosses the meat", 2 * float(model.e3(tau)), ".4f")
    r.kv("meat optical thickness (transport)", tau, ".4f")
    r.kv("escape probability from the meat", pesc, ".4f")
    r.kv("first-collision probability in meat", 1 - pesc, ".4f")
    r.line()
    r.line("CP region fluxes relative to the meat; thermal absorption by region")
    names = ["meat", "clad", "water", "extra"]
    r.table(["region", "phi/phi_meat"], [[n, x] for n, x in zip(names, rel)],
            ["s", ".4f"])
    an = ["U in meat", "Al in meat", "clad", "water", "extra"]
    tot = sum(absr)
    r.table(["absorber", "Sigma_a w zeta", "share"],
            [[n, a, a / tot] for n, a in zip(an, absr)], ["s", ".6f", ".4f"])
    r.kv("f (collision probability)", f_cp, ".4f")
    r.line()
    c2 = cp_two_region()
    r.line("Two-region cell (meat, averaged moderator): zeta from P_FF")
    r.kv("optical thickness meat / moderator (full)", f"{c2['t_f']:.4f} / {c2['t_m']:.4f}")
    r.kv("C = 2 E3(moderator), T = 2 E3(meat)", f"{c2['C']:.4f}, {c2['T']:.4f}")
    r.kv("Sa_F/St_F and Sa_F V_F/(St_M V_M)", f"{c2['a_t']:.4f}, {c2['last']:.4f}")
    r.table(["P_FF from", "P_FF", "zeta"],
            [[k, v, c2["zeta"][k]] for k, v in c2["pff"].items()], ["s", ".4f", ".4f"])
    r.kv("four-region CP, moderator volume average", c2["z_cp"], ".4f")
    r.kv("diffusion zeta (lesson_diff)", c2["z_d"], ".5f")
    r.kv("(zeta_CP - 1)/(zeta_diff - 1)", (c2["z_cp"] - 1) / (c2["z_d"] - 1), ".1f")
    r.kv("diffusion zeta, meat 10 times thicker", c2["z_d10"], ".4f")
    r.kv("meat factor for diffusion to reach zeta_CP", c2["s_eq"], ".2f")
    r.save("companion/ch09/expected/lesson_cp.txt")

    r = Report()
    r.line("E3(x), for the hand calculations of the chapter")
    xs_ = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.8, 1.0, 1.5, 2.0]
    r.table(["x", "E2(x)", "E3(x)"], [[x, float(expn(2, x)), float(expn(3, x))] for x in xs_],
            [".2f", ".4f", ".4f"])
    r.save("companion/ch09/expected/lesson_e3.txt")

    # ---- L21: cell-edge flux over the cell-average flux (CP)
    cp = thermal_cp(meat_anl("leu"))
    avg = float(np.sum(cp["phi"] * cp["wsub"]) / np.sum(cp["wsub"]))
    r = Report()
    r.kv("cell-average thermal flux (relative)", 1.0, ".4f")
    r.kv("flux in the outermost sub-region / avg", cp["phi"][-1] / avg, ".4f")
    r.kv("flux in the meat centre sub-region / avg", cp["phi"][0] / avg, ".4f")
    for lab, fu, wide in (("the same, 93 % fuel", "heu", 1), ("the same, water channel twice as wide", "leu", 2)):
        w = [t * (wide if i == 2 else 1) for i, t in enumerate(cell_widths())]
        c = thermal_cp(meat_anl(fu), fu, widths=w)
        r.kv(lab, c["phi"][-1] * sum(w) / sum(a * t for a, t in zip(c["avg"], w)), ".4f")
    r.save("companion/ch09/expected/lesson_edge.txt")


if __name__ == "__main__":
    main()
