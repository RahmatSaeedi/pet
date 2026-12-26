"""Lesson sec-ch14-d-worth: how good is the one-group equilibrium xenon
worth? Four comparisons: (1) the one-group worth is the xenon share of the
neutron balance, checked against ANL's EOL balance (with the fission split
of the EOL core); (2) the two-group cell worth with the EIR constants (a
thermal absorber has the importance phi2*/phi1* > 1); (3) Chapter 13's
2232 pcm (2200 m/s convention, JEFF yields) taken apart; (4) the effect of a
non-uniform flux (bare-cylinder cosine shape, phi^2 weighting).

Writes expected/l_worth.txt.
"""
from __future__ import annotations

import common as c
from common import data, model
from homayoun.report import Report

import lib_de

PCM = lib_de.PCM


def two_group_cell(row: list[float], phi2: float, inp: dict, sm: dict) -> dict:
    """Two-group infinite cell: fission density from the cell's own nuSf and
    the infinite-medium flux ratio, equilibrium xenon and samarium added to
    Sa2, and the resulting changes of 1/k_inf."""
    d1, d2, sa1, sa2, nf1, nf2, s12, kinf = row
    phi1 = phi2 * sa2 / s12                         # infinite medium
    fis = (nf1 * phi1 + nf2 * phi2) / inp["nu"]     # fissions / (cm3 s)
    _, x_eq = inp["xe"].equilibrium(fis, phi2)
    _, s_eq = sm["sm"].equilibrium(fis, phi2)
    dx = inp["sx"] * x_eq
    ds = sm["sS"] * s_eq
    k0 = model.kinf_two_group(row)
    kx = model.kinf_two_group(row, dx)
    kxs = model.kinf_two_group(row, dx + ds)
    share = dx * phi2 / (inp["nu"] * fis)           # one-group share
    return dict(k0=k0, kx=kx, kxs=kxs, rho_x=1 / k0 - 1 / kx,
                rho_s=1 / kx - 1 / kxs, rho_xs=1 / k0 - 1 / kxs, share=share,
                adj=model.adjoint_ratio_inf(row), dx=dx, ds=ds,
                thermal_frac=nf2 * phi2 / (nf1 * phi1 + nf2 * phi2),
                thermal_abs=sa2 * phi2 / (sa1 * phi1 + sa2 * phi2),
                rel=dx / sa2, eta2=nf2 / sa2)


def ch13_case(inp: dict) -> dict:
    """Chapter 13: phi_th = n_th v0 = 3.1e13 with g sigma_0, JEFF yields."""
    xs = c.XS["Xe-135"]
    sig0g = xs["sigma_g"]["value"] * xs["g_g"]["value"] * model.BARN
    phi_th = float(data.reg("spectra06.phi_th")[1])
    gI, gX = c.xe_yields("U-235", "jeff")
    nu = inp["nu"]
    phix13 = inp["lamX"] / sig0g
    rho13 = model.worth_equilibrium(gI + gX, nu, phi_th, phix13)
    return dict(sig0g=sig0g, phi_th=phi_th, rate13=sig0g * phi_th,
                rate14=inp["sx"] * inp["phi"], g13=gI + gX, r13=phi_th / phix13,
                s13=lib_de.saturation(phi_th / phix13), rho13=rho13)


def main():
    inp = lib_de.xe_inputs("bol")
    eol = lib_de.xe_inputs("eol")
    sm = lib_de.sm_inputs("bol")
    r = Report()
    r.line("(1) One-group worth = xenon share of the neutron balance")
    rho_bol = model.worth_equilibrium(inp["g"], inp["nu"], inp["phi"], inp["phiX"])
    rho_eol = model.worth_equilibrium(eol["g"], eol["nu"], eol["phi"], eol["phiX"])
    r.kv("BOL flux, U-235 yields", rho_bol * PCM, ".1f", "pcm")
    r.kv("EOL flux, U-235 yields", rho_eol * PCM, ".1f", "pcm")
    split = lib_de.anl_eol_split()
    fis = c.anl_balance_eol()["fis"]
    f_tot = sum(fis.values())
    r.kv("EOL fission share U-235 alone, U-236",
         f"{fis['U-235'] / f_tot:.4f}, {fis['U-236'] / f_tot:.5f}")
    r.kv("EOL fission split U5+U6/U8/Pu9/Pu1", ", ".join(
        f"{split[k]:.4f}" for k in ("U-235", "U-238", "Pu-239", "Pu-241")))
    mix = lib_de.mixture(split)
    r.kv("EOL mixture gamma, nu", f"{mix['g']:.5f}, {mix['nu']:.4f}")
    rho_mix = model.worth_equilibrium(mix["g"], mix["nu"], eol["phi"], eol["phiX"])
    r.kv("EOL flux, mixture yields", rho_mix * PCM, ".1f", "pcm")
    bal = c.anl_balance_eol()["abs"]
    kE = c.anl_keff("eol")
    r.kv("ANL EOL Xe share of lost neutrons", bal["Xe-135"], ".5f")
    r.kv("ANL k_eff EOL", kE, ".5f")
    r.kv("ANL share per produced neutron", bal["Xe-135"] / kE, ".5f")
    r.kv("ratio model / ANL (share)", -rho_mix / (bal["Xe-135"] / kE), ".4f")
    r.line()
    r.line("(2) Two-group EIR cell (fresh LEU row), phi2 = ANL BOL core")
    cell = two_group_cell(c.eir_row("fuel_leu_bu0"), inp["phi"], inp, sm)
    r.kv("k_inf clean (rebuilt)", cell["k0"], ".5f")
    r.kv("added Sa2 xenon, samarium", f"{cell['dx']:.4e}, {cell['ds']:.4e}",
         "", "1/cm")
    r.kv("k_inf with xenon; with Xe + Sm", f"{cell['kx']:.5f}, {cell['kxs']:.5f}")
    r.kv("thermal share of fissions, theta", cell["thermal_frac"], ".4f")
    r.kv("thermal share of absorptions, t", cell["thermal_abs"], ".4f")
    r.kv("xenon dSa2/Sa2 = share x k_inf / t", cell["rel"], ".4f")
    r.kv("new neutrons per thermal absorption", cell["eta2"], ".3f")
    r.kv("first-order worth", -cell["thermal_frac"] / cell["k0"] * cell["rel"] * PCM,
         ".0f", "pcm")
    r.kv("one-group share in the cell", cell["share"] * PCM, ".1f", "pcm")
    r.kv("two-group xenon worth", cell["rho_x"] * PCM, ".1f", "pcm")
    r.kv("two-group samarium worth", cell["rho_s"] * PCM, ".1f", "pcm")
    r.kv("two-group Xe + Sm", cell["rho_xs"] * PCM, ".1f", "pcm")
    r.kv("ratio two-group / one-group", -cell["rho_x"] / cell["share"], ".4f")
    r.kv("adjoint ratio phi2*/phi1* (inf)", cell["adj"], ".4f")
    r.line()
    r.line("(3) Chapter 13's number taken apart")
    k13 = ch13_case(inp)
    r.kv("g sigma_0 of Xe-135", k13["sig0g"] / model.BARN, ".4e", "b")
    r.kv("phi_th (n_th v0, Chapter 6)", k13["phi_th"], ".4e")
    r.kv("burnout per atom Ch 13 / here", f"{k13['rate13']:.4e}, "
         f"{k13['rate14']:.4e}", "", "1/s")
    r.kv("ratio of burnout rates", k13["rate13"] / k13["rate14"], ".4f")
    r.kv("r Ch 13 / here", f"{k13['r13']:.4f}, {inp['phi'] / inp['phiX']:.4f}")
    s14 = lib_de.saturation(inp["phi"] / inp["phiX"])
    r.kv("saturation Ch 13 / here", f"{k13['s13']:.4f}, {s14:.4f}")
    r.kv("gamma JEFF / ENDF", f"{k13['g13']:.5f}, {inp['g']:.5f}")
    r.kv("rho_X Ch 13 rebuilt", k13["rho13"] * PCM, ".1f", "pcm")
    r.kv("  factor from yields", k13["g13"] / inp["g"], ".4f")
    r.kv("  factor from saturation", k13["s13"] / s14, ".4f")
    r.line()
    r.line("(4) Non-uniform flux: bare-cylinder cosine shape, BOL mean flux")
    sp = lib_de.spatial_factor(inp["phi"], inp["phiX"])
    r.kv("peak / mean flux of the shape", sp["peak"], ".4f")
    r.kv("saturation at mean, at peak", f"{sp['s_mean']:.4f}, {sp['s_peak']:.4f}")
    r.kv("<shape^2> (volume mean)", sp["w2"], ".4f")
    r.kv("phi-weighted saturation / s(mean)", sp["plain"], ".4f")
    r.kv("phi^2-weighted (worth) / s(mean)", sp["factor"], ".4f")
    r.kv("spatial worth, one group", rho_bol * sp["factor"] * PCM, ".1f", "pcm")
    r.save("companion/ch14/expected/l_worth.txt")


if __name__ == "__main__":
    main()
