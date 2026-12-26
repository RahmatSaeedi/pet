"""Lessons c (balance and transport equation): the numbers of the hand
calculations, one output file per lesson.

continuity : neutron economy of the whole HRR core at 10 MW (benchmark
             fission convention, ENDF/B-VIII.0 nu-bar) and the leakage of
             the modified one-group model of WE 7-10; divergence check.
boltzmann  : size of a brute-force phase-space grid; collision loss and
             in-scattering per steradian in the flux-trap water; the
             directional-derivative check of the box.
closure    : uncollided transmission of water and aluminium; angular
             moments of three slab angular fluxes and the error of the P1
             closure int mu^2 psi = phi/3.
"""
from __future__ import annotations

import math

from common import data, element
import lib_c
from homayoun.report import Report


# [start: solve]
def continuity():
    p = data.reg("hrr.power") * 1e6                     # W
    fpj = data.reg("hrr.fissions_per_joule")            # fission/J
    nu = data.nuclear()["neutron_xs"]["fission"]["U-235"][
        "nu_bar_thermal"]["value"]
    fis = p * fpj                                       # fission/s
    born = nu * fis                                     # neutrons/s
    import we10_hrr_bare                                # WE 7-10 model
    leak = we10_hrr_bare.solve()["leak_refl"]
    vol, surf = lib_c.cube_divergence_check()
    return dict(p=p, fpj=fpj, nu=nu, fis=fis, born=born, leak=leak,
                lost=born * leak, absorbed=born * (1 - leak),
                vol=vol, surf=surf)


def boltzmann():
    cells, nbytes = lib_c.phase_space_storage(100, 100, 200)
    w = element("H2O")
    s_s = w["N"] * w["sigma_s"]                         # 1/cm
    s_a = w["N"] * w["sigma_a"]                         # 1/cm, 2200 m/s
    phi = data.reg("hrr_anl.flux_leu_bol")[4]           # trap average
    psi = phi / (4 * math.pi)                           # isotropic
    out = (s_s + s_a) * psi                             # collision loss
    inn = s_s * psi                                     # in-scattering
    exact, num = lib_c.directional_check()
    return dict(cells=cells, gb=nbytes / 1e9, s_s=s_s, s_a=s_a, phi=phi,
                psi=psi, out=out, inn=inn, net=out - inn,
                exact=exact, num=num)


def closure():
    w, al = element("H2O"), element("Al")
    st_w = lib_c.sigma_t(w["N"], w["sigma_s"], w["sigma_a"])
    st_al = lib_c.sigma_t(al["N"], al["sigma_s"], al["sigma_a"])
    trans = [(s, lib_c.uncollided(st_w, s), lib_c.uncollided(st_al, s))
             for s in (0.1, 1.0, 5.0)]
    cases = [("1 + 0.1 mu", [1.0, 0.1]),
             ("(1 + 0.1 mu)^2", lib_c.poly_square(1.0, 0.1)),
             ("(1 + mu)^2", lib_c.poly_square(1.0, 1.0))]
    rows = []
    for name, c in cases:
        phi = lib_c.slab_moment(c, 0)
        j = lib_c.slab_moment(c, 1)
        m2 = lib_c.slab_moment(c, 2)
        rows.append((name, phi, j, m2, phi / 3.0,
                     lib_c.p1_closure_error(c)))
    return dict(st_w=st_w, st_al=st_al, trans=trans, rows=rows)
# [end: solve]


def main():
    c = continuity()
    r = Report()
    r.line("HRR at full power: neutron economy of the whole core")
    r.kv("thermal power", c["p"], ".3g", "W")
    r.kv("fissions per joule (benchmark)", c["fpj"], ".3g", "1/J")
    r.kv("fission rate", c["fis"], ".4g", "1/s")
    r.kv("nu-bar, U-235 thermal", c["nu"], ".4f")
    r.kv("neutrons born per second", c["born"], ".4g", "1/s")
    r.kv("leakage fraction (WE 7-10, 8 cm)", c["leak"], ".3f")
    r.kv("neutrons leaking per second", c["lost"], ".4g", "1/s")
    r.kv("neutrons absorbed in the core", c["absorbed"], ".4g", "1/s")
    r.line()
    r.line("Divergence theorem, J = (x^2, x y, 0), unit cube")
    r.kv("volume integral of div J", c["vol"], ".6f")
    r.kv("outward surface integral", c["surf"], ".6f")
    r.save("companion/ch07/expected/lesson_c_continuity.txt")

    b = boltzmann()
    r = Report()
    r.line("Brute-force grid: 100^3 cells, 100 energies, 200 directions")
    r.kv("unknowns per time step", b["cells"], ".3g")
    r.kv("memory at 8 bytes each", b["gb"], ".3g", "GB")
    r.line()
    r.line("Trap water, isotropic thermal flux (ANL BOL trap average)")
    r.kv("Sigma_s (Table II.3)", b["s_s"], ".4f", "1/cm")
    r.kv("Sigma_a (Table II.3)", b["s_a"], ".4f", "1/cm")
    r.kv("phi", b["phi"], ".4e", "1/(cm2 s)")
    r.kv("psi = phi/(4 pi)", b["psi"], ".4e", "1/(cm2 s sr)")
    r.kv("collision loss Sigma_t psi", b["out"], ".4e", "1/(cm3 s sr)")
    r.kv("in-scattering Sigma_s psi", b["inn"], ".4e", "1/(cm3 s sr)")
    r.kv("difference = Sigma_a psi", b["net"], ".4e", "1/(cm3 s sr)")
    r.kv("difference / collision loss", b["net"] / b["out"], ".5f")
    r.line()
    r.line("Directional derivative of x^2 + y at (1,0,0), Omega=(1,1,0)/r2")
    r.kv("Omega . grad f", b["exact"], ".6f")
    r.kv("difference quotient, step 1e-4", b["num"], ".6f")
    r.save("companion/ch07/expected/lesson_c_boltzmann.txt")

    s = closure()
    r = Report()
    r.kv("Sigma_t water (Table II.3)", s["st_w"], ".4f", "1/cm")
    r.kv("Sigma_t aluminium (Table II.3)", s["st_al"], ".4f", "1/cm")
    r.table(["path cm", "water", "aluminium"],
            [list(t) for t in s["trans"]], [".1f", ".3e", ".4f"])
    r.line()
    r.line("Slab angular flux psi(mu): moments and the P1 closure")
    r.table(["psi(mu)", "phi", "J", "int mu2 psi", "phi/3", "P1 err"],
            [list(t) for t in s["rows"]],
            ["s", ".5f", ".5f", ".5f", ".5f", "+.4f"])
    r.save("companion/ch07/expected/lesson_c_closure.txt")


if __name__ == "__main__":
    main()
