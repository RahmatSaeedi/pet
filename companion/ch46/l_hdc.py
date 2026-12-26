"""Lessons g, g2: high-density concrete as ordinary concrete plus an iron
aggregate.  Output: expected/l_hdc.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m

ENERGIES = (0.511, 1.0, 2.0)
TAGS = {0.511: "0p511MeV", 1.0: "1MeV", 2.0: "2MeV"}
ATTEN = 1.0e-2          # required narrow-beam transmission, a teaching target


def thickness_cm(mu, b_tab=None):
    """x with exp(-mu x) = ATTEN (narrow) or B(mu x) exp(-mu x) = ATTEN (buildup table)."""
    if b_tab is None:
        return math.log(1.0 / ATTEN) / mu
    lo, hi = 1e-3, 10.0 / mu
    f = lambda x: b_tab(mu * x) * math.exp(-mu * x) - ATTEN
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def run():
    H = c.HDC
    rep = Report()
    rep.line("Lessons g, g2: ordinary concrete + iron aggregate (mass fraction f)")
    rep.line("check: the f = 0 mixture against Chapter 33's published keys")
    med0, rho0 = m.hdc_medium(0.0)
    for e in ENERGIES:
        mine = float(med0.mu(e, "total"))
        pub = c.mu33("concrete", TAGS[e])
        rep.line(f"  {e:5.3f} MeV: mixture {mine:.6f}  Ch33 key {pub:.6f}  diff {mine - pub:+.1e}")
    rep.line("")
    rep.line("f      rho(g/cm3)   mu at 0.511 / 1 / 2 MeV (1/cm)")
    mus = {}
    for f in H["iron_mass_fractions"]:
        med, rho = m.hdc_medium(f)
        mus[f] = [float(med.mu(e, "total")) for e in ENERGIES]
        rep.line(f"{f:4.2f}  {rho:9.3f}   " + "  ".join(f"{v:8.5f}" for v in mus[f]))
    rep.line("")
    rep.line("mu/rho (cm2/g) -- nearly flat in f at 1 MeV (Compton, Z/A)")
    for f in H["iron_mass_fractions"]:
        _, rho = m.hdc_medium(f)
        rep.line(f"{f:4.2f}  " + "  ".join(f"{v / rho:8.5f}" for v in mus[f]))
    rep.line("")
    rep.line("thickness for transmission %.0e, narrow beam (cm) and mass (kg/m2), cost" % ATTEN)
    rep.line("f     x(0.5)   x(1)    x(2)   kg/m2(1MeV)  cost x(1)/x(1)_0")
    x0 = thickness_cm(mus[0.0][1])
    for i, f in enumerate(H["iron_mass_fractions"]):
        _, rho = m.hdc_medium(f)
        xs = [thickness_cm(v) for v in mus[f]]
        cost = H["rel_cost_per_m3"][i] * xs[1] / x0
        rep.line(f"{f:4.2f}  {xs[0]:6.2f}  {xs[1]:6.2f}  {xs[2]:6.2f}  {rho * 1e3 * xs[1] / 100:10.1f}  {cost:8.3f}")
    rep.line("")
    rep.line("buildup bracket at 1 MeV (target B e^-mu x = %.0e)" % ATTEN)
    rep.line("f     x narrow   x with B(conc)  x with B(iron)   spread %")
    tb_c = lambda mfp: c.buildup_at("concrete", "1MeV", min(max(mfp, 1.0), 10.0))
    tb_i = lambda mfp: c.buildup_at("iron", "1MeV", min(max(mfp, 1.0), 10.0))
    for f in H["iron_mass_fractions"]:
        mu = mus[f][1]
        xn = thickness_cm(mu)
        xc = thickness_cm(mu, tb_c)
        xi = thickness_cm(mu, tb_i)
        mfp = mu * xc
        rep.line(f"{f:4.2f}  {xn:8.2f}  {xc:13.2f}  {xi:13.2f}  {abs(xc - xi) / xc * 100:7.2f}   (mfp {mfp:5.2f})")
    rep.line("")
    rep.line("fraction of attenuation that is photoelectric, 0.511 MeV and 1 MeV")
    for f in H["iron_mass_fractions"]:
        med, _ = m.hdc_medium(f)
        pe = [float(med.mu(e, "pe")) / float(med.mu(e, "total")) for e in (0.511, 1.0)]
        rep.line(f"{f:4.2f}  {pe[0]:.5f}  {pe[1]:.5f}")
    rep.line("")
    rep.line("heating: same face field, same k. c = mu_en q/(k mu^2) with mu_en = 0.4385 mu")
    ratio = m.muen_conc_cm() / c.mu33("concrete", "1MeV")
    psi = c.GAM["psi_mid_MeV_cm2_s"]
    rep.line("f     q0 (W/m3)   c (K)   q0/q0(f=0)   c/c(f=0)")
    q00 = cc0 = None
    for f in H["iron_mass_fractions"]:
        mu = mus[f][1]
        q0 = m.heating_rate(psi, ratio * mu)
        cc = q0 / (c.K_C * (mu * 100.0) ** 2)
        if q00 is None:
            q00, cc0 = q0, cc
        rep.line(f"{f:4.2f}  {q0:10.1f}  {cc:7.3f}  {q0 / q00:9.3f}  {cc / cc0:9.3f}")
    rep.line("")
    rep.line("bound on the assumed mu_en/mu, from Chapter 33 partials at 1 MeV")
    rep.line("(Compton transfer fraction Z-independent; photoelectric fully absorbed;")
    rep.line("bremsstrahlung and fluorescence ignored, so an upper bound)")
    inc0 = pe0 = None
    fC = None
    for f in (0.0, 0.5, 0.75):
        med, _ = m.hdc_medium(f)
        tot = float(med.mu(1.0, "total"))
        si = float(med.mu(1.0, "incoh")) / tot
        sp = float(med.mu(1.0, "pe")) / tot
        if fC is None:
            fC = (ratio - sp) / si          # Compton transfer fraction implied by concrete
        up = fC * si + sp
        rep.line(f"f {f:4.2f}: incoh share {si:.5f}, photo share {sp:.5f}")
        rep.line(f"   mu_en/mu upper bound {up:.5f}, assumed {ratio:.5f}, "
                 f"{(up / ratio - 1) * 100:+.2f} %")
    rep.kv("Compton energy-transfer fraction implied by concrete", fC, ".5f")
    rep.save("companion/ch46/expected/l_hdc.txt")


if __name__ == "__main__":
    run()
