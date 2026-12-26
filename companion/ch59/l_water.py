r"""Lesson d6: neutron activation of the cooling water.  16O(n,p)16N from the ENDF table the book holds
(Chapter 32, o16_np), averaged over the water-target neutron spectrum built by the same isotropic-CM
route as l_air; then a plug-flow loop balance."""
import math

import numpy as np

import common as c
import model as m

r = c.Report()
me = c.ME
Ein = c.ho(28, "yield.O18.F-18.after_foil.energy_in")
Qpn = me("O-18") + me("H-1") - me("n") - me("F-18")
mO, mp = 17.9991610, 1.00727647
Tth = -Qpn * (1 + mp / mO + abs(Qpn) / (2 * mO * 931.494))
tab = c.M28.sigma_table("O-18(p,n)F-18", Tth)
s_w = c.M28.s_of("water", "pstar")
n = 800
h = (Ein - 3.0) / n
eps = [3.0 + i * h for i in range(n + 1)]
w = [c.M28.interp(e, *tab) / s_w(e) for e in eps]
d = c.NUC["o16_np"]
E_tab, S_tab = np.array(d["E_MeV"]), np.array(d["sigma_b"])
thr_np = float(E_tab[0])
r.kv("ENDF/B-VIII.0 16O(n,p) table: first energy", thr_np, ".4f", "MeV")
r.kv("  table maximum cross section", float(S_tab.max()), ".4f", "b")
r.kv("  energy of the maximum", float(E_tab[S_tab.argmax()]), ".2f", "MeV")
# [start: n16]
fr, sig = m.spectrum_average(eps, w, Qpn, 18.0, thr_np, E_tab, S_tab)
r.kv("share of neutrons above the 16O(n,p) threshold", fr, ".5f")
r.kv("spectrum-averaged sigma(16O(n,p)) per emitted neutron", sig, ".4e", "b")
r.kv("  same, per neutron ABOVE threshold", sig / fr, ".4e", "b")
# bound that ignores the spectrum: all neutrons at the table maximum
r.kv("crude bound: table maximum", float(S_tab.max()), ".4f", "b")
r.kv("  looseness of that bound (max / averaged)", float(S_tab.max()) / sig,
     ".1f")
# the same average with the interval ignored (every neutron at the mean energy
# of its slice)
sig_line = sum(wi * float(np.interp(0.5 * sum(m.lab_interval(e, Qpn, 18.0)),
                                    E_tab, S_tab, left=0, right=0))
               for e, wi in zip(eps, w)) / sum(w)
r.kv("sigma if each slice were monoenergetic at its mean", sig_line, ".4e",
     "b")
r.line()
r.line("the published spectra of the whole water target, folded with the same table (neutrons per 1000 protons)")
SP = {}
nmain = c.S_MAIN / c.PPS                                   # neutrons of the main reaction per proton
r.kv("main reaction: all; above 5, 8 MeV; above the threshold", ", ".join(f"{1e3 * nmain * m.spectrum_average(eps, w, Qpn, 18.0, e)[0]:.3f}" for e in (0.0, 5.0, 8.0, thr_np)), "", "")
for code in ("MCNP6", "FLUKA"):
    tot, ab, fo = c.pub_total(code), c.pub_above(code, thr_np), c.pub_fold(code, E_tab, S_tab)
    SP[code] = dict(total=tot, above=ab, share=ab / tot, sigma=fo / tot, perp=fo, rel=fo / (sig * nmain), above5=c.pub_above(code, 5.0), above8=c.pub_above(code, 8.0))
    r.kv(code + ": all; above 5, 8 MeV; above the threshold", ", ".join(f"{1e3 * x:.3f}" for x in (tot, SP[code]["above5"], SP[code]["above8"], ab)), "", "")
    r.kv(code + ": share above the threshold; mean sigma", f"{ab / tot:.5f}; {fo / tot:.4e} b", "", "")
    r.kv(code + ": N-16 against the main-reaction spectrum", fo / (sig * nmain), ".4f")
# the chapter uses the upper simulation, the one that also sets the wall
sig_main, fr_main = sig, fr
sig, fr = SP["FLUKA"]["sigma"], SP["FLUKA"]["share"]
# number density and rate
rho_w = c.NUC["shield_attenuation"]["density_g_cm3"]["water"]
M_w = 2 * c.AW["H"] + c.AW["O"]
ab16 = c.NUC["abundance"]["O-16"]["value"] / 100.0
n16 = m.water_n_density(rho_w, M_w, ab16)
r.kv("16O atoms per cm3 of water", n16, ".4e", "1/cm3")
S1 = c.Q_WALL / 2.0
r.kv("all neutrons of one target (upper simulation, Chapter 34)", S1, ".4e", "1/s")
dw = c.CW["d_to_water_m"]
phi = m.flux_point(S1, dw)
r.kv("uncollided fluence rate at the water", phi, ".4e", "n/(cm2 s)")
rv = n16 * (sig * 1e-24) * phi
r.kv("16N atoms made per cm3 of water per second", rv, ".4e", "1/(cm3 s)")
V_irr = c.CW["irradiated_volume_L"] * 1000.0
Q = c.CW["flow_L_min"] * 1000.0 / 60.0                     # cm3/s
tau_irr = V_irr / Q
lam16 = m.decay_const(c.PH["N-16"]["half_life_s"])
r.kv("N-16 half-life (book data)", c.PH["N-16"]["half_life_s"], ".2f", "s")
r.kv("residence time in the field", tau_irr, ".2f", "s")
r.kv("lambda tau", lam16 * tau_irr, ".4f")
Af = m.plug_flow_activity_flow(rv, lam16, tau_irr, Q)
# [end: n16]
r.kv("N-16 activity flow leaving the field", Af, ".4e", "Bq/s")
th = c.CW["hold_before_shield_s"]
r.kv("hold time before the first shielded part", th, ".1f", "s")
r.kv("  survival over the hold", math.exp(-lam16 * th), ".5f")
r.kv("N-16 activity flow after the hold", Af * math.exp(-lam16 * th), ".4e",
     "Bq/s")
tl = c.CW["loop_volume_L"] / c.CW["flow_L_min"] * 60.0
r.kv("full loop turnover time", tl, ".1f", "s")
r.kv("  survival over one loop turn", math.exp(-lam16 * tl), ".4e")
# steady total N-16 in the loop (well mixed outside the field is wrong for 7 s;
# use the plug balance)
r.kv("N-16 atoms made per second in the field", rv * V_irr, ".4e", "1/s")
r.kv("  = saturation activity if never flushed", rv * V_irr, ".4e", "Bq")
# photon dose-rate yardstick from Chapter 32's air-kerma constant of N-16,
# point-source reading, 1 m
gK16 = c.ho(32, "gammaK.N-16")
r.kv("air-kerma constant of N-16 (Chapter 32 key)", gK16, ".4f",
     "uGy m2/(MBq h)")
tsec = c.CW["hold_before_shield_s"] / 4.0
A_sec = Af * tsec
r.kv("water in a pipe section holding tsec of flow", tsec, ".1f", "s")
r.kv("  activity in that section at exit concentration", A_sec, ".4e", "Bq")
r.kv("  bare point-source kerma rate at 1 m (yardstick)", gK16 * A_sec * 1e-6,
     ".4e", "uGy/h")
# sensitivity to the geometry: distance
for dd in (0.25, 0.5, 1.0, 2.0):
    r.kv(f"activity flow with the water at {dd} m",
         m.plug_flow_activity_flow(n16 * sig * 1e-24 * m.flux_point(S1, dd),
                                   lam16, tau_irr, Q), ".3e", "Bq/s")
# what the activity would be if only the fast-flux share above threshold were
# used with the table maximum
def flow(s_, n_, tau_=tau_irr, q_=Q, d_=dw):
    return m.plug_flow_activity_flow(n16 * s_ * 1e-24 * m.flux_point(n_, d_), lam16, tau_, q_)


S1m = c.S_MAIN / 2.0
AfM, AfL = flow(sig_main, S1m), flow(SP["MCNP6"]["perp"], c.PPS / 2.0)
r.line()
r.kv("N-16 flow: upper simulation / lower simulation / main reaction", f"{Af:.3e} / {AfL:.3e} / {AfM:.3e}", "", "Bq/s")
half = flow(sig, S1, 2 * tau_irr, Q / 2)
r.kv("half the water flow: concentration; activity flow", f"x {half / Af * 2:.3f}; x {half / Af:.3f}", "", "")
near = n16 * sig * 1e-24 * m.flux_point(S1, 0.02) * 10.0 * lam16    # atoms made per second in 10 cm3 at 2 cm, all carried away, times lambda
r.kv("10 cm3 of water 2 cm behind the target: flow", near, ".3e", "Bq/s")
c.save_values("water", dict(smax=float(S_tab.max()), S1=S1, sig_main=sig_main, share_main=fr_main, spectra=SP, AfM=AfM, AfL=AfL, half=[half / Af * 2, half / Af], near=near, sigma=sig, n16=n16, share=fr, phi=phi, rv=rv, tau=tau_irr, Af=Af, surv=math.exp(-lam16 * th), sig_above=sig / fr))
r.save(c.out("l_water"))
