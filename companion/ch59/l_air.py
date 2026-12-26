r"""Lessons d1-d3: activation of the vault air.  Ar-41 production is Chapter 32's key (read by name); this
file adds the ventilation balance, the exhaust delay (plug versus mixed) and the thresholds that decide
which other air products the neutron field can make at all."""
import math

import common as c
import model as m

V_ = {}

r = c.Report()
P = c.ho(32, "ar41.production_rate.vault_air")
lamA = m.decay_const(c.PH["Ar-41"]["half_life_s"])
V = 1.0
a, b, hz = [float(x) for x in c.VAULT["interior_m"]]
V = a * b * hz                                                    # m3
r.kv("Ar-41 production in vault air (Chapter 32 key)", P, ".4e", "1/s")
r.kv("Ar-41 decay constant", lamA, ".4e", "1/s")
r.kv("Ar-41 half-life", c.PH["Ar-41"]["half_life_s"] / 3600, ".4f", "h")
r.kv("vault volume", V, ".1f", "m3")
r.kv("steady activity, no ventilation (= P)",
     m.air_steady_activity(P, lamA, 0.0), ".4e", "Bq")
# [start: sweep]
r.line()
r.line("ventilation sweep: A = P lam/(lam+lam_v), lam_v = ACH/3600")
rows = []
for ach in c.EXH["ach_sweep_per_h"]:
    lv = ach / 3600.0
    A = m.air_steady_activity(P, lamA, lv)
    conc = A / V
    ex_frac = lv / (lamA + lv)
    tau_b = 1.0 / (lamA + lv)
    rows.append((ach, A, conc, ex_frac, tau_b))
    V_[f"ach.{ach:g}"] = [A, conc, ex_frac, tau_b]
r.table(["ACH 1/h", "A_ss Bq", "Bq/m3", "share exhausted", "tau_b s"],
        [[x[0], x[1], x[2], x[3], x[4]] for x in rows],
            [".1f", ".3e", ".3e", ".4f", ".0f"])
# [end: sweep]
ach0 = c.EXH["ach_base_per_h"]
lv0 = ach0 / 3600.0
A0 = m.air_steady_activity(P, lamA, lv0)
r.line()
r.kv("base ACH", ach0, ".1f", "1/h")
r.kv("steady activity at base ACH", A0, ".4e", "Bq")
r.kv("steady concentration at base ACH", A0 / V, ".4e", "Bq/m3")
r.kv("build-up time constant at base ACH", 1.0 / (lamA + lv0), ".1f", "s")
# [start: beam]
# one beam day: 2 h of beam (Chapter 32)
T_beam = float(c.BEAM["hours_per_day"]) * 3600.0
N_eob = m.air_build_atoms(P, lamA, lv0, T_beam)
A_eob = lamA * N_eob
r.kv("beam duration (Chapter 32 register)", T_beam / 3600, ".1f", "h")
r.kv("activity at end of beam, base ACH", A_eob, ".4e", "Bq")
r.kv("  share of the steady value", A_eob / A0, ".4f")
# activity left in the room after t minutes with ventilation still running
for tmin in (10, 30, 60):
    r.kv(f"room activity {tmin} min after beam, vent running",
         A_eob * math.exp(-(lamA + lv0) * tmin * 60), ".4e", "Bq")
r.kv("room activity 30 min after beam, vent OFF",
     A_eob * math.exp(-lamA * 1800), ".4e", "Bq")
# atoms made per beam day and share that decays inside, to the exhaust, then
# downstream
atoms_made = P * T_beam
V_["after"] = {t: A_eob * math.exp(-(lamA + lv0) * t * 60) for t in (10, 30, 60, 120)}
V_["A_eob"] = A_eob
r.kv("Ar-41 atoms made in one beam day", atoms_made, ".4e")
# integral of N over beam + afterwards (to infinity)
k = lamA + lv0
intN = P / k * (T_beam - (1 - math.exp(-k * T_beam)) / k) + N_eob / k
exhausted = lv0 * intN
inside = lamA * intN
r.kv("  decays inside the room (beam + after)", inside, ".4e")
r.kv("  atoms leaving by the exhaust", exhausted, ".4e")
r.kv("  check: inside + exhausted = made", (inside + exhausted) / atoms_made,
     ".6f")
# [end: beam]
r.save(c.out("l_air"))
r = c.Report()
# [start: delay]
# exhaust delay
Qex = V * ach0                                                    # m3/h
Vd = c.EXH["delay_volume_m3"]
td = Vd / Qex * 3600.0
r.kv("exhaust flow at base ACH", Qex, ".1f", "m3/h")
r.kv("delay volume (teaching)", Vd, ".1f", "m3")
r.kv("plug-flow delay time", td, ".1f", "s")
sp = m.survive_plug(lamA, td)
sm = m.survive_mixed(lamA, td)
V_["delay"] = {n: [m.survive_plug(c.lam_half(n), td), m.survive_tanks(c.lam_half(n), td, 4), m.survive_mixed(c.lam_half(n), td), math.log(10) / c.lam_half(n) / 60] for n in ("Ar-41", "N-13", "O-15")}
V_["td"] = td
r.kv("Ar-41 surviving a plug delay", sp, ".5f")
r.kv("Ar-41 surviving a mixed tank", sm, ".5f")
r.kv("  decays removed by delay: plug", (1 - sp) * 100, ".3f", "%")
r.kv("  decays removed by delay: mixed", (1 - sm) * 100, ".3f", "%")
r.line()
r.line("short-lived products: share surviving the same delay")
rows2 = []
for nuc in ("Ar-41", "N-13", "O-15"):
    lam = c.lam_half(nuc)
    rows2.append((nuc, lam, m.survive_plug(lam, td),
                  m.survive_tanks(lam, td, 4), m.survive_mixed(lam, td)))
r.table(["nuclide", "lam 1/s", "plug", "4 tanks", "1 tank"],
        [list(x) for x in rows2], ["", ".4e", ".5f", ".5f", ".5f"])
# the delay time needed for a factor of 10 and 100 on each, plug
for nuc in ("Ar-41", "N-13", "O-15"):
    lam = c.lam_half(nuc)
    r.kv(f"plug delay for a factor 10, {nuc}", math.log(10) / lam / 60, ".2f",
         "min")
    r.kv(f"mixed-tank tau for a factor 10, {nuc}", 9.0 / lam / 60, ".2f",
         "min")
# [end: delay]
V_["both"] = [lv0 / (lamA + lv0), sp, lv0 / (lamA + lv0) * sp]
r.kv("room and duct in a row: atoms leaving the room; surviving the duct; reaching the stack", ", ".join(f"{x:.3f}" for x in V_["both"]), "", "")
r.save(c.out("l_exhaust"))
r = c.Report()
# [start: thresh]
# thresholds: which air products can the neutrons make
me = c.ME
Q_14N = me("N-14") - me("N-13") - me("n")
Q_16O = me("O-16") - me("O-15") - me("n")
th_N = m.threshold_nxn(Q_14N, 14.0)
th_O = m.threshold_nxn(Q_16O, 16.0)
r.kv("Q of 14N(n,2n)13N", Q_14N, ".4f", "MeV")
r.kv("threshold 14N(n,2n)13N", th_N, ".3f", "MeV")
r.kv("Q of 16O(n,2n)15O", Q_16O, ".4f", "MeV")
r.kv("threshold 16O(n,2n)15O", th_O, ".3f", "MeV")
# neutron spectrum of the water target (Chapter 32's route, the same cross
# section and stopping power)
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
frN, _ = m.spectrum_average(eps, w, Qpn, 18.0, th_N)
frO, _ = m.spectrum_average(eps, w, Qpn, 18.0, th_O)
frN10, _ = m.spectrum_average(eps, w, Qpn, 18.0, 10.2445)
mean_en = sum(wi * sum(m.lab_interval(e, Qpn, 18.0)) / 2 for e,
              wi in zip(eps, w)) / sum(w)
emax = max(m.lab_interval(e, Qpn, 18.0)[1] for e in eps)
r.kv("proton energy entering the water (Chapter 28 key)", Ein, ".3f", "MeV")
V_["thr"] = dict(N=th_N, O=th_O, share=frN, mean=mean_en, emax=emax)
r.kv("Q-value 18O(p,n)18F", Qpn, ".4f", "MeV")
r.kv("mean neutron energy (yield-weighted)", mean_en, ".3f", "MeV")
r.kv("largest neutron energy in the table", emax, ".3f", "MeV")
r.kv("share of neutrons above the 14N(n,2n) threshold", frN, ".5f")
r.kv("share of neutrons above the 16O(n,2n) threshold", frO, ".5f")
r.kv("share of neutrons above the 16O(n,p) threshold 10.2445", frN10, ".5f")
# [end: thresh]
whole = c.S_MAIN / c.Q_WALL
V_["thr"]["pub"] = {k: c.pub_above(k, th_N) / c.pub_total(k) for k in ("MCNP6", "FLUKA")}
V_["thr"]["pub_ratio"] = {k: c.pub_above(k, th_N) / (frN * c.S_MAIN / c.PPS) for k in ("MCNP6", "FLUKA")}
for k_, x_ in V_["thr"]["pub"].items():
    r.kv(f"{k_}, whole target: share above the 14N(n,2n) threshold; number against the main-reaction model", f"{x_:.5f}; {V_['thr']['pub_ratio'][k_]:.3f}", "", "")
r.kv("last bin edge of the published spectra", float(c._EDGE[-1]), ".3f", "MeV")
r.kv("the same shares counted on ALL neutrons of the water target", f"{frN * whole:.4f} / {frN10 * whole:.4f}", "", "")
r.save(c.out("l_thresh"))
c.save_values("air", V_)
