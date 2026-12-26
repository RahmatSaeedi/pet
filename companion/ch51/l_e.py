"""Lessons e-ar41, e-cloud, e-n16, e-hot. Chapter 32 keys are read by name (Route A)."""
import math

import numpy as np

import common as c
from homayoun import data
from homayoun.report import Report

LN2 = math.log(2.0)
AH, AV = c.R("ar41_hall"), c.R("ar41_vault")
NP, HC = c.R("n16_pipe"), c.R("hotcell")
nuc32 = data.nuclear()["photon32"]["nuclides"]

# ------------------------------------------------------------------ e-ar41
T_ar = c.hv(32, "ar41.half_life")
lam = LN2 / T_ar
P_sec = c.hv(32, "ar41.production_rate.open_beam_tube_D_6_cm.section_integrated")
P_axis = c.hv(32, "ar41.production_rate.open_beam_tube_D_6_cm.axis_disc")
P_vault = c.hv(32, "ar41.production_rate.vault_air")
a_cm, L_cm = 3.0, 600.0
R_closed = (16 * a_cm / (3 * math.pi) - a_cm ** 2 / L_cm) / (2 * (a_cm + L_cm - math.sqrt(L_cm ** 2 + a_cm ** 2)))
r = Report()


def hall(P, V, ach):
    n = ach / 3600.0
    Aeq = lam * P / (lam + n)                    # activity in the room
    C = Aeq / V                                  # Bq/m3
    rel = n * Aeq                                # activity leaving per s, Bq/s
    atoms = n / (lam + n) * P                    # atoms leaving per s
    inside = lam / (lam + n)                     # fraction decaying in the room
    return n, Aeq, C, rel, atoms, inside


r.kv("lambda Ar-41 = ln2 / T1/2 (Ch 32 key)", lam, ".5e", "1/s")
r.kv("P section-integrated (Ch 32 key)", P_sec, ".5e", "1/s")
r.kv("P axis-disc (Ch 32 key)", P_axis, ".5e", "1/s")
r.kv("ratio section / axis", P_sec / P_axis, ".6f")
r.kv("closed form of the section/axis ratio (a = 3, L = 600 cm)", R_closed, ".6f")
r.kv("axis-disc excess over section (base: section)", P_axis / P_sec - 1.0, ".4f")
r.line()
n, Aeq, C, rel, atoms, ins = hall(P_sec, AH["V_hall_m3"], AH["ach_per_h"])
r.kv("hall: n = ACH/3600", n, ".6e", "1/s")
r.kv("hall: equilibrium activity lambda P/(lambda+n)", Aeq, ".4e", "Bq")
r.kv("hall: concentration Aeq / V", C, ".4e", "Bq/m3")
r.kv("hall: activity leaving by the exhaust, n Aeq", rel, ".4e", "Bq/s")
r.kv("hall: atoms leaving per second, n P/(lambda+n)", atoms, ".4e", "1/s")
r.kv("hall: fraction of atoms that decay inside, lambda/(lambda+n)", ins, ".4f")
r.line()
for ach in (0.5, 1.0, 2.0, 4.0, 8.0):
    nn, Ae, CC, rl, at, ii = hall(P_sec, AH["V_hall_m3"], ach)
    r.line(f"ACH {ach:4.1f}  C {CC:9.3e} Bq/m3  exhaust {rl:9.3e} Bq/s")
    r.line(f"         atoms/s {at:9.3e}  decay inside {ii:.4f}")
nn, Ae, Cv, rlv, atv, iiv = hall(P_vault, AV["V_vault_m3"], AV["ach_per_h"])
r.kv("vault: concentration", Cv, ".4e", "Bq/m3")
r.kv("vault: exhaust activity", rlv, ".4e", "Bq/s")
# time to saturation, no ventilation (hall closed)
r.kv("closed hall: time to half of saturation", T_ar, ".1f", "s")
nn0, Ae0, C0, _, _, _ = hall(P_sec, AH["V_hall_m3"], 0.0)
r.kv("closed hall: saturation concentration P/V", C0, ".4e", "Bq/m3")
r.save(c.out("l_e_ar41"))
c.publish(ar_lam=lam, ar_Psec=P_sec, ar_ratio=P_sec / P_axis, ar_Rclosed=R_closed, ar_n=n, ar_Aeq=Aeq, ar_C=C, ar_rel=rel,
          ar_atoms=atoms, ar_inside=ins, ar_Cvault=Cv, ar_relvault=rlv, ar_Csat_closed=C0)

# ------------------------------------------------------------------ e-cloud
r = Report()
a = data.nuclear()["air32"]
rho_air = a["density_g_cm3"] * 1e3      # kg/m3, Chapter 32 air32 (NIST Table 2), read by name
E_gamma_J = nuc32["Ar-41"]["mean_photon_keV"] * 1e3 * 1.602176634e-19
Kdot = C * E_gamma_J / rho_air          # Gy/s
Gam = c.hv(32, "gammaK.Ar-41")          # uGy m2/(MBq h)
r.kv("mean photon energy per Ar-41 decay (Ch 32 data)", nuc32["Ar-41"]["mean_photon_keV"], ".2f", "keV")
r.kv("energy per decay", E_gamma_J, ".5e", "J")
r.kv("concentration from lesson e-ar41", C, ".4e", "Bq/m3")
r.kv("infinite-cloud kerma rate  C E / rho", Kdot * 3600 * 1e6, ".3f", "uGy/h")
r.kv("half-space (ground) value at the surface = half", 0.5 * Kdot * 3600 * 1e6, ".3f", "uGy/h")
r.kv("beta energy per decay (not counted above)", nuc32["Ar-41"]["mean_beta_keV"], ".2f", "keV")
r.kv("ratio mean beta / mean photon energy", nuc32["Ar-41"]["mean_beta_keV"] / nuc32["Ar-41"]["mean_photon_keV"], ".3f")
r.kv("Gamma_K Ar-41 (Chapter 32 key)", Gam, ".5f", "uGy m2/(MBq h)")
# energy balance line by line (>= 30 keV lines only, as in the Chapter 32 constant)
lines = nuc32["Ar-41"]["lines"]
Kline = sum(C * y * E_keV * 1e3 * 1.602176634e-19 / rho_air for E_keV, y in lines)
r.kv("energy balance over the two listed lines", Kline * 3600 * 1e6, ".3f", "uGy/h")
r.kv("fraction of the mean photon energy carried by those lines", Kline / Kdot, ".5f")
Eg, mu = np.array(a["E_MeV"]), np.array(a["mu_en_rho_cm2_g"])
mu_main = float(np.exp(np.interp(np.log(lines[0][0] / 1e3), np.log(Eg), np.log(mu))))        # cm2/g at 1293.64 keV
mu_lin_m = mu_main * rho_air * 1e-3 * 100.0                                                   # 1/m
K_pk = 4 * math.pi * (C * 1e-6) * Gam / mu_lin_m                                              # uGy/h
_air = data.nuclear()["shielding_xs"]["compounds_nist"]["air"]       # Chapter 33 NIST air table, read by name
_cols = _air["columns"]
_Et = np.array([row[_cols.index("E_MeV")] for row in _air["rows"]])
_mt = np.array([row[_cols.index("mu_rho")] for row in _air["rows"]])
mu_tot = float(np.exp(np.interp(np.log(lines[0][0] / 1e3), np.log(_Et), np.log(_mt))))            # cm2/g total
mu_tot_lin_cm = mu_tot * rho_air * 1e-3                                                            # 1/cm
r.kv("total mu/rho of air at 1293.64 keV (Ch 33, log-log)", mu_tot, ".5f", "cm2/g")
r.kv("linear total attenuation (mu/rho) rho", mu_tot_lin_cm, ".4e", "1/cm")
r.kv("linear total attenuation, per metre", mu_tot_lin_cm * 100.0, ".5f", "1/m")
r.kv("mean free path 1/mu", 1.0 / (mu_tot_lin_cm * 100.0), ".1f", "m")
r.kv("mu_en/rho of air at 1293.64 keV (log-log interpolation)", mu_main, ".5f", "cm2/g")
r.kv("linear mu_en = (mu_en/rho) rho", mu_lin_m, ".5f", "1/m")
r.kv("point kernel over the cloud, 4 pi C Gamma_K / mu_en", K_pk, ".3f", "uGy/h")
r.kv("ratio to the energy balance", K_pk / (Kdot * 3600e6), ".4f")
R_h = (3 * AH["V_hall_m3"] / (4 * math.pi)) ** (1.0 / 3.0)
K_sph = K_pk * (1.0 - math.exp(-mu_lin_m * R_h))
r.kv("radius of the sphere with the hall volume", R_h, ".3f", "m")
r.kv("mu_en R", mu_lin_m * R_h, ".5f")
r.kv("kerma at the centre of that cloud sphere", K_sph, ".4f", "uGy/h")
r.kv("same as a fraction of the infinite cloud", K_sph / K_pk, ".5f")
r.kv("small-R limit 4 pi C Gamma_K R", 4 * math.pi * C * 1e-6 * Gam * R_h, ".4f", "uGy/h")
# submersion factor: dose rate scale with ventilation
for ach in (0.5, 2.0, 8.0):
    CC = hall(P_sec, AH["V_hall_m3"], ach)[2]
    r.line(f"ACH {ach:3.1f}: kerma rate scale {CC * E_gamma_J / rho_air * 3600e6:7.3f} uGy/h")
r.save(c.out("l_e_cloud"))
c.publish(cloud_K_uGy_h=Kdot * 3600e6, cloud_E_J=E_gamma_J, cloud_Kpk=K_pk, cloud_mu_main=mu_main, cloud_Ksph=K_sph, cloud_Rh=R_h)

# ------------------------------------------------------------------ e-n16
r = Report()
T_n = nuc32["N-16"]["half_life_s"]
lamn = LN2 / T_n
hold10 = c.hv(32, "n16.hold_time_per_decade")
C0n = c.hv(32, "n16.concentration_core_exit") * 1e6         # Bq/m3
ph = c.hv(32, "n16.photons_per_decay")
GamN = c.hv(32, "gammaK.N-16")
Ap = math.pi * NP["D_m"] ** 2 / 4.0
t_tr = NP["L_m"] / NP["v_m_s"]
surv = math.exp(-lamn * t_tr)
Lneed = hold10 * NP["v_m_s"]
r.kv("lambda N-16 = ln2 / 7.13 s", lamn, ".6f", "1/s")
r.kv("hold time per decade, Chapter 32 key", hold10, ".4f", "s")
r.kv("same, recomputed here as ln10 / lambda", math.log(10) / lamn, ".4f", "s")
r.kv("pipe flow area", Ap, ".6f", "m2")
r.kv("pipe flow rate v A", NP["v_m_s"] * Ap * 3600, ".1f", "m3/h")
r.kv("transit time L/v", t_tr, ".2f", "s")
r.kv("surviving fraction exp(-lambda t)", surv, ".5f")
r.kv("decontamination-like factor 1/surviving", 1 / surv, ".3f")
r.kv("pipe length for one decade at this speed", Lneed, ".3f", "m")
r.kv("pipe volume for one decade", Lneed * Ap, ".4f", "m3")
r.kv("core-exit concentration (Chapter 32 key)", C0n, ".4e", "Bq/m3")
r.kv("concentration at the pipe exit", C0n * surv, ".4e", "Bq/m3")
A_tot = C0n * Ap * NP["v_m_s"] / lamn * (1 - surv)
r.kv("activity held in the pipe", A_tot, ".4e", "Bq")
r.kv("point-source yardstick at 1 m (crude, 60 m pipe)", A_tot * 1e-6 * GamN * 1e-6, ".4f", "Gy/h")
r.kv("photons per decay (Chapter 32 key)", ph, ".5f")
# sensitivity to speed
for v in (1.0, 2.0, 4.0):
    s = math.exp(-lamn * NP["L_m"] / v)
    r.line(f"v = {v:3.1f} m/s : transit {NP['L_m'] / v:5.1f} s, surviving {s:.5f}, factor {1 / s:8.3f}")
r.line()
r.line("N equal mixed tanks in series, total residence time 30 s:")
for N in (1, 2, 4, 10, 30):
    sN = (1.0 / (1.0 + lamn * t_tr / N)) ** N
    r.line(f"N = {N:2d}: surviving {sN:.5f}, factor {1 / sN:7.3f}")
r.line(f"plug flow (N -> infinity): surviving {surv:.5f}, factor {1 / surv:7.3f}")
r.save(c.out("l_e_n16"))
c.publish(n16_lam=lamn, n16_surv=surv, n16_factor=1 / surv, n16_L10=Lneed, n16_V10=Lneed * Ap, n16_Atot=A_tot, n16_yard=A_tot * 1e-12 * GamN)

# ------------------------------------------------------------------ e-hot
r = Report()
W32 = data.reg("ch32.hotcell_week")                                       # Chapter 32: the daily batch of fluorine-18
A_week = W32["fdg_batch_GBq_EOB"] * 1e9 * math.exp(-LN2 * W32["fdg_eob_to_cell_min"] * 60 / c.half_life_s("F-18"))
fa = HC["airborne_fraction"]
nc = HC["ach_per_h"] / 3600.0
Aair = A_week * fa
r.kv("fluorine-18 batch on arrival (Chapter 32 inputs)", A_week, ".4e", "Bq")
r.kv("airborne fraction (register, tag c)", fa, ".1e")
r.kv("activity airborne at once", Aair, ".4e", "Bq")
r.kv("cell n = ACH/3600", nc, ".5f", "1/s")
r.kv("cell concentration just after the puff", Aair / HC["V_cell_m3"], ".4e", "Bq/m3")
r.kv("cell time constant 1/n", 1 / nc, ".1f", "s")
r.line()
for nm in ("F-18", "C-11"):
    Th = c.half_life_s(nm)
    lm = LN2 / Th
    leave = nc / (nc + lm)
    for hold_min in (0.0, 20.0, 60.0):
        S = math.exp(-lm * hold_min * 60.0)
        r.line(f"{nm:5s} T1/2 {Th / 60:6.2f} min  leaves cell {leave:.5f}  hold {hold_min:3.0f} min")
        r.line(f"         survives {S:.4f}  released {Aair * leave * S:.4e} Bq")
r.kv("hold time per decade, F-18 (ln10 T1/2 / ln2)", math.log(10) / (LN2 / c.half_life_s("F-18")) / 60.0, ".1f", "min")
r.kv("hold time per decade, C-11", math.log(10) / (LN2 / c.half_life_s("C-11")) / 60.0, ".1f", "min")
r.kv("hold time per decade, Ar-41", math.log(10) / lam / 60.0, ".1f", "min")
r.save(c.out("l_e_hot"))
c.publish(hot_Aair=Aair, hot_nc=nc)
