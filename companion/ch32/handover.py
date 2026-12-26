"""Chapter 32 hand-over (D-929/D-936 schema): every key carries
{value, unit, note, tag, source, retrieved}; note, source, retrieved non-empty.

Tags are AUTHORED, one value at a time (D-932a/D-936):
  a  read from, or a selection/ratio inside, ONE evaluated compilation
  b  printed in a published reference (EXFOR-adopted Atlas value for Ar-40)
  c  none: assumptions live in data/register.d/ch32.yml as A-ids
  m  computed by this book; the note names each input's own tag
Every basis in a note is built from the same variables that compute the value.
KEY NAMES identify the object or the basis, never a computed magnitude.
Writes expected/handover.json and chapters/32/_32-gen-handover.qmd.
"""
from __future__ import annotations

import json
import math
import os
import re

import common as c
import model as m
from homayoun import data
from homayoun.report import ROOT

OUT = os.path.join(ROOT, "companion", "ch32", "expected", "handover.json")
R = c.RETRIEVED
out: dict = {}


def put(key, value, unit, note, tag, source):
    assert note and source and tag in ("a", "b", "c", "m")
    out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                "source": source, "retrieved": R}


def txt(name):
    return c.read_ch(f"companion/ch32/expected/{name}.txt")


def val(name, label):
    return c.printed(f"companion/ch32/expected/{name}.txt", label)


# ------------------------------------------------------------ yardstick
nucs = ["F-18", "C-11", "Ga-68", "Cu-64", "Zr-89", "Tc-99m", "Mo-99", "I-131", "Lu-177",
        "Co-60", "Na-24", "Ar-41", "N-16", "Mn-56", "Al-28", "Fe-59", "Co-57", "Co-58"]
for n in nucs:
    put(f"gammaK.{n}", c.gamma_K(n), "uGy m2/(MBq h)",
        f"{'THE single published name of the F-18 air-kerma-rate constant (the patient lesson reads it by this name); ' if n == 'F-18' else ''}"
        f"unshielded air kerma rate at 1 m per MBq of {n}: sum y E (mu_en/rho)_air /(4 pi) over "
        f"{len(c.lines(n))} photon lines >= 30 keV; lines (a) ENDF/B-VIII.0, mu_en (a) NIST; point source in air",
        "m", "Chapter 32 lesson b2; ENDF/B-VIII.0 decay sublibrary + NIST X-ray coefficients (air)")
put("gammaK.Cs-137_with_Ba-137m", c.gamma_K("Ba-137m") * 0.9469945, "uGy m2/(MBq h)",
    "per MBq of Cs-137 including its Ba-137m daughter (branch 0.9469945 from the ENDF Cs-137 file); same method as gammaK.*",
    "m", "Chapter 32 lesson b2; ENDF/B-VIII.0 decay sublibrary + NIST")
# ------------------------------------------------------------ core
P = float(data.reg("hrr.power")) * 1e6
fpj = float(data.reg("hrr.fissions_per_joule"))
nubar = float(data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"])
F = m.fission_rate(P, fpj)
put("core.fission_rate", F, "1/s",
    f"P = {P/1e6:g} MW times {fpj:.3g} fissions/J; both inputs (b) benchmark (TECDOC-233/643 convention)",
    "m", "Chapter 32 lesson c; register hrr.power, hrr.fissions_per_joule")
put("core.neutron_birth_rate", nubar * F, "1/s",
    f"nu-bar {nubar:.4f} (a, ENDF/B-VIII.0 U-235 thermal) times the fission rate; mixed fissions raise nu-bar by a few percent (not applied)",
    "m", "Chapter 32 lesson c; Chapter 6 data")
born = c.printed("companion/ch23/expected/l_capture_budget.txt", "photons born in the core")
put("core.photon_power_born_in_core", born * F * m.MEV_J / 1e6, "MW",
    f"{born:.3f} MeV per fission (Chapter 23's balance, model result m) times the fission rate",
    "m", "Chapter 23 l_capture_budget output, read by name")
put("core.fast_flux_E_above_0p1MeV.core_edge", c.printed("companion/ch24/expected/l_concrete.txt", "phi(E > 0.1 MeV) at the core edge"),
    "n/(cm2 s)", "read from Chapter 24 (its own model of the benchmark core edge; tag m there); not recomputed here",
    "m", "Chapter 24 l_concrete output, read by name")
# ------------------------------------------------------------ N-16
txt16 = txt("l_d_n16")
put("n16.rate_per_O16_atom", val("l_d_n16", "rate per O-16 atom R"), "1/s",
    "ENDF/B-VIII.0 O-16(n,p) (a) averaged over the Chapter 6 PFNS (a) and scaled by the ANL core-average flux E>5.531 keV (b); "
    "the fission-like shape of the flux above 10 MeV is a teaching assumption (c)", "m", "Chapter 32 lesson d")
put("n16.concentration_core_exit", val("l_d_n16", "activity per cm3 leaving the core"), "Bq/cm3",
    "n_O R (1-exp(-lam t)) with the core transit time = active height / ANL channel speed (both b), half-life 7.13 s (a)",
    "m", "Chapter 32 lesson d")
put("n16.photons_per_decay", m.photons_per_Bq(c.lines("N-16")), "1",
    "sum of ENDF/B-VIII.0 N-16 photon line intensities >= 30 keV and >= 1e-4 (6.129 MeV line 0.670)", "a",
    "ENDF/B-VIII.0 decay sublibrary, dec-007_N_016")
put("n16.hold_time_per_decade", math.log(10) / c.lam("N-16"), "s",
    "ln(10)/lam, half-life 7.13 s (a): the water hold time that lowers the N-16 source by a factor of ten", "m",
    "Chapter 32 lesson d")
# ------------------------------------------------------------ Ar-41
put("ar41.sigma_th_Ar40", data.nuclear()["ar40"]["sigma_th_b"]["value"], "b",
    "absorption cross section at 2200 m/s, 0.660 +- 0.010 b; the same value stands in the NIST neutron table (Sears 1992) and in an EXFOR entry quoting the Atlas",
    "b", "NIST neutron scattering lengths and cross sections (Sears 1992); IAEA-NDS EXFOR entry 14568")
put("ar41.half_life", c.nuc()["Ar-41"]["half_life_s"], "s", "ENDF/B-VIII.0 (109.61 min)", "a",
    "ENDF/B-VIII.0 decay sublibrary, dec-018_Ar_041")
beam = data.reg("ch31.beam")
tube_L = float(beam["tube_length_cm"])
tube_D = float(beam["aperture_cm"][int(c.reg("ar41_tube")["aperture_index"])])
phi_in = c.ho(26, "position.reflector_pitch_4.phi2")
mc_n = re.search(r"histories \.+ ([0-9,]+)", txt("l_d4_offaxis")).group(1)
mc_R = val("l_d4_offaxis", "Monte Carlo ratio (ray tracing)")
mc_se = val("l_d4_offaxis", "  standard error")
R_int = val("l_d4_offaxis", "exact route: integrated / disc, quadrature")
put("ar41.production_rate.open_beam_tube_D_6_cm.section_integrated",
    val("l_d4_offaxis", "Ar-41 per s, cross-section integrated"), "1/s",
    f"PREFERRED of the two open-beam-tube values: isotropic one-sided inlet flux {phi_in:.4e} n/(cm2 s) (Chapter 26 key, m) integrated over the "
    f"whole cross-section of a tube of diameter {tube_D:g} cm and length {tube_L:g} cm (Chapter 31 teaching geometry, c) by the exact distance integral "
    f"(ratio to the axis-disc value {R_int:.7f}; ray-tracing check {mc_R:.5f} +- {mc_se:.5f}, {mc_n} histories); sigma Ar-40 (b, U-311); "
    f"n(Ar-40) = air density (a) x Ar mass fraction (a) x abundance (b; the NIST neutron table gives 99.6 %). Valid for no wall return and an isotropic inlet: wall albedo and inlet angle "
    f"are not known and their direction is not established; scattering and capture in the tube air (mean free path about 20 m) not counted, negligible in the first centimetres where most of it is made",
    "m", "Chapter 32 lesson f2 (l_d4_offaxis)")
put("ar41.production_rate.open_beam_tube_D_6_cm.axis_disc",
    val("l_d2_ar41", "Ar-41 produced per second (disc model)"), "1/s",
    f"FIRST PASS, superseded by .section_integrated: the axis flux of a disc source (inlet {phi_in:.4e} n/(cm2 s), m; diameter {tube_D:g} cm and length "
    f"{tube_L:g} cm, c) applied to the whole cross-section. It runs {1/R_int-1:.1%} above .section_integrated (that base) because the flux is smaller "
    f"near the wall; same sigma (b) and n(Ar-40) as there",
    "m", "Chapter 32 lesson d2")
put("ar41.production_rate.vault_air", val("l_h_cyc", "Ar-41 production in the vault air"), "1/s",
    "vault.thermal_flux.room_balance (m; room size c; an order-of-magnitude estimate, defensible range 0.9e6 to 7e6, so this rate shares a factor of about 4 down and 2 up) times Ar-40 density (a, b), sigma (b) and the air volume; unventilated, production only. Until 2026-12-23 it was 3.915e8, on a flux that counted every neutron as slow inside the room",
    "m", "Chapter 32 lesson h2")
# ------------------------------------------------------------ cyclotron
W18 = data.nuclear()["h218o_neutrons"]
PB = "companion/ch32/expected/l_h4_published.txt"
ONE = c.printed(PB, "this chapter, 18O(p,n)18F only")
PUB = {"lo": W18["yield_measured_quoted"]["iaea_18F_channel"], "hi": W18["yield_simulated"]["FLUKA"]}
KON = "Konheiser et al., arXiv:1903.02453; data doi 10.14278/rodare.114 (CC BY 4.0)"
WB = "whole water target (all channels), 18 MeV protons stopped in water with 97 % O-18, the water alone (no foil, body or collimator)"
for k_, v_, n_ in (("simulated_low", W18["yield_simulated"]["MCNP6"], "simulation with MCNP6"),
                   ("simulated_high", W18["yield_simulated"]["FLUKA"], "simulation with FLUKA"),
                   ("measured_low", W18["yield_measured_quoted"]["iaea_18F_channel"], "the paper says that two measurements (Mendez et al. 2005; Hagiwara et al. 2011) lie close to this value, which is the IAEA yield of the 18F channel alone; those papers were not opened"),
                   ("measured_high", W18["yield_measured_quoted"]["hagiwara_corrected"], "measurement of Hagiwara et al. 2011 with the correction printed in a footnote of the paper, +- 1.03e9; that paper was not opened")):
    put("cyclotron.neutron_yield.whole_water_target." + k_, v_, "1/(s uA)", f"neutrons per second and microampere, {WB}; {n_}. Main reaction only, this chapter: {ONE:.2e}. Simulation and measurement disagree by a factor of 2 to 3: carry both", "b", KON)
for k_, code in (("low", "FLUKA"), ("high", "MCNP6")):
    put(f"cyclotron.neutron_mean_energy.whole_water_target.simulated_{k_}", c.printed_col(PB, code, 4), "MeV", f"mean neutron energy, {WB}; {code}; integrated by this book from the published bins", "b", KON)
    put(f"cyclotron.neutron_share_above_5MeV.whole_water_target.simulated_{k_}", c.printed_col(PB, code, 5), "1", f"share of the neutrons above 5 MeV, {WB}; {code}; integrated by this book from the published bins. The NUMBER above 5 MeV per proton agrees with this chapter's main reaction within 3 %", "b", KON)
put("cyclotron.neutron_rate.O18_water_target_after_foil", val("l_h_cyc", "neutrons per second, one target"), "1/s",
    f"one neutron per 18O(p,n)18F event = F-18 per proton after one foil ({c.ho(28,'yield.O18.F-18.after_foil.per_proton'):.4e}, Chapter 28 m) times the protons per second "
    f"for {c.ho(28,'yield.O18.F-18.18to3MeV.beam_current'):g} uA (c); other neutron sources (foil, target body, collimators) and other channels of 18O and 16O are not included, so it is a LOWER value for the whole machine. Published yields of the whole water target are "
    f"{PUB['lo']/ONE:.1f} to {PUB['hi']/ONE:.1f} times this value: see cyclotron.neutron_yield.whole_water_target.*. IAEA recommended (p,n) cross section since 2026-12-23 (TENDL before: 4.473e11)",
    "m", "Chapter 32 lesson h; Chapter 28 hand-over, read by name")
put("vault.thermal_flux.ceiling_all_slow", val("l_h_cyc", "ceiling, every neutron slow in the room"), "n/(cm2 s)",
    "the same balance with p = 1: every neutron of the source becomes slow INSIDE the room. A ceiling of the model, not an estimate", "m", "Chapter 32 lesson j2")
for tag_, c_ in (("low", 1.33), ("high", 2.80)):
    put(f"vault.thermal_flux.measured_rule_{tag_}", val("l_h_cyc", f"flux with the measured c = {c_:.2f}"), "n/(cm2 s)",
        f"phi = c S / A with the {tag_}est average c measured in concrete rooms for source energies 0.5 to 14 MeV, c = {c_:.2f} (b, Ishikawa, Sugita and Nakamura 1989, Table 1; an average over positions); S is the main reaction only, a lower value",
        "m", "Chapter 32 lesson j2; ishikawa1989")
put("cyclotron.neutron_mean_energy.O18_water_target", val("l_h_cyc", "mean neutron energy, yield-weighted"), "MeV",
    "yield-weighted mean of the isotropic-CM lab energy over the slowing-down path; cross-section table of Chapter 28 (TENDL-2019 shape; only the shape enters a mean), PSTAR (b); no angular distribution. Ground-state F-18 only and 18O(p,n) only: UPPER side; published spectra of the whole target have a mean of 2.7 to 2.9 MeV (cyclotron.neutron_yield.whole_water_target.*)",
    "m", "Chapter 32 lesson h")
put("vault.thermal_flux.room_balance", val("l_h_cyc", "thermal flux from the balance"), "n/(cm2 s)",
    f"4 p S / (A (1 - albedo)); S = cyclotron.neutron_rate x targets, wall area c (A-622); slow albedo {val('l_h_cyc', 'slow albedo of the wall'):.3f} and return fraction p = {val('l_h_cyc', 'slow neutrons given back per fast neutron'):.3f} from Chapter 33's constants of the NIST concrete (m). Not a bound in either direction: c is on the upper side, S is a lower value. With measured c and published S the range is 0.9e6 to 7e6. The coefficient c = phi A / S is {val('l_h_cyc', 'coefficient c = phi A / S of the balance'):.2f}, measured rooms gave 1.33 to 2.80 (Ishikawa et al. 1989, averages over positions). Until 2026-12-23 the value was 2.84e7 (p = 1, assumed albedo 0.90)",
    "m", "Chapter 32 lesson h2")
# ------------------------------------------------------------ spent fuel
CS = {}
for k_, i_ in (("lo", 2), ("hi", 4)):
    CS[k_] = {q: c.printed_col("companion/ch32/expected/l_g5_cs134.txt", q, i_) for q in ("30 d", "1 a", "10 a")}
LAB = {"30_d": "30 d", "1_a": "1 a", "10_a": "10 a"}
rows = {}
for ln in txt("l_g_spent").splitlines():
    p = ln.split()
    if len(p) == 7 and re.fullmatch(r"\d+", p[0]) and p[1] in ("d", "a"):
        rows[p[0] + "_" + p[1]] = [float(x) for x in p[2:]]
for lab, v in rows.items():
    put(f"spent.photon_power_per_element.cooling_{lab}", v[1], "W",
        f"summation of the Chapter 22 network (ENDF/B-VIII.0, a) for one standard element after the ten-cycle history of Chapter 22's register; "
        f"nuclide coverage by line data {v[3]:.3f}; U-239/Np-239 photons not included; no self-absorption in the fuel; fission products only: Cs-134 and Eu-154 (neutron capture) absent" + (f"; Cs-134 would add about {CS['lo'][LAB[lab]]:.0%} to {CS['hi'][LAB[lab]]:.0%} to the air kerma rate (own estimate, l_g5_cs134)" if lab in LAB else ""), "m", "Chapter 32 lesson g; Chapter 22 network")
    put(f"spent.photons_per_s_per_element.cooling_{lab}", v[2], "1/s",
        "same inventory, photons per second from the line data of the covered nuclides", "m", "Chapter 32 lesson g")
# ------------------------------------------------------------ hot cell and patient
put("hotcell.peak_activity.teaching_week", val("l_i_hotcell", "peak total activity"), "GBq",
    "sum of the entries of the teaching week (A-624; FDG batch (c) with its activity ON ARRIVAL, 80 min after the end of bombardment; until 2026-12-24 the end-of-bombardment activity was used; Ch 5-basis demand per cycle (m) divided by weeks per cycle)", "m",
    "Chapter 32 lesson i")
put("hotcell.peak_kerma_yardstick.teaching_week", val("l_i_hotcell", "peak kerma yardstick (one shared cell)"), "Gy/h",
    "sum over entries of A x Gamma_K at 1 m, one shared cell, no shield; FDG activity on arrival (until 2026-12-24: end of bombardment, 4.22e-3). It falls on another day than hotcell.peak_activity", "m", "Chapter 32 lesson i")
G = c.gamma_K("F-18")
from scipy.integrate import quad  # noqa: E402
mu_w = c.printed_col("companion/ch02/expected/photons.txt", "water", 3)
Rt = float(c.reg("patient")["torso_radius_cm"])
# the chord integral printed as the torso equation (the nested midpoint sum differs by +4e-5)
Tesc = quad(lambda y: (1 - math.exp(-2 * mu_w * math.sqrt(max(Rt * Rt - y * y, 0.0)))) / mu_w,
            -Rt, Rt, limit=400)[0] / (math.pi * Rt * Rt)
tg = float(c.reg("comparator_tg108"))
f_soft = val("l_j_patient", "f = water / air (soft-tissue dose per kerma)")
put("patient.self_shield_factor.uncollided_lower", Tesc, "1",
    f"patient-to-bare-point ratio, LOWER member of the bracket: uniform water cylinder of radius {Rt:g} cm (c) with mu {mu_w} /cm (Chapter 2, a), uncollided photons "
    f"only, chord integral of the printed torso equation; scattered photons are not counted, so the true ratio is higher. Carry the bracket "
    f"[this, .comparator_implied], not a point. Applied to gammaK.F-18 it gives the patient air-kerma constant",
    "m", "Chapter 32 lesson l")
put("patient.self_shield_factor.comparator_implied", tg / G, "1",
    f"patient-to-bare-point ratio, published member: comparator_tg108 {tg} uSv m2/(MBq h) (b, quoted by Soliman et al. 2018 and Alfuraih et al. 2021; the report itself was not opened, U-310) over gammaK.F-18 (m: lines (a), mu_en (a)); "
    f"it divides an EFFECTIVE dose by an air kerma, so it is not a pure body factor: TG-108 itself uses 0.143 uSv m2/(MBq h) for the bare point and a body factor 0.64 "
    f"(patient.self_shield_factor.tg108_quoted; Alfuraih et al. 2021). Own Monte Carlo: patient.self_shield_factor.mc_*",
    "m", "Chapter 32 lesson l")
mc = c.load(32, "l_patient_mc").result()[f"{Rt:g}"]
put("patient.self_shield_factor.mc_far", mc["far_all"], "1", f"air kerma of ALL photons, body over bare point, far away and square to the axis; Monte Carlo of a water cylinder of radius {Rt:g} cm and length 155 cm (c), n = {mc['n']}, standard error {mc['se_far']:.4f}", "m", "Chapter 32 lesson l (l_patient_mc)")
put("patient.self_shield_factor.mc_at_1m", mc["near_all"], "1", f"same body, detector 1 m from the axis at mid height; includes the extent of the body as well as absorption and scatter; standard error {mc['se_near']:.4f}", "m", "Chapter 32 lesson l (l_patient_mc)")
tq = data.nuclear()["tg108_quoted"]
put("patient.self_shield_factor.tg108_quoted", tq["body_factor"], "1", "body factor of AAPM TG-108 as quoted in the open full text of Alfuraih et al. 2021 (0.143 uSv m2/(MBq h) for the bare point x 0.64 = 0.092); their own phantom with an FDG distribution gives 0.65. "
    "TG-108 itself was not opened (U-310)", "b", "alfuraih2021, quoting tg108")
px = "companion/ch32/expected/l_puzzle.txt"
put("n16.pipe_kerma_rate.maximum", val("l_d3_pipe", "  kerma there"), "uGy/h", "largest air kerma rate 1 m from the axis of the teaching outlet pipe (30 cm, 40 m, c); line source, no wall, no absorption in the water: UPPER end; lower end = n16.pipe_kerma_rate.maximum_uncollided", "m", "Chapter 32 lesson e2")
put("n16.pipe_kerma_rate.maximum_uncollided", val("l_d3_pipe", "kerma of the uncollided photons, maximum"), "uGy/h", f"the same place, only the photons that cross the water without a collision: {val('l_d3_pipe', 'share uncollided, all rays, at the maximum'):.3f} of the kerma without water, averaged over all points of the pipe and all directions; no wall", "m", "Chapter 32 lesson e2")
put("bolt.kerma_rate.at_exit", c.printed_col("companion/ch32/expected/l_e_struct.txt", "0 ", 5), "uGy/h", "10 g plain steel bolt (0.01 % Co, 1 % Mn, c) after one cycle in the graphite row; Mn-56, Fe-59, Co-60 and Mn-54 (Mn-54 with a declared teaching fast flux of 1e13, A-633)", "m", "Chapter 32 lesson g")
put("bolt.kerma_rate.after_1_a", c.printed(px, "bolt, a year after it came out"), "uGy/h", f"the same bolt a year later; Mn-54 is {c.printed(px, '  of it Mn-54'):.0f} of it with the declared fast flux 1e13 (c), 10 to 60 for 0.5 to 3e13. Until 2026-12-24 without Mn-54: 95.8", "m", "Chapter 32 lesson g")
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
    json.dump(out, fh, indent=1, ensure_ascii=False)
print(len(out), "keys written to", OUT)
