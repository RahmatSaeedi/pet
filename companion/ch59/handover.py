r"""Chapter 59 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m);
each note is generated from the variables that compute the value and names each input's tag.  The inputs of
this chapter (register group cyc59, A-1160 ... A-1175) are tag c and live in the register, not here.  ONE key
is deliberately tag c: services.accelerator_classroom_load_kW is an invented sum, so it is NOT tagged m (D-936(b)).
A raw register assumption is never published under tag m: the 1oo1 PFD equals p_channel by definition and is
therefore not a key (read cyc59.interlock.p_channel).  Nothing is a design value, a limit or an adequacy claim.
Raw strings only."""
import json
import math
import os

import numpy as np

import common as c
import model as m

JSON = os.path.join(c.ROOT, "companion", "ch59", "expected", "handover.json")
SRC = ("Chapter 59 teaching models: inputs are the register group cyc59 (A-1160 ... A-1175, tag c) and keys of other chapters read "
       "by name; each note names the tag of every input, and a key's own tag is m unless the note says otherwise")
RET = "2026-12-24"
YR = 365.25 * 86400.0
out = {}


def put(key, value, unit, note, tag="m"):
    out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag, "source": SRC, "retrieved": RET}


# ---- wall and mass
Q32 = c.S_MAIN
S = c.SRC34
goal = c.GOAL_A
interior = c.INTERIOR
roof, slab = c.STR["roof_cm"] / 100.0, c.STR["floor_slab_cm"] / 100.0
tA, tM = c.wall_cm(), c.wall_cm(Q=Q32)
put("wall.zone_a.thickness_cm", tA, "cm",
    f"equal to Chapter 34's vault.wall_concrete.zone_a: its wall function and its source, {c.Q_WALL:.3e}/s from the WHOLE water of both targets (b), goal {goal} mSv/a, "
    f"{S['beam_hours_per_year']:.0f} h/a, lambda {S['lambda_cm']} cm, r_in {S['r_in_m']} m, h*(10) {S['h_pSv_cm2']} pSv cm2 (c)")
put("wall.zone_a.change_from_ch34_placeholder_cm", tM - tA, "cm",
    f"NAME KEPT, MEANING CHANGED 2026-12-24: Chapter 34 has no placeholder any more; this is the change of its wall if ONLY the main reaction is counted, "
    f"with ONE attenuation length for all neutrons (the missing ones are soft and die sooner, so the size is an upper value): "
    f"Chapter 32's {Q32:.4e}/s in place of {c.Q_WALL:.3e}/s (the wall at {tA:.2f} cm becomes {tM:.2f} cm)")
hrs_half = S["beam_hours_per_year"] / 2.0
tA_half = c.wall_cm(hours=hrs_half)
put("wall.zone_a.change_from_half_the_beam_hours_cm", tA_half - tA, "cm",
    f"same function and source; {S['beam_hours_per_year']:.0f} h/a (Chapter 34, c) halved to {hrs_half:.0f}, which is 2 h/day x 5 d/week (Chapter 32, A-623) x 50 weeks "
    f"(this chapter, A-1166, c); the wall goes from {tA:.2f} to {tA_half:.2f} cm; negative = thinner")
t = tA / 100.0
V = m.concrete_volume(interior, t, roof, slab)
Ao, Bo, Ho = m.outer_dims(interior, t, roof, slab)
put("vault.concrete_volume_m3", V, "m3", f"closed box shell, interior {interior} m (Chapter 32, c), wall {tA:.2f} cm, roof {roof*100:.0f} cm and slab {slab*100:.0f} cm (A-1160, c); maze and penetrations ignored")
put("vault.concrete_mass_t", V * c.CONC_RHO, "t", f"volume above times concrete density {c.CONC_RHO} g/cm3 (NIST via Chapter 34, tag a); reinforcement ignored")
put("vault.outer_plan_m2", Ao * Bo, "m2", f"(interior + 2 x {tA/100:.3f} m) in both plan directions")
put("vault.floor_pressure_kPa", m.floor_pressure_kPa(V * c.CONC_RHO + c.PLAN["body_mass_t"], Ao * Bo), "kPa", f"(concrete + {c.PLAN['body_mass_t']} t body (A-1162, c)) x g / outer plan; a number to compare, not a bearing limit")
# ---- air
P = c.ho(32, "ar41.production_rate.vault_air")
lam = c.lam_half("Ar-41")
a, b, hz = interior
Vair = a * b * hz
ach = c.EXH["ach_base_per_h"]
lv = ach / 3600.0
A = m.air_steady_activity(P, lam, lv)
put("air.ar41.steady_activity_Bq", A, "Bq", f"P {P:.4e}/s (Chapter 32, m) lam/(lam+lam_v) with ACH {ach} /h (A-1163, c, a parameter only; 2 /h until 2026-12-24), lam from the book half-life (a); P goes with the {c.FLUX_BASIS}")
put("air.ar41.steady_concentration_Bq_m3", A / Vair, "Bq/m3", f"activity above over {Vair:.0f} m3 (Chapter 32 vault, c); same flux basis as that activity: lower edge, probably 1 to 2 times, at most 4")
td = c.EXH["delay_volume_m3"] / (Vair * ach) * 3600.0
put("air.exhaust.delay_s", td, "s", f"delay volume {c.EXH['delay_volume_m3']} m3 over exhaust flow {Vair*ach:.0f} m3/h (A-1163, c)")
put("air.exhaust.survival_plug.Ar-41", m.survive_plug(lam, td), "1", f"exp(-lam td), td = {td:.0f} s, plug flow")
put("air.exhaust.survival_plug.N-13", m.survive_plug(c.lam_half("N-13"), td), "1", f"exp(-lam td), td = {td:.0f} s, plug flow; half-life from the book (a)")
put("air.exhaust.survival_mixed.N-13", m.survive_mixed(c.lam_half("N-13"), td), "1", f"1/(1+lam tau), tau = {td:.0f} s, one mixed tank")
me = c.ME
Q14 = me("N-14") - me("N-13") - me("n")
Q16 = me("O-16") - me("O-15") - me("n")
put("air.threshold.14N_n2n_MeV", m.threshold_nxn(Q14, 14.0), "MeV", f"-Q (A+1)/A with Q = {Q14:.4f} MeV from AME2020 mass excesses (a)")
put("air.threshold.16O_n2n_MeV", m.threshold_nxn(Q16, 16.0), "MeV", f"-Q (A+1)/A with Q = {Q16:.4f} MeV from AME2020 mass excesses (a); above the largest neutron energy this chapter derives from Chapter 28's proton energy (m, l_air.py); Chapter 32 publishes only the mean neutron energy, not a maximum")
# ---- water (spectrum)
Ein = c.ho(28, "yield.O18.F-18.after_foil.energy_in")
Qpn = me("O-18") + me("H-1") - me("n") - me("F-18")
mO, mp = 17.9991610, 1.00727647
Tth = -Qpn * (1 + mp / mO + abs(Qpn) / (2 * mO * 931.494))
tab = c.M28.sigma_table("O-18(p,n)F-18", Tth)
s_w = c.M28.s_of("water", "pstar")
nn = 800
hh = (Ein - 3.0) / nn
eps = [3.0 + i * hh for i in range(nn + 1)]
w = [c.M28.interp(e, *tab) / s_w(e) for e in eps]
d = c.NUC["o16_np"]
E_tab, S_tab = np.array(d["E_MeV"]), np.array(d["sigma_b"])
fr, sig = m.spectrum_average(eps, w, Qpn, 18.0, float(E_tab[0]), E_tab, S_tab)
T14 = m.threshold_nxn(Q14, 14.0)
frN, _ = m.spectrum_average(eps, w, Qpn, 18.0, T14)
# since 2026-12-24 the three keys stand on the PUBLISHED spectrum of the whole water target (b); the main-reaction model is named beside it
hi, lo = "FLUKA", "MCNP6"
pub = {k: dict(share=c.pub_above(k, float(E_tab[0])) / c.pub_total(k), shareN=c.pub_above(k, T14) / c.pub_total(k), sig=c.pub_fold(k, E_tab, S_tab) / c.pub_total(k)) for k in (hi, lo)}
PB = f"published spectrum of ALL neutrons of the water target (Konheiser et al. 2020, b), {hi} simulation; the {lo} one gives "
PM = f"; Chapter 32's main-reaction model with fluorine always in its ground state gives {{:.4g}} of ITS neutrons and overestimates the tail ({nn} slices of 3 to {Ein:.3f} MeV)"
put("water.neutron_share_above_16O_np_threshold", pub[hi]["share"], "1", PB + f"{pub[lo]['share']:.3g}" + PM.format(fr))
put("air.neutron_share_above_14N_n2n_threshold", pub[hi]["shareN"], "1", PB + f"{pub[lo]['shareN']:.3g}" + PM.format(frN))
put("water.sigma_16O_np_spectrum_average_b", pub[hi]["sig"], "b", "ENDF/B-VIII.0 MT103 table (a, Chapter 32 overlay) averaged over the " + PB + f"{pub[lo]['sig']:.3g} b; the main-reaction model gives {sig:.3g} b")
sig = pub[hi]["sig"]
S1 = c.Q_WALL / float(c.BEAM["n_beams"])
dw = c.CW["d_to_water_m"]
phi = m.flux_point(S1, dw)
n16 = m.water_n_density(c.NUC["shield_attenuation"]["density_g_cm3"]["water"], 2 * c.AW["H"] + c.AW["O"], c.NUC["abundance"]["O-16"]["value"] / 100.0)
rv = n16 * sig * 1e-24 * phi
lam16 = c.lam_half("N-16")
Q = c.CW["flow_L_min"] * 1000 / 60
tau = c.CW["irradiated_volume_L"] * 1000 / Q
Af = m.plug_flow_activity_flow(rv, lam16, tau, Q)
put("water.n16.activity_flow_leaving_field_Bq_per_s", Af, "Bq/s", f"ONE target, all its neutrons {S1:.4e}/s (Chapter 34 source, b) at {dw} m with the mean cross section above ({pub[lo]['sig'] / sig:.2f} of this value with the {lo} spectrum), V {c.CW['irradiated_volume_L']} L, flow {c.CW['flow_L_min']} L/min (A-1167, c); uncollided fluence with no scatter (pushes the value low) and all irradiated water placed at ONE distance (pushes it high); the net direction is not established")
# ---- concrete
phi_w = c.ho(32, "vault.thermal_flux.room_balance")
duty = c.ACT["hours_per_year"] * 3600.0 / YR
T = c.ACT["years"] * YR
sCo = c.NUC["neutron_xs"]["nuclides"]["Co-59"]["sigma_g"]["value"]
lamCo = c.lam_half("Co-60")
lamEu = m.decay_const(c.EU["half_life_a"] * YR)          # Chapter 22 library, evaluated (a)
# ONE note builder for both nuclides, so the basis cannot be present for one and missing for the other
BASIS = (f"{c.FLUX_BASIS}; duty {duty:.5f} = {c.ACT['hours_per_year']:.0f} h/a over a year "
         f"(2 h/day x 5 d/week from Chapter 32, A-623, times 50 weeks of this chapter, A-1166, c), {c.ACT['years']} a; thermal only")


def conc_note(nuclide, kind):
    if nuclide == "Co-60":
        return (f"Co mass fraction {c.TRC['co_'+kind]} (A-1164, c), sigma {sCo} b (a, Atlas via PM2012), half-life from the book (a); " + BASIS)
    return (f"Eu mass fraction {c.TRC['eu_'+kind]} (A-1164, c), Eu-151 share {c.EU['abundance_Eu151']}, sigma {c.EU['sigma_b']:.0f} b and atomic weight "
            f"{c.EU['atomic_weight']} (A-1165; the cross section read in NUREG/CR-3474, 1984, the other two recalled); half-life {c.EU['half_life_a']:.3f} a read from the Chapter 22 decay library "
            f"(ENDF/B-VIII.0, a); " + BASIS)


act = {}
for kind in ("ordinary", "selected"):
    aCo = m.activity_after(m.atoms_per_g(c.TRC["co_" + kind], c.AW["Co"]), sCo, phi_w, lamCo, T, duty)
    aEu = m.activity_after(m.atoms_per_g(c.TRC["eu_" + kind], c.EU["atomic_weight"], c.EU["abundance_Eu151"]), c.EU["sigma_b"], phi_w, lamEu, T, duty)
    act[kind] = (aCo, aEu)
    put(f"concrete.{kind}.co60_surface_Bq_g", aCo, "Bq/g", conc_note("Co-60", kind))
    put(f"concrete.{kind}.eu152_surface_Bq_g", aEu, "Bq/g", conc_note("Eu-152", kind))
# ---- transfer line
EOB = c.ho(29, "liquid.F18.EOB_at_run") * 1e3
Vch = math.pi / 4 * (c.CHAMBER["diameter_mm"] / 10) ** 2 * (c.CHAMBER["length_mm"] / 10)
ell = Vch / (math.pi / 4 * (c.TL["id_mm"] / 10) ** 2 * 100)
aL = EOB / ell
gF = c.ho(32, "gammaK.F-18")
put("line.plug_length_m", ell, "m", f"chamber {Vch:.4f} cm3 (Chapter 29 register, c) over a bore of {c.TL['id_mm']} mm (A-1168, c)")
put("line.activity_per_m_MBq", aL, "MBq/m", f"EOB {EOB/1e3:.2f} GBq (Chapter 29, m) over the plug length")
put("line.bare_kerma_rate_0p5m_uGy_h", m.line_dose_rate(gF, aL, ell, 0.5), "uGy/h", f"Gamma {gF:.6f} (Chapter 32, m) x a_L x 2 arctan(ell/2a)/a at a = 0.5 m; bare")
pr, mu = c.concrete_gp()
for x in (20.0, 30.0):
    T_ = m.line_dose_shielded(gF, aL, ell, 0.5, mu, x, c.bfun, slant=True) / m.line_dose_rate(gF, aL, ell, 0.5)
    put(f"line.cover_{int(x)}cm.transmission", T_, "1", f"slant-integrated, mu {mu:.5f} /cm and G-P buildup both from Chapter 33 (m); infinite-medium buildup: high against a slab, so the cover comes out too thick")
# ---- services
# The four loads are INVENTED classroom values (A-1169, c): their sum is not a computed result and not a wall draw,
# so it is published under tag c, with a name that cannot be mistaken for a facility demand (Chapter 52's U-510 stays open).
Pin = c.SVC["magnet_kW"] + c.SVC["rf_kW"] + c.SVC["ionsource_vacuum_kW"] + c.SVC["aux_kW"]
Pw = c.SVC["to_water_share"] * Pin
put("services.accelerator_classroom_load_kW", Pin, "kW",
    "INVENTED classroom sum of four loads (A-1169, c), NOT a measured or vendor wall draw: it leaves out supply efficiency, chillers and building loads and does NOT close Chapter 52's U-510",
    tag="c")
put("services.cooling_water_flow_L_min", m.water_flow_L_min(Pw, c.SVC["cool_dT_K"], c.SVC["c_p_J_kgK"], c.SVC["rho_kg_m3"]), "L/min", f"{c.SVC['to_water_share']} of {Pin} kW at dT {c.SVC['cool_dT_K']} K (A-1169, c)")
# ---- interlock: the 1oo1 PFD of a demand-based channel IS p_channel (cyc59.interlock.p_channel, A-1170, c), so it is not a key
p, beta = c.ILK["p_channel"], c.ILK["beta"]
put("interlock.pfd_1oo2_with_common_cause", m.pfd_1oo2(p, beta), "1", f"beta p + ((1-beta) p)^2 with p {p} per demand (A-1170, c) and beta {beta} read by name from Chapter 5 (A-083); the relation is Chapter 38's")
# ---- maintenance and decommissioning
shares = dict(c.MNT["share"])
lams = {k: c.lam_half(k) for k in shares}
put("maintenance.time_to_reference_d", m.time_to_rate(c.MNT["reference_rate_uSv_h"], shares, lams, c.MNT["contact_rate_uSv_h_at_EOB"]) / 86400.0, "d", f"mix of {len(shares)} nuclides, half-lives from the book (a), shares and rate {c.MNT['contact_rate_uSv_h_at_EOB']:.0f} uSv/h invented (A-1172, c); reference {c.MNT['reference_rate_uSv_h']:.0f} uSv/h is a classroom value")
Lam, ref = c.ACT["lambda_act_cm"], c.DEC["reference_Bq_g"]
dCo = m.removal_depth_cm(act["ordinary"][0], ref, Lam)
dEu = m.removal_depth_cm(act["ordinary"][1], ref, Lam)
tot = sum(act["ordinary"]) / ref
dSum = Lam * math.log(max(1.0, tot))
DBASIS = (f"ordinary concrete, no wait, {c.ACT['years']} a at {c.ACT['hours_per_year']:.0f} h/a, exponential profile lambda {Lam} cm (A-1166, c), classroom reference {ref} Bq/g "
          f"(A-1173, not a clearance level)")
put("decom.removal_depth_ordinary_no_wait_envelope_cm", dSum, "cm",
    f"SUM RULE since 2026-12-24 (name kept; it was the larger of two single depths): the ratios of Co-60 and Eu-152 to the reference add to {tot:.2f}; alone they would give "
    f"{dCo:.2f} and {dEu:.2f} cm; at twice the flux {Lam * math.log(2 * tot):.1f} cm, at {c.PHI_ALL['model'] / c.PHI:.1f} times {Lam * math.log(tot * c.PHI_ALL['model'] / c.PHI):.1f} cm (Eu-152 half-life {c.EU['half_life_a']:.3f} a from Chapter 22, a; "
    f"sigma, abundance and trace content c): " + DBASIS)

os.makedirs(os.path.dirname(JSON), exist_ok=True)
with open(JSON, "w", encoding="utf-8", newline=chr(10)) as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
r = c.Report()
for k, v in out.items():
    r.kv(k, v["value"], ".5g", v["unit"])
r.save(c.out("handover"))
