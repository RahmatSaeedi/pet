"""Chapter 24, group g (beryllium): outputs of lessons g-be, g-chain,
g-poison, g-swelling and the plot data of figure ch24-he3.

Reflector position: Chapter 10's slab teaching problem (fresh LEU slab,
transverse leakage of the HRR height) with a beryllium reflector of the
same thickness; the model gives RATIOS to the core average, the absolute
values come from the ANL core averages (D-908).

    python companion/ch24/lessons_g.py
"""
from __future__ import annotations

import math
import os

import numpy as np
import yaml

from common import R, Report, write_csv, model, nuc, edges, chi, \
    core_fast_spectrum, anl_fluxes, ds2_year, data
from homayoun.chapters import load

def RG(key: str):
    """Register value (kept as a name so lessons_h can import it)."""
    return R(key)


M10 = load(10, "model")
S10 = load(10, "slabcase")
SEC_A = 365.25 * 86400.0


def n_be() -> float:
    return model.number_density(RG("materials24.be_props_materion")["rho"],
                                nuc()["atomic_weight"]["Be"]["value"])


def be_slab() -> dict:
    """Be- and water-reflected slabs of Chapter 10's teaching problem."""
    f, refl = S10.mats()
    a, t = S10.test_halfwidth(), S10.thickness()
    out = {"fuel": f, "a": a, "t": t, "be": refl["Be"], "water": refl["water"]}
    for name in ("be", "water"):
        r = out[name]
        k = M10.slab_k(f, r, a, t)
        x = np.linspace(0.0, a + t, 2001)
        p1, p2 = M10.slab_fluxes(f, r, a, t, x, k)
        core = x <= a
        out[name + "_k"] = k
        out[name + "_x"] = x
        out[name + "_p1"] = p1 / (np.trapezoid(p1[core], x[core]) / a)
        out[name + "_p2"] = p2 / (np.trapezoid(p2[core], x[core]) / a)
    return out


def at(sl: dict, name: str, depth: float) -> tuple[float, float]:
    x = sl[name + "_x"]
    i = int(np.argmin(np.abs(x - (sl["a"] + depth))))
    return float(sl[name + "_p1"][i]), float(sl[name + "_p2"][i])


def be_reactions() -> dict:
    nd = nuc()["endf_ch24"]["Be-9"]
    ch = chi()
    fs = core_fast_spectrum("bol")
    sa = np.array(nd["mt107_b"]); s2 = np.array(nd["mt16_b"])
    return {"chi_a": float((sa * ch).sum() / ch.sum()),
            "chi_2n": float((s2 * ch).sum() / ch.sum()),
            "thr_a": nd["mt107_threshold_eV"], "thr_2n": nd["mt16_threshold_eV"],
            "core_a": model.dpa_rate(sa, fs["total"]),
            "core_2n": model.dpa_rate(s2, fs["total"]),
            "phi_gt1": model.fraction_above(edges(), fs["total"], 1e6) * fs["phi_g1"]}


def lesson_be() -> Report:
    sl = be_slab()
    p = RG("materials24.be_props_materion")
    r = Report()
    r.line("Lesson g-be: beryllium against water as a reflector (Ch 10 slab)")
    r.kv("Be density (Materion)", p["rho"], ".2f", "g/cm3")
    r.kv("N(Be)", n_be(), ".4e", "1/cm3")
    for name in ("water", "be"):
        m = sl[name]
        r.kv(f"{name}: D1, Sigma_a1", f"{m.D1:.4f}, {m.Sa1:.4e}")
        r.kv(f"{name}: Sigma_12, Sigma_a2", f"{m.S12:.4e}, {m.Sa2:.4e}")
    r.kv("slab k, water reflector", sl["water_k"], ".5f")
    r.kv("slab k, Be reflector", sl["be_k"], ".5f")
    r.kv("reactivity gained, Be vs water", (1 / sl["water_k"] - 1 / sl["be_k"]) * 1e5, ".0f", "pcm")
    rows = []
    for d in (0.0, 2.0, 3.85, 5.0, 10.0):
        w1, w2 = at(sl, "water", d)
        b1, b2 = at(sl, "be", d)
        rows.append([d, w1, b1, w2, b2])
    r.table(["depth cm", "phi1 water", "phi1 Be", "phi2 water", "phi2 Be"], rows,
            [".2f", ".3f", ".3f", ".3f", ".3f"])
    r.line("fluxes relative to the core averages of the same slab")
    write_csv("diagrams/data/ch24-reflector.csv", ["cm", "w1", "w2", "b1", "b2"],
              [[round(float(d), 2)] + [round(float(v), 4) for v in
               (*at(sl, "water", float(d)), *at(sl, "be", float(d)))] for d in np.arange(0.0, 15.01, 0.25)])
    return r


def lesson_chain() -> tuple[Report, dict]:
    sl = be_slab()
    rx = be_reactions()
    depth = RG("ch24.be_reflector_teaching")["depth_cm"]
    p1, p2 = at(sl, "be", depth)
    f = anl_fluxes("bol")
    y = ds2_year()
    cf = y["fpd_per_year"] / 365.25
    nb = n_be()
    ra, r2 = rx["core_a"] * p1, rx["core_2n"] * p1
    phi2 = f["core_thermal"] * p2
    phi_th = phi2 * RG("ch24.phi_th_over_phi2_reflector")
    s_li = nuc()["neutron_xs"]["nuclides"]["Li-6"]["sigma_a"]["value"]
    s_he = nuc()["neutron_xs"]["nuclides"]["He-3"]["sigma_a"]["value"]
    lam_t = math.log(2) / data.half_life("H-3", "s")
    burn_li = s_li * 1e-24 * phi_th
    burn_he = s_he * 1e-24 * phi_th
    r = Report()
    r.line("Lesson g-chain: transmutation of beryllium (ENDF/B-VIII.0, ANL)")
    r.kv("(n,alpha) threshold", rx["thr_a"] / 1e6, ".3f", "MeV")
    r.kv("(n,2n) threshold", rx["thr_2n"] / 1e6, ".3f", "MeV")
    r.kv("  its Q in the data (n + 2 He-4 breakup)", nuc()["endf_ch24"]["Be-9"]["mt16_Q_eV"] / 1e6, ".4f", "MeV")
    r.kv("fission-averaged sigma(n,alpha)", rx["chi_a"] * 1e3, ".1f", "mb")
    r.kv("fission-averaged sigma(n,2n)", rx["chi_2n"] * 1e3, ".1f", "mb")
    r.kv("core average: rate (n,alpha)/atom", rx["core_a"], ".3e", "1/s")
    r.kv("core average: rate (n,2n)/atom", rx["core_2n"], ".3e", "1/s")
    r.kv("Be position depth into reflector", depth, ".2f", "cm")
    r.kv("phi1 there / core average", p1, ".3f")
    r.kv("phi2 there / core average", p2, ".3f")
    r.kv("reflector: rate (n,alpha)/atom", ra, ".3e", "1/s")
    r.kv("reflector: rate (n,2n)/atom", r2, ".3e", "1/s")
    r.kv("  He-4 share from (n,2n), 2 x 2n / (a + 2 x 2n)", 2 * r2 / (ra + 2 * r2), ".3f")
    # Li-6(n,t)He-4 adds one more alpha per (n,alpha) once Li-6 is at equilibrium
    r.kv("  same, with the Li-6(n,t) alpha at equilibrium", 2 * r2 / (2 * ra + 2 * r2), ".3f")
    r.kv("reflector thermal phi2 (n vbar)", phi2, ".3e", "n/(cm2 s)")
    r.kv("reflector phi_th = 0.8609 phi2", phi_th, ".3e", "n/(cm2 s)")
    r.kv("Li-6 burn rate sigma phi_th", burn_li, ".3e", "1/s")
    r.kv("Li-6 time constant 1/(sigma phi)", 1 / burn_li / 86400, ".1f", "d")
    r.kv("Li-6/Be at equilibrium (full power)", ra / burn_li, ".3e")
    r.kv("Li-6 at equilibrium", ra / burn_li * nb, ".3e", "1/cm3")
    r.kv("He-3 burn rate sigma phi_th", burn_he, ".3e", "1/s")
    r.kv("tritium decay constant", lam_t, ".3e", "1/s")
    # helium per 1e22 n/cm2 (E > 1 MeV), core-average spectrum
    t22 = 1e22 / rx["phi_gt1"]
    he = (rx["core_a"] + 2 * rx["core_2n"]) * t22 * nb
    r.kv("He-4 per Be atom per s, core (a+2x2n)", rx["core_a"] + 2 * rx["core_2n"], ".3e", "1/s")
    r.kv("He per cm3 per 1e22 (E>1 MeV)", he, ".3e", "1/cm3")
    r.kv("same, cm3 at STP per cm3", model.gas_volume_stp(he), ".1f", "cm3")
    r.kv("SAFARI paper (Beeston)", RG("materials24.be_swelling_safari")["he_cm3_stp_per_cm3_per_1e22"], ".1f", "cm3")
    # ten years at the CDR-year average power (capacity factor)
    yrs = RG("ch24.be_reflector_teaching")["years_at_power"]
    ts = np.array([0.25, 0.5, 1, 2, 5, yrs]) * SEC_A
    ch_ = model.be_chain_operation(nb, ra * cf, r2 * cf, burn_li * cf, burn_he * cf, lam_t, ts)
    r.kv("capacity factor (DS-II year)", cf, ".4f")
    rows = [[t / SEC_A, li, tt, h3, h4] for t, li, tt, h3, h4 in
            zip(ts, ch_["Li6"], ch_["T"], ch_["He3"], ch_["He4"])]
    r.table(["years", "Li-6 /cm3", "H-3 /cm3", "He-3 /cm3", "He-4 /cm3"], rows,
            [".2f", ".3e", ".3e", ".3e", ".3e"])
    out = dict(sl=sl, depth=depth, p1=p1, p2=p2, ra=ra, r2=r2, phi_th=phi_th, cf=cf,
               burn_li=burn_li, burn_he=burn_he, lam_t=lam_t, nb=nb, s_li=s_li, s_he=s_he,
               end=ch_, yrs=yrs, rx=rx)
    return r, out


def lesson_poison(o: dict) -> Report:
    """He-3 after a shutdown and its reactivity in the Be-reflected slab
    (thermal absorption added uniformly over the reflector: model change)."""
    li0, t0, he0 = o["end"]["Li6"][-1], o["end"]["T"][-1], o["end"]["He3"][-1]
    outs = RG("ch24.be_reflector_teaching")["outage_d"]
    sl = o["sl"]
    f, be, a, t = sl["fuel"], sl["be"], sl["a"], sl["t"]
    k0 = sl["be_k"]
    # Maxwellian-averaged thermal cross sections for the n vbar group flux
    g = RG("ch24.phi_th_over_phi2_reflector")
    # reflector-average weight of the profile relative to the chosen position
    x = sl["be_x"]; rr = x > a
    w1 = float(np.trapezoid(sl["be_p1"][rr], x[rr]) / t) / o["p1"]
    def drho(n_he3: float, n_li6: float) -> float:
        dsa = (n_he3 * o["s_he"] + n_li6 * o["s_li"]) * 1e-24 * g * w1
        k1 = M10.slab_k(f, M10.with_extra_absorption(be, dsa), a, t)
        return (1 / k0 - 1 / k1), dsa
    r = Report()
    r.line("Lesson g-poison: helium-3 after shutdown (after 10 years at power)")
    r.kv("He-3 at shutdown", he0, ".3e", "1/cm3")
    r.kv("tritium at shutdown", t0, ".3e", "1/cm3")
    r.kv("Li-6 at shutdown", li0, ".3e", "1/cm3")
    r.kv("He-3 equilibrium lam T/(sigma phi)", model.he3_equilibrium(o["lam_t"], t0, o["burn_he"] * o["cf"]), ".3e", "1/cm3")
    r.kv("reflector average / position, phi1", w1, ".3f")
    r.kv("clean Be Sigma_a2 (Ch 10 slab, group 2)", be.Sa2, ".4e", "1/cm")
    # model choice: the chain runs at the time-averaged flux (capacity factor).
    # Cycle-resolved check: tritium fixed, He-3 in its periodic steady state of
    # runs of one cycle at full flux and the outage between them.
    y = ds2_year()
    n_cyc = y["fpd_per_year"] / y["fpd_per_cycle"]
    t_run = y["fpd_per_cycle"] * 86400.0
    t_out = (365.25 / n_cyc - y["fpd_per_cycle"]) * 86400.0
    n_eq_full = o["lam_t"] * t0 / o["burn_he"]
    e_a = math.exp(-o["burn_he"] * t_run)
    he_run = n_eq_full + o["lam_t"] * t0 * t_out * e_a / (1 - e_a)
    he_out = he_run + o["lam_t"] * t0 * t_out
    r.kv("He-3 at shutdown, time-averaged flux (used)", he0, ".3e", "1/cm3")
    r.kv("cycle-resolved: outage between runs", t_out / 86400.0, ".2f", "d")
    r.kv("cycle-resolved: He-3 at the end of a run", he_run, ".3e", "1/cm3")
    r.kv("  vs time-averaged, base time-averaged", (he_run / he0 - 1) * 100, "+.1f", "%")
    r.kv("cycle-resolved: He-3 after an outage", he_out, ".3e", "1/cm3")
    dr0, ds0 = drho(he0, li0)
    r.kv("poison Sigma_a2 at shutdown", ds0, ".3e", "1/cm")
    r.kv("its reactivity (model change)", dr0 * 1e5, ".1f", "pcm")
    r.kv("poison / clean Be Sigma_a2", ds0 / be.Sa2, ".2f")
    r.kv("  same with He-3 at the end of a run", drho(he_run, li0)[0] * 1e5, ".1f", "pcm")
    r.kv("tritium activity at shutdown", o["lam_t"] * t0 / 1e9, ".1f", "GBq/cm3")
    rows = []
    hfir = RG("materials24.hfir_be_outage")
    curve = []
    for d in outs:
        he = float(model.he3_after_shutdown(t0, he0, o["lam_t"], d * 86400))
        dr, ds = drho(he, li0)
        rows.append([d, he, he / he0, ds, dr * 1e5, (dr - dr0) * 1e5])
    r.table(["outage d", "He-3 /cm3", "x at stop", "dSigma_a2", "rho pcm", "vs stop"], rows,
            [".0f", ".3e", ".2f", ".3e", ".1f", ".1f"])
    r.line("rho: all Li-6 + He-3 poison vs clean Be; vs stop: change in the outage")
    r.kv("linear growth lam T0 per day", o["lam_t"] * t0 * 86400, ".3e", "1/cm3/d")
    r.line("HFIR (SCALE, ORNL/TM-2009/188 Table 3), dk/k %:")
    r.line("  " + ", ".join(f"{d} d {v}" for d, v in zip(hfir["outage_d"], hfir["dk_over_k_pct"])))
    days = np.linspace(0, 3650, 121)
    he_c = model.he3_after_shutdown(t0, he0, o["lam_t"], days * 86400)
    for d, he in zip(days, he_c):
        curve.append([d, he / 1e17, drho(float(he), li0)[0] * 1e5])
    write_csv("diagrams/data/ch24-he3.csv", ["days", "he3_1e17", "drho_pcm"], curve)
    return r


def lesson_swelling(o: dict) -> Report:
    sw = RG("materials24.be_swelling_safari")
    rx = o["rx"]
    y = ds2_year()
    lim = RG("ch24.be_fluence_illustrative")
    shares = RG("ch24.be_spectrum_share")
    rep = RG("materials24.be_replacement_reported")
    r = Report()
    r.line("Lesson g-swelling: helium swelling and replacement planning")
    dl = sw["dL_over_L_per_1e22"]
    r.kv("SAFARI linear swelling per 1e22", dl * 100, ".3f", "%")
    r.kv("volume swelling 3 dL/L per 1e22", 3 * dl * 100, ".3f", "%")
    rows = []
    for d in (0.0, 3.85, 7.7):
        p1, _ = at(o["sl"], "be", d)
        phi1 = rx["phi_gt1"] * p1
        per_a = phi1 * y["fpd_per_year"] * 86400
        rows.append([d, p1, phi1, per_a, lim / per_a])
    r.table(["depth cm", "phi1/avg", "phi>1MeV", "fluence/a", "years to lim"], rows,
            [".2f", ".3f", ".3e", ".3e", ".1f"])
    r.kv("illustrative fluence for planning", lim, ".2e", "n/cm2")
    r.kv("core-average phi(E>1 MeV)", rx["phi_gt1"], ".4e", "n/(cm2 s)")
    p_front, _ = at(o["sl"], "be", 0.0)
    p_back, _ = at(o["sl"], "be", 7.7)
    years_front = lim / (rx["phi_gt1"] * p_front * y["fpd_per_year"] * 86400)
    for s in shares:
        r.kv(f"front face, spectrum share x {s:.1f}", years_front / s, ".1f", "years")
    # differential swelling across one 7.7 cm block and the bow of a 60 cm block
    fl_front = lim
    de = dl * (fl_front / 1e22) * (1 - p_back / p_front)
    kappa = de / 7.7
    L = 60.0
    r.kv("strain difference front-back at the limit", de, ".4e")
    r.kv("curvature de/thickness", kappa, ".3e", "1/cm")
    r.kv("bow of a free 60 cm block kappa L^2/8", kappa * L * L / 8 * 10, ".2f", "mm")
    r.kv("reported: Petten replacement", rep["petten_n_cm2"], ".1e", "n/cm2")
    r.kv("reported: BR2 upper value", rep["br2_n_cm2"], ".1e", "n/cm2")
    return r


if __name__ == "__main__":
    lesson_be().save("companion/ch24/expected/l_be_reflector.txt")
    rep, o = lesson_chain()
    rep.save("companion/ch24/expected/l_be_chain.txt")
    lesson_poison(o).save("companion/ch24/expected/l_be_poison.txt")
    lesson_swelling(o).save("companion/ch24/expected/l_be_swelling.txt")
