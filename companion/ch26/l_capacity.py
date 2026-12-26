"""Lessons sec-ch26-h-capacity and -h-demand: isotope capacity per cycle of
the HRR positions against demand. The capture RATE of Chapter 25 is multiplied by
S = G F_inc (self-shielding, flux around the target) and by the mutual factor of a
2 x 2 layout; the ACTIVITY then follows from Chapter 25's own two-step solution (its
functions are called, eq-ch25-two-step), because a shielded target is also used up more
slowly: activity is not proportional to the rate. For I-131 and Cu-64 the target is not
used up and the two are proportional.

    python companion/ch26/l_capacity.py
"""
from __future__ import annotations

import json
import re
import math
import os

import numpy as np

import l_resonance as res
from l_resonance import body_rates as _body_rates
from l_positions import slot_mean_cos

from common import (COMP, HERE, Report, atomic_weight, data, density, element_xs, model, n_density, save, sigma, t26,
                    water_two_group, BARN, lu_pellet_n176, lu_pellet_xs, lu2o3_molar,
                    return_number, spectrum)
from homayoun.chapters import load

W = water_two_group()
CACHE: dict = {}
D2, L2 = W["D2"], W["L2"]
H25 = json.load(open(os.path.join(COMP, "ch25", "expected", "handover.json"), encoding="utf-8"))

def printed(ch: int, fname: str, label: str) -> float:
    """Read one printed result of another chapter's program by its label (the owner's
    output file, not a retyped literal): 'label ..... value'."""
    path = os.path.join(COMP, f"ch{ch:02d}", "expected", fname)
    for ln in open(path, encoding="utf-8"):
        if ln.startswith(label):
            return float(re.search(r"\.{2,}\s*(-?[0-9.]+(?:e[-+]?[0-9]+)?)", ln).group(1))
    raise KeyError(f"{label!r} not in {path}")


C14_FPD = printed(14, "l_hrr_cycle.txt", "full-power days per cycle")                 # Chapter 14
OUTAGE_D = printed(14, "l_hrr_cycle.txt", "teaching outage between cycles")           # Chapter 14 (tag c)
CYCLES_A = printed(14, "l_hrr_cycle.txt", "cycles per year")                          # Chapter 14
LU_DOSES_A = printed(5, "we5_lcod.txt", "therapy doses per year (teaching)")          # Chapter 5
LU_DOSE_GBQ = float(data.reg("receptor.therapy_activity_GBq"))                        # Chapter 5 (A-087)
H = {k: data.half_life(k, "h") for k in ("Lu-177", "I-131", "Cu-64")}                  # half-lives, hours


def h25(key: str) -> float:
    return float(H25[key]["value"])


# Chapter 25 owns the target masses, enrichment and irradiation times: read by name
B25 = {
    "Lu": "lu_direct.Lu-177.phi_th_trap.basis.",
    "Te": "i131_te.I-131.phi_th_trap.basis.",
    "Cu": "cu_ng.Cu-64.phi_th_trap.basis.",
}


def basis(k: str, what: str) -> float:
    return h25(B25[k] + what)


def lu_activity(s_rate: float, t_del_h: float) -> dict:
    """Lu-177 of the Chapter 25 direct target at delivery when the capture rate (and the
    burn-out rate) is multiplied by s_rate: Chapter 25's two-step solution (eq-ch25-two-step)."""
    m25 = load(25, "model")
    c25 = load(25, "common")
    d = c25.lu_direct("trap")
    n0 = m25.atoms_in(d["mass_mg"] * 1e-3, "Lu-176", d["theta176"], "Lu")
    r, b = d["r176"] * s_rate, d["burn"] * s_rate
    p = r * (1.0 - d["bm"])
    n = m25.two_step(n0, p, r, d["lam177"] + b, d["t_irr"])
    eob = d["lam177"] * n
    return dict(eob=eob / 1e9, deliv=eob * math.exp(-d["lam177"] * t_del_h * 3600.0) / 1e9,
                used=1.0 - math.exp(-r * d["t_irr"]), n0=n0, r=d["r176"])


def mc_lu(n: int, seed: int) -> tuple[float, float]:
    """S of the Lu target by the reversed Monte Carlo of model.mc_born_inside (energies drawn
    from the thin capture spectrum of Lu-176), infinite cylinder: an answer without the
    closures and without the return table. Returns (S, standard error)."""
    lx = lu_pellet_xs(basis("Lu", "theta_Lu176"))
    r = float(t26("capacity")["lu_target"]["radius_cm"])
    if "Lu-176" not in CACHE:
        CACHE["Lu-176"] = res.curves("Lu-176", upper=1.0e4)
    e, cap, tot, _ = CACHE["Lu-176"]
    w = res.flux(e, "trap") * cap
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(e))])
    rng = np.random.default_rng(seed)
    en = np.interp(rng.random(n), cdf / cdf[-1], e)
    sc = np.interp(en, e, cap)
    st = np.maximum(np.interp(en, e, tot), sc)
    sa = lx["n176"] * sc * BARN + lx["bg_a0"] * np.sqrt(model.E_2200 / en)
    ss = lx["n176"] * (st - sc) * BARN + lx["bg_s"]
    ok = model.mc_born_inside([(0.0, 0.0)], r, math.inf, sa, ss, en < res.E_CD, D2, W["Sa2"], rng)
    return float(ok.mean()), float(ok.std() / math.sqrt(n))


def target(name: str) -> dict:
    """Shielding of one teaching target: (G, P, F_inc = S/G, S)."""
    c = t26("capacity")
    if name == "Lu":
        t = c["lu_target"]
        n = lu_pellet_n176(basis("Lu", "theta_Lu176"))
        rho_t = float(data.reg("ch23.target_props")["Lu2O3"]["density"]) * float(t26("bodies")["lu_rel_density"])
        nuc, shape, r = "Lu-176", "cyl", t["radius_cm"]
    elif name == "Te":
        t = c["i131_target"]
        rho = (float(data.nuclear()["data_ch23"]["materials"]["TeO2"]["density"]["value"])
               * float(data.reg("ch23.targets")["TeO2"]["rel_density"]))   # Chapter 23 pellet density
        nuc, shape, r = "Te-130", "cyl", t["radius_cm"]
        rho_t = rho
        # [start: sigma]
        # one formula unit TeO2 = one natural Te atom and two O atoms
        m = atomic_weight("Te") + 2 * atomic_weight("O")
        n_te = n_density(rho, m, 1.0)     # formula units (= Te atoms) per cm3
        n = n_te
        # Sigma_a of the body = sum over EVERY absorber of the formula unit
        # (natural Te and two O); Te-130 alone would give a far smaller value
        xs_a = element_xs("Te", "sigma_a") + 2 * element_xs("O", "sigma_a")
        xs_s = (element_xs("Te", "sigma_s_bound")
                + 2 * element_xs("O", "sigma_s_bound"))
        sa_m = n_te * xs_a * BARN
        ss_m = n_te * xs_s * BARN
        # [end: sigma]
    else:
        t = c["cu_target"]
        rho = float(data.nuclear()["data_ch23"]["materials"]["Cu"]["density"]["value"])
        rho_t = rho
        n = n_density(rho, atomic_weight("Cu"), 1.0)
        nuc, shape, r = "Cu-63", "cyl", t["radius_cm"]
        sa_m = n * element_xs("Cu", "sigma_a") * BARN       # natural Cu (Cu-63 and Cu-65)
        ss_m = n * element_xs("Cu", "sigma_s_bound") * BARN
    bg = (0.0, 0.0)
    if name == "Lu":
        # Sigma_a of the pellet sums EVERY absorber (Lu-176, Lu-175, 1.5 O per Lu): the same
        # rule as the Te and Cu bodies. The Lu-176-only value the earlier version published
        # is kept below (s_176) only as the quantified difference.
        sa_176 = n * sigma(nuc, "sigma_a") * BARN
        ss_176 = n * sigma(nuc, "sigma_s_bound") * BARN
        lx = lu_pellet_xs(basis("Lu", "theta_Lu176"))
        sa_m, ss_m = lx["sa"], lx["ss"]
        bg = (lx["bg_a0"], lx["bg_s"])

    def shield(sa: float, ss: float, bg: tuple) -> dict:
        st = sa + ss
        pc = model.p_collide(shape, r, st)
        pa = model.p_absorb(pc, sa / st, st * model.mean_chord(shape, r))
        g = model.g_thermal_maxwell(shape, r, sa, ss, 311.15)
        g_1v = g
        if name == "Lu":
            # Lu-176 is not 1/v (0.14 eV level, g = 1.83): use the energy-dependent
            # lump integral of l_resonance on the trap spectrum (thermal + resonance).
            q = res.body_rates(dict(nuc=nuc, shape=shape, size=r, n=n, bg_a0=bg[0], bg_s=bg[1]), "trap", CACHE)
            g = (q["th_shd"] + q["ep_shd"]) / (q["th_thin"] + q["ep_thin"])
        ret = return_number(r)
        if name == "Lu":
            q2 = res.body_rates(dict(nuc=nuc, shape=shape, size=r, n=n, bg_a0=bg[0], bg_s=bg[1]), "trap", CACHE, ret)
            s_all = (q2["th_shd"] + q2["ep_shd"]) / (q2["th_thin"] + q2["ep_thin"])
            p_mean = pa
        else:
            s_all = model.g_thermal_maxwell(shape, r, sa, ss, 311.15, ret=ret)
            p_mean = pa
        return dict(sa=sa, p=p_mean, g=g, g_1v=g_1v, finc=s_all / g, s=s_all, ret=ret,
                    f_2200=model.incident_factor(pa, ret),
                    f_robin=1.0 / (1.0 + pa * model.return_number_diffusion(r, D2, L2)))

    out = dict(name=name, nuc=nuc, r=r, rho=rho_t, ss=ss_m, **shield(sa_m, ss_m, bg))
    if name == "Lu":
        out["sa_176"] = sa_176                              # Lu-176 alone (the retired basis)
        out["s_176"] = shield(sa_176, ss_176, (0.0, 0.0))["s"]
        out["share_other"] = lx["share_other"]
    return out


def place_factors() -> tuple[float, float]:
    """Flux at one place of the 2 x 2 layout over the trap mean, empty trap: with the peak of
    this chapter's trap model, and with the same shape scaled to the flatter ANL peak. The
    printed results of l_depression.py are read, not computed again."""
    here = printed(26, "l_array.txt", "each place of the 2 x 2")
    peak = printed(26, "l_trap.txt", "centre/average: this model")
    anl = printed(26, "l_trap.txt", "centre/average: ANL")
    return here, 1.0 + (here - 1.0) * (anl - 1.0) / (peak - 1.0)


def epi_share(k: str, tg: dict) -> float:
    """Share of the captures of one target made above 0.5 eV in the trap (thin for Te, Cu)."""
    f = spectrum("trap")[1]
    if k == "Lu":
        lx = lu_pellet_xs(basis("Lu", "theta_Lu176"))
        q = _body_rates(dict(nuc="Lu-176", shape="cyl", size=tg["r"], n=lx["n176"], bg_a0=lx["bg_a0"], bg_s=lx["bg_s"]),
                        "trap", CACHE, tg["ret"])
        return q["ep_shd"] / (q["th_shd"] + q["ep_shd"])
    s0, i0 = sigma(tg["nuc"], "sigma_g"), sigma(tg["nuc"], "I_g")
    return i0 / f / (s0 + i0 / f)


def finite() -> dict:
    """Real-length factors written by l_finite.py (Monte Carlo of the real cylinders)."""
    with open(os.path.join(HERE, "expected", "finite.json"), encoding="utf-8") as fh:
        return json.load(fh)


def array_factor(tg: dict, n_lat: int, sp: float) -> float:
    pts = {1: [(0, 0)], 4: [(-sp / 2, -sp / 2), (sp / 2, -sp / 2), (-sp / 2, sp / 2), (sp / 2, sp / 2)]}[n_lat]
    f = model.solve_incident(pts, tg["r"], tg["p"], tg["ret"], D2, L2)
    return float(np.mean(f)) / model.incident_factor(tg["p"], tg["ret"])


def main() -> None:
    c = t26("capacity")
    sch = data.reg("ch25.schedule")
    dv = data.reg("ch25.delivery")
    sp = float(t26("layouts")["spacing_cm"])
    n_lat, n_ax = int(c["capsule_sites_trap"]), int(c["axial_slots"])
    slot_mid, slot_out = slot_mean_cos(-10.0, 10.0), slot_mean_cos(10.0, 30.0)   # eq-ch26-slot
    avg = (slot_mid + 2 * slot_out) / 3
    slots = [slot_mid / avg, slot_out / avg, slot_out / avg]

    # ---- yields per capsule
    cases = {
        "Lu": dict(iso="Lu-177", key="lu_direct.Lu-177.phi_th_trap.delivery.A_GBq", scale=sch["unit_lu_mg"] / basis("Lu", "target_mass_mg"), tirr=basis("Lu", "t_irr_d"), deliv=sch["deliv_lu_h"], decay=False),
        "Te": dict(iso="I-131", key="i131_te.I-131.phi_th_trap.eob.A_GBq", scale=sch["unit_te_g"] * 1000.0 / basis("Te", "target_mass_mg"), tirr=basis("Te", "t_irr_d"), deliv=sch["deliv_i_h"], decay=True),
        "Cu": dict(iso="Cu-64", key="cu_ng.Cu-64.phi_th_trap.eob.A_GBq", scale=sch["unit_cu_mg"] / basis("Cu", "target_mass_mg"), tirr=basis("Cu", "t_irr_d"), deliv=sch["deliv_cu_h"], decay=True),
    }
    rep = Report()
    rep.line("Shielding factors of the three teaching targets (thermal, 38 C)")
    rows = []
    tg = {k: target(k) for k in cases}
    for k, t in tg.items():
        af = array_factor(t, 4, sp)
        t["af"] = af
        rows.append([k + " " + t["nuc"], t["r"], t["sa"], t["p"], t["g"], t["ret"], t["finc"], t["s"], af])
    rep.table(["target", "R cm", "Sigma_a", "P", "G", "r", "F_inc", "S", "4-arr"], rows,
              ["", ".3f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    rep.line("G: Lu = energy-dependent lump (thermal + resonance, trap spectrum);")
    rep.line("Te, Cu = Maxwell 1/v. S = G F_inc multiplies the Ch 25 capture RATE;")
    rep.line("F_inc = S/G with 1/(1 + P r) inside the energy average; P at 2200 m/s")
    rep.line("4-arr = mean mutual factor of a 2 x 2 layout (infinite medium, 2.2 cm)")
    for k, t in tg.items():
        rep.kv(f"{k}: G if 1/v were right", t["g_1v"], ".4f")
        rep.kv(f"{k}: F_inc by diffusion (Robin)", t["f_robin"], ".4f")
    fin = finite()
    rep.line()
    rep.line("Real length (l_finite.py), used for the capacity; '/ long' = S x 4-arr over")
    rep.line("the same product of infinitely long cylinders")
    rows = []
    for k, t in tg.items():
        o = fin[k]
        t.update(g_real=o["g_real"], s_real=o["s_real"], f_real=o["s_real"] / o["g_real"], af_real=o["mutual_real"], length=o["length_cm"])
        rows.append([k, o["length_cm"], t["g_real"], t["f_real"], t["s_real"], t["af_real"], t["s_real"] * t["af_real"],
                     t["s_real"] * t["af_real"] / (t["s"] * t["af"])])
    rep.table(["target", "L cm", "G", "F_inc", "S", "4-arr", "S x 4", "/ long"], rows, ["", ".3f"] + [".4f"] * 6)
    rep.line()
    lu = tg["Lu"]
    rep.line("Lu target: Sigma_a sums every absorber of the pellet (Lu-176, Lu-175 and")
    rep.line("3 O per 2 Lu). The retired Lu-176-only basis, for the record:")
    rep.kv("Sigma_a, every absorber (used)", lu["sa"], ".4f", "1/cm")
    rep.kv("Sigma_a, Lu-176 only", lu["sa_176"], ".4f", "1/cm")
    rep.kv("share of absorption by Lu-175 and O", 100 * lu["share_other"], ".2f", "%")
    rep.kv("S, Lu-176 only (retired)", lu["s_176"], ".4f")
    rep.kv("change of S, used vs retired (base: retired)", 100 * (lu["s"] / lu["s_176"] - 1), "+.2f", "%")
    rep.line()
    # open item U-050: Lu-176 sigma0 and I0 differ 3.8 % between libraries; the absorber
    # density of Lu-176 stands in for sigma0 (Lu-175 and O unchanged)
    lxs = lu_pellet_xs(basis("Lu", "theta_Lu176"))
    rr = float(t26("capacity")["lu_target"]["radius_cm"])

    def g_lu(f: float) -> float:
        q = _body_rates(dict(nuc="Lu-176", shape="cyl", size=rr, n=lxs["n176"] * f,
                                bg_a0=lxs["bg_a0"], bg_s=lxs["bg_s"]), "trap", CACHE)
        return (q["th_shd"] + q["ep_shd"]) / (q["th_thin"] + q["ep_thin"])
    g_nom = g_lu(1.0)
    rep.line("Sensitivity to the Lu-176 cross section (U-050: 3.8 % between libraries)")
    rep.kv("G nominal", g_nom, ".4f")
    for f in (1.038, 0.962):
        rep.kv(f"G, Lu-176 Sigma_a x {f:.3f}", g_lu(f), ".4f")
        rep.kv("   change (base: G nominal)", 100 * (g_lu(f) / g_nom - 1), "+.1f", "%")
    rep.line()
    mc, se = mc_lu(400000, 26)
    rep.line("Lu target: S by the Monte Carlo of the reversed problem (400000 histories)")
    rep.kv("S chain", lu["s"], ".4f")
    rep.kv("S Monte Carlo", mc, ".4f", f"+- {se:.4f}")
    one = lu_activity(lu["s_real"], sch["deliv_lu_h"])
    full = lu_activity(1.0, sch["deliv_lu_h"])
    rep.kv("one target alone: activity at the end of 7 d", one["eob"], ".1f", "GBq")
    rep.kv("  over the value without self-shielding", one["eob"] / full["eob"], ".4f")
    rep.kv("one target alone: at delivery", one["deliv"], ".1f", "GBq")
    rep.kv("one target alone: Lu-176 used", 100 * one["used"], ".2f", "%")
    rep.line()
    rep.line("Lu target seen as Lu-176 only is used up: G at the end of 7 d")
    a0 = lu_activity(lu["s_real"] * lu["af_real"], sch["deliv_lu_h"])
    lx = lxs
    n_end = lx["n176"] * (1.0 - a0["used"])
    q = _body_rates(dict(nuc="Lu-176", shape="cyl", size=rr, n=n_end, bg_a0=lx["bg_a0"], bg_s=lx["bg_s"]), "trap", CACHE, lu["ret"])
    s_end = (q["th_shd"] + q["ep_shd"]) / (q["th_thin"] + q["ep_thin"])
    rep.kv("Lu-176 used in 7 d with S x array", 100 * a0["used"], ".2f", "%")
    rep.kv("S at the end, base: S at the start", 100 * (s_end / lu["s"] - 1), "+.1f", "%")
    a1 = lu_activity(0.5 * (s_end / lu["s"] + 1.0) * lu["s_real"] * lu["af_real"], sch["deliv_lu_h"])
    rep.kv("delivery with the mean S instead of the start S", 100 * (a1["deliv"] / a0["deliv"] - 1), "+.1f", "%")
    lu["used"], lu["s_end"], lu["d_mean"] = a0["used"], s_end, a1["deliv"] / a0["deliv"] - 1
    rep.line()
    rep.line("Finite length by the chord rule (isotropic incident flux, 2200 m/s, G of the")
    rep.line("body; infinite cylinder of radius R against the finite cylinder, same R, L)")
    rows = []
    sch_ = data.reg("ch25.schedule")
    oxide = lu2o3_molar() / (2 * atomic_weight("Lu"))        # Chapter 25 states the mass of lutetium
    for k, mg in (("Lu", sch_["unit_lu_mg"] * oxide), ("Te", sch_["unit_te_g"] * 1000.0), ("Cu", sch_["unit_cu_mg"])):
        t = tg[k]
        length = mg * 1e-3 / t["rho"] / (math.pi * t["r"] ** 2)
        g_inf = model.g_from_xs("cyl", t["r"], t["sa"], t["ss"])
        g_fin, lbar = model.g_finite_cyl(t["r"], length, t["sa"], t["ss"])
        rows.append([k, t["r"], length, 4.0 * math.pi * t["r"] ** 2 * length / (2 * math.pi * t["r"] * (length + t["r"])),
                     2 * t["r"], g_inf, g_fin, 100 * (g_fin / g_inf - 1)])
        t["g_fin_change"] = 100 * (g_fin / g_inf - 1)
    rep.table(["target", "R cm", "L cm", "4V/S", "2R", "G inf", "G fin", "change %"], rows,
              ["", ".3f", ".3f", ".4f", ".3f", ".4f", ".4f", "+.2f"])
    rep.line("change % has base G of the infinite cylinder; the rest of the gain of a short")
    rep.line("target is in F_inc (fewer returns) and in the mutual factor (see above)")
    save(rep, "l_shield")

    rep = Report()
    rep.line("Yield per capsule at delivery (GBq) and per cycle")
    rep.line(f"cycle = {C14_FPD} FPD + {OUTAGE_D:.0f} d outage, {CYCLES_A:.3f} cycles/a (Chapter 14)")
    rows, res = [], {}
    for k, cs in cases.items():
        a25_raw = h25(cs["key"])
        a25 = a25_raw * cs["scale"]
        lam = math.log(2) / H[cs["iso"]]
        a_del = a25 if not cs["decay"] else a25 * math.exp(-lam * cs["deliv"])
        t = tg[k]
        # Lu: Chapter 25's two-step solution at the reduced rate; I, Cu: proportional to the rate
        cut = t["s_real"] * t["af_real"]
        per = lu_activity(cut, cs["deliv"])["deliv"] * cs["scale"] if k == "Lu" else a_del * cut
        nb = int(C14_FPD // (cs["tirr"] + dv["turnaround_d"]))
        cap_c = n_lat * sum(slots) * nb * per
        res[k] = dict(slots=slots, a25_raw=a25_raw, mass=basis(k, "target_mass_mg"), a25=a25, a_del=a_del, per=per, nb=nb, cap=cap_c, cs=cs)
        rows.append([cs["iso"], a25, a_del, t["s_real"], t["af_real"], per, nb, n_lat * n_ax * nb, cap_c])
    rep.table(["isotope", "Ch25", "deliv", "S", "array", "per cap", "nb", "slots*nb", "GBq/cyc"],
              rows, ["", ".1f", ".1f", ".4f", ".4f", ".1f", ".0f", ".0f", ".4g"])
    rep.line("Ch25: EOB (Cu-64, I-131) or at delivery (Lu-177), scaled by mass to the Ch 25")
    rep.line("unit masses (10 mg Lu, 20 g TeO2, 500 mg Cu); I-131 ingrowth from Te-131m")
    rep.line("after EOB is NOT counted (this lowers the I-131 capacity)")
    lin = res["Lu"]["a_del"] * tg["Lu"]["s_real"] * tg["Lu"]["af_real"]
    rep.kv("Lu per capsule if activity were proportional to the rate", lin, ".1f", "GBq")
    rep.kv("  the two-step solution over it", res["Lu"]["per"] / lin, ".4f")
    chk = lu_activity(1.0, sch["deliv_lu_h"])["deliv"]
    rep.kv("  check: S = 1 gives Chapter 25's delivery value", chk, ".1f", "GBq")
    w3 = sum(lu_activity(tg["Lu"]["s_real"] * tg["Lu"]["af_real"] * w_, sch["deliv_lu_h"])["deliv"] for w_ in slots)
    rep.kv("  three axial slots, two-step in each, over 3 x mean", w3 / (3 * res["Lu"]["per"]), ".4f")
    rep.line()
    pf = place_factors()
    rep.line("The same capsules with the place factor of the 2 x 2 layout on the thermal")
    rep.line(f"part (NOT contained in the capacity): {pf[0]:.3f} this model, {pf[1]:.3f} ANL peak")
    rows = []
    for k, r_ in res.items():
        e_, cut = epi_share(k, tg[k]), tg[k]["s_real"] * tg[k]["af_real"]
        f_ = [p_ * (1 - e_) + e_ for p_ in pf]
        if k == "Lu":
            g_ = [lu_activity(cut * x_, r_["cs"]["deliv"])["deliv"] * r_["cs"]["scale"] / r_["per"] for x_ in f_]
        else:
            g_ = f_
        r_["place"] = g_
        rows.append([r_["cs"]["iso"], e_, *[y for z in zip([r_["per"] * x_ for x_ in g_], [r_["cap"] * x_ for x_ in g_], [100 * (x_ - 1) for x_ in g_]) for y in z]])
    rep.table(["isotope", "epi share", "per cap", "GBq/cyc", "gain %", "per cap", "GBq/cyc", "gain %"], rows,
              ["", ".3f", ".1f", ".4g", "+.1f", ".1f", ".4g", "+.1f"])
    rep.line("first three: this model's peak; last three: ANL peak")
    te = tg["Te"]["s_real"] * tg["Te"]["af_real"]
    cu = tg["Cu"]["s_real"] * tg["Cu"]["af_real"]
    for k, cut in (("Te", te), ("Cu", cu)):
        e_ = epi_share(k, tg[k])
        rep.kv(f"{k}: epithermal part left unshaded, change", 100 * ((1 - e_) + e_ / cut - 1), "+.1f", "%")
    rep.line()
    m25 = load(25, "common").lu_direct("trap")
    t_s, lt = m25["t_irr"], m25["lam177"] * m25["t_irr"]
    a_, b_ = m25["r176"] * t_s, m25["r176"] * t_s * tg["Lu"]["s_real"] * tg["Lu"]["af_real"]
    k_ = [(math.exp(-x_) - math.exp(-lt)) / (lt - x_) for x_ in (a_, b_)]
    rep.line("Lu by hand (burn-out of Lu-177 left out): R t, lambda t, growth fraction")
    rep.kv("R t without and with shielding", f"{a_:.3f}, {b_:.3f}", "")
    rep.kv("lambda t", lt, ".3f")
    rep.kv("fraction without and with shielding", f"{k_[0]:.3f}, {k_[1]:.3f}", "")
    rep.kv("activity by hand", res["Lu"]["a_del"] * b_ / a_ * k_[1] / k_[0], ".0f", "GBq")
    rep.line()
    rep.line("batches = floor(40.14 / (t_irr + 1 d turnaround)); sites 4 x 3 axial slots")
    rep.line(f"axial weights {slots[0]:.3f} / {slots[1]:.3f} / {slots[2]:.3f} (cos shape; sum 3)")
    save(rep, "l_capacity")

    # ---- demand
    rep = Report()
    rep.line("Demand per cycle against capacity (whole trap given to one isotope)")
    rows = []
    dem = {}
    dem["Lu (Ch 5 basis)"] = ("Lu", LU_DOSES_A * LU_DOSE_GBQ / float(c["lu_loss_processing"]) / CYCLES_A)
    dem["Lu (Ch 25 week)"] = ("Lu", sch["demand_lu_GBq"] * (365.25 / sch["week_d"]) / float(c["lu_loss_processing"]) / CYCLES_A)
    dem["I-131 (Ch 5 basis)"] = ("Te", c["i131_doses_per_week"] * c["i131_dose_GBq"] * (365.25 / 7.0) / float(c["i131_loss_processing"]) / CYCLES_A)
    dem["I-131 (Ch 25 week)"] = ("Te", sch["demand_i131_GBq"] * (365.25 / sch["week_d"]) / float(c["i131_loss_processing"]) / CYCLES_A)
    dem["Cu-64 (Ch 5 basis)"] = ("Cu", c["cu64_doses_per_week"] * c["cu64_dose_GBq"] * (365.25 / 7.0) / float(c["cu_loss_processing"]) / CYCLES_A)
    dem["Cu-64 (Ch 25 week)"] = ("Cu", sch["demand_cu_GBq"] * (365.25 / sch["week_d"]) / float(c["cu_loss_processing"]) / CYCLES_A)
    occ, shares = {}, []
    for nm, (k, d) in dem.items():
        r = res[k]
        nbat = d / r["per"]
        occ[nm] = (d, r["cap"], d / r["cap"], nbat)
        shares.append([nm, 100 * d / r["cap"], 100 * d / r["cap"] / r["place"][1], 100 * d / r["cap"] / r["place"][0]])
        rows.append([nm + (" (c)" if "week" in nm else ""), d, r["cap"], 100 * d / r["cap"], nbat, n_lat * n_ax * r["nb"]])
    rep.table(["demand", "GBq/cyc", "capacity", "% trap", "need nb", "avail"], rows,
              ["", ".4g", ".4g", ".3f", ".1f", ".0f"])
    rep.line("demand = annual delivered activity / (processing yield 0.80) / cycles per year")
    rep.line("% of trap = demand / capacity; capsule-batches = demand / yield per capsule")
    rep.line("Ch 5 basis = the modelled clinical demand (Ch 5 doses; I, Cu planning doses)")
    rep.line("(c) = illustrative Ch 25 scheduling input (A-487), NOT a demand;")
    rep.line("it is shown only as a sensitivity test of the capacity table")
    rep.line()
    rep.line("Share of the trap in percent, and with the place factor of l_capacity.txt")
    rep.table(["demand", "trap mean", "x ANL peak", "x this model"], shares, ["", ".3f", ".3f", ".3f"])
    clin = [s_ for s_ in shares if "Ch 5" in s_[0]]
    rep.table(["three demands together"] + ["", "", ""], [["sum"] + [sum(s_[i] for s_ in clin) for i in (1, 2, 3)]], ["", ".3f", ".3f", ".3f"])
    save(rep, "l_demand")

    # ---- other positions
    rep = Report()
    rep.line("Same target atom at other positions: rate per atom relative to the trap")
    rep.line("(Hogdahl, sigma0 g phi_th + I0 phi_th/f; thin atoms, no shielding)")
    pos = {"flux trap": spectrum("trap"), "in-core": spectrum("in-core"), "graphite": spectrum("graphite"),
           "pneumatic": (float(t26("pneumatic")["phi_th"]), float(t26("pneumatic")["f"]))}
    rows = []
    for nuc, g in (("Lu-176", 1.828), ("Te-130", 1.0), ("Cu-63", 1.0), ("Au-197", 1.0)):
        s0, i0 = sigma(nuc, "sigma_g"), sigma(nuc, "I_g")
        base = (s0 * g + i0 / pos["flux trap"][1]) * pos["flux trap"][0]
        for nm, (ph, f) in pos.items():
            r = (s0 * g + i0 / f) * ph
            rows.append([nuc, nm, ph, r / base, base / r])
    rep.table(["nuclide", "position", "phi_th", "rate/trap", "caps/trap"], rows,
              ["", "", ".2e", ".4f", ".2f"])
    rep.line("last column: capsules needed at that position for one trap capsule's rate")
    save(rep, "l_other")
    return res, tg, occ


if __name__ == "__main__":
    main()
