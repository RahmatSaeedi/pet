"""Lesson sec-ch23-d-neutron: neutron heating. (1) energy balance of the
fission neutrons in the core water; (2) elastic kerma per gram over the
fission spectrum for water and the targets (eq-ch23-kerma); (3) what is left
at the trap centre (neutron_mc.py, kept result); (4) energy of the reactions
inside the targets themselves.

    python companion/ch23/l_neutron.py
"""
import functools
import json
import math
import os
import re

import numpy as np

import common
from common import COMP, HERE, Report, atomic_weight, data, fission_energy, model, prop, s_n, save, t23, d23
from l_capture import budget
from l_core import core_heating
from photons import COMPOUNDS, muen

BOUND_SIGMA_B = 10.0      # bounding elastic cross section of a heavy nucleus
NA = float(data.constant("NA_per_mol"))
CENTRE_OVER_MEAN = 1.36   # thermal flux, 2 x 2 cm at the axis / trap mean (Ch 17 Monte Carlo)


def _ds2() -> str:
    return open(os.path.join(COMP, "ch18", "expected", "ds2_positions.txt"), encoding="utf-8").read()


def ds2_rate(target: str) -> float:
    """Trap-mean Hogdahl rate per atom from DS-II (Ch 18 owner), thin sample."""
    m = re.search(r"^flux trap\s+\S+\s+\S+\s+(\S+)\s+\S+\s+(\S+)", _ds2(), re.M)
    return float(m.group(1) if target == "Lu-176" else m.group(2))


def phi_th_trap() -> float:
    """Trap-mean thermal flux n_th v0, 1/(cm2 s), read by name from the
    Chapter 10 hand-over (f = 23 since 2026-12-11)."""
    return common.ch10_handover("anl.bol.phi_th.trap_vol_avg.axial_avg")


def to_centre_midplane() -> float:
    """Trap mean -> axis at the middle of the core height: shape across the
    trap (Ch 17) times midplane / axial mean (ANL map)."""
    f = data.reg("hrr_anl.flux_leu_bol")
    return CENTRE_OVER_MEAN / (float(f[5]) / float(f[6]))


@functools.lru_cache(maxsize=None)
def fission_average_loss() -> dict:
    """<sigma_s (1-alpha)/2 E> over the U-235 PFNS above 0.1 MeV, b MeV,
    and <E> of the same part of the spectrum, MeV."""
    p = data.nuclear()["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
    e = np.array([float(x) for x in p["E_eV"]])
    chi = np.array([float(x) for x in p["chi_per_eV"]])
    g = data.nuclear()["endf_ch08"]
    b = np.array([float(x) for x in g["group_bounds_eV"]])
    f = np.geomspace(1.0e5, 1.5e7, 20001)            # fine mesh: the group data are steps
    c = np.interp(f, e, chi)
    grp = np.clip(np.searchsorted(b, f, side="right") - 1, 0, len(b) - 2)
    w = np.trapezoid(c, f)
    out = {"mean_E": np.trapezoid(c * f, f) / w / 1e6}
    for nuc in ("H-1", "O-16"):
        sig = np.array([float(x) for x in g["nuclides"][nuc]["elastic_b"]])[grp]
        awr = float(g["nuclides"][nuc]["awr"])
        out[nuc] = np.trapezoid(c * sig * f / 1e6, f) / w * model.mean_loss_fraction(awr)
        out[nuc + "_sigma"] = np.trapezoid(c * sig, f) / w
    return out


@functools.lru_cache(maxsize=None)
def kerma_table() -> dict:
    """MeV cm2/g per unit flux of fission neutrons, and the ratio to water."""
    fa = fission_average_loss()
    mw = 2 * atomic_weight("H") + atomic_weight("O")
    out = {"water": NA / mw * (2 * fa["H-1"] + fa["O-16"])}
    for comp, form in COMPOUNDS.items():
        mm = sum(n * atomic_weight(el) for el, n in form.items())
        heavy = [el for el in form if el != "O"][0]
        a_h = atomic_weight(heavy) / 1.00866
        out[comp] = NA / mm * (form["O"] * fa["O-16"]
                               + form[heavy] * BOUND_SIGMA_B * model.mean_loss_fraction(a_h) * fa["mean_E"])
    al = d23()["elastic_energy_moment"]["Al-27"]
    out["Al"] = NA / atomic_weight("Al") * float(al["value"]) * model.mean_loss_fraction(atomic_weight("Al") / 1.00866)
    out["Cu"] = (NA / atomic_weight("Cu") * BOUND_SIGMA_B * model.mean_loss_fraction(atomic_weight("Cu") / 1.00866)
                 * fa["mean_E"])
    return {k: (v * 1e-24, v / out["water"]) for k, v in out.items()}


def neutron_power() -> float:
    b = budget()
    e = b["e"]
    return (e["ENP"] + e["END"]) / b["total"] * float(data.reg("hrr.power")) * 1e6


def kept() -> dict:
    return json.load(open(os.path.join(HERE, "data", "neutron_mc.json"), encoding="utf-8"))


def trap_water() -> tuple[float, float]:
    """Neutron heating of water at the trap centre, midplane (W/g), and its
    statistical standard error, from the kept slowing-down Monte Carlo."""
    k = kept()
    g = data.nuclear()["endf_ch08"]
    b = np.array(k["bounds_eV"])
    mid = np.sqrt(b[:-1] * b[1:]) / 1e6
    mw = 2 * atomic_weight("H") + atomic_weight("O")
    ker = np.zeros(len(mid))
    for nuc, n in (("H-1", 2), ("O-16", 1)):
        s = np.array([float(x) for x in g["nuclides"][nuc]["elastic_b"]])
        ker += n * s * model.mean_loss_fraction(float(g["nuclides"][nuc]["awr"])) * mid
    ker *= NA / mw * 1e-24                              # MeV cm2/g
    vol = math.pi * 0.9 ** 2 * 20.0
    a = math.pi * 10.0 / 76.0
    f = neutron_power() / (k["born_eV"] / 1e6) / vol / (math.sin(a) / a)
    q = f * float(np.dot(k["trap_track_cm"], ker))
    bs = [f * float(np.dot(x, ker)) for x in k["trap_batches"]]
    return q, float(np.std(bs, ddof=1) / math.sqrt(len(bs)))


def water_heating() -> dict:
    c = core_heating()
    b = budget()
    e = fission_energy()
    share = (e["ENP"] + e["END"]) / b["total"]
    pw = c["mix"]["partial"]["water"]
    k = kept()
    q_all = share * c["pd"] / pw
    part = k["cells_water_eV"] / k["born_eV"]
    q, se = trap_water()
    return {"share": share, "pw": pw, "q_all": q_all, "q_all_mid": q_all / c["axial"], "part": part,
            "q_core_mid": q_all * part / c["axial"], "trap": q, "trap_se": se, "axial": c["axial"],
            "q_gamma": c["per"]["water"] / c["axial"]}


def self_shield(sigma_r: float, n: int = 400) -> float:
    """Mean flux in an absorbing cylinder / flux outside, isotropic incidence,
    no scattering: (1 - mean transmission) / (Sigma x mean chord 2R)."""
    th = (np.arange(n) + 0.5) / n * math.pi / 2
    al = (np.arange(n) + 0.5) / n * math.pi / 2
    t, a = np.meshgrid(th, al)
    w = np.sin(t) ** 2 * np.cos(a)
    tr = np.sum(w * np.exp(-2 * sigma_r * np.cos(a) / np.sin(t))) / np.sum(w)
    return (1 - tr) / (2 * sigma_r)


@functools.lru_cache(maxsize=None)
def local() -> dict:
    """Energy of the reactions inside the targets at the trap centre, midplane."""
    th = data.nuclear()["neutron_xs"]["nuclides"]
    f = data.reg("spectra06.f_ratio")
    f = float(f[0]) if isinstance(f, list) else 40.0
    tg = t23("targets")
    up = to_centre_midplane()
    te = th["Te-130"]
    r_te = phi_th_trap() * 1e-24 * (float(te["sigma_g"]["value"]) * float(te["g_g"]["value"])
                                    + float(te["I_g"]["value"]) / f) * up
    out = {"f": f, "up": up}
    mte = atomic_weight("Te") + 2 * atomic_weight("O")
    n_te = NA / mte * float(data.abundance("Te-130"))
    rho = prop("TeO2", "density") * float(tg["TeO2"]["rel_density"])
    r = float(tg["TeO2"]["radius_cm"])
    kept_f = min(1.0, muen("TeO2", 1.25) * rho * 4 * r / 3)
    allq = r_te * n_te * s_n("Te-130") * model.MEV_J
    out["Te"] = {"R": r_te, "n": n_te, "sn": s_n("Te-130"), "all": allq, "kept": kept_f, "q": allq * kept_f}
    mlu = 2 * atomic_weight("Lu") + 3 * atomic_weight("O")
    enr = float(data.reg("ch11.targets")["Lu"]["enrichment_Lu176"])
    n_lu = NA / mlu * 2 * enr
    rho = float(data.reg("ch23.target_props")["Lu2O3"]["density"]) * float(tg["Lu2O3"]["rel_density"])
    r = float(tg["Lu2O3"]["radius_cm"])
    thin = ds2_rate("Lu-176") * up
    sig = ds2_rate("Lu-176") / phi_th_trap() * math.sqrt(math.pi) / 2 * math.sqrt(293.6 / 311.15)
    sr = n_lu * rho * sig * r
    ss = self_shield(sr)
    rate = thin * ss
    sn = s_n("Lu-176")
    q_all = rate * n_lu * sn * model.MEV_J
    k_lu = muen("Lu2O3", 1.25) * rho * 4 * r / 3
    t_irr = float(data.reg("ch17.lu177")["t_irr_d"])
    lam = math.log(2.0) / data.half_life("Lu-177", "s")
    t = t_irr * 86400.0
    per = rate / (lam - rate) * (math.exp(-rate * t) - math.exp(-lam * t))    # Lu-177 per Lu-176 at start
    act = per * lam * n_lu
    ebeta = float(data.nuclear()["nuclides"]["Lu-177"]["beta_minus"]["mean_keV"]) / 1000.0
    out["Lu"] = {"thin": thin, "sigma": sig, "sr": sr, "ss": ss, "R": rate, "n": n_lu, "sn": sn, "all": q_all,
                 "kept": k_lu, "q_photon": q_all * k_lu, "t_irr": t_irr, "act": act, "ebeta": ebeta,
                 "q_beta": act * ebeta * model.MEV_J, "per_100keV": rate * n_lu * 0.1 * model.MEV_J}
    out["Lu"]["q"] = out["Lu"]["q_photon"] + out["Lu"]["q_beta"]
    al = th["Al-27"]
    b28 = float(data.nuclear()["nuclides"]["Al-28"]["beta_minus"]["mean_keV"]) / 1000.0
    r_al = phi_th_trap() * up * float(al["sigma_g"]["value"]) * 1e-24
    out["Al"] = {"R": r_al, "q": r_al * NA / atomic_weight("Al") * b28 * model.MEV_J, "ebeta": b28}
    out["Te"]["epi_share"] = (float(te["I_g"]["value"]) / f) / (float(te["sigma_g"]["value"]) * float(te["g_g"]["value"])
                                                             + float(te["I_g"]["value"]) / f)
    out["Te"]["rate_f40_over_f"] = ((float(te["sigma_g"]["value"]) + float(te["I_g"]["value"]) / 40.0)
                                    / (float(te["sigma_g"]["value"]) + float(te["I_g"]["value"]) / f))
    out["Cu"] = own_heating("Cu", f, up)
    out["MoO3"] = own_heating("MoO3", f, up)
    return out


# products of capture and what each decay leaves: (product, light-particle MeV, photon MeV), from the
# ENDF/B-VIII.0 decay table of Ch 22 (Cu-64 from ENSDF, nuclides of the book)
OWN = {"Cu": {"el": "Cu", "per_formula": 1, "iso": {"Cu-63": "Cu-64", "Cu-65": "Cu-66"}},
       "MoO3": {"el": "Mo", "per_formula": 1, "iso": {"Mo-92": "Mo-93", "Mo-94": None, "Mo-95": None, "Mo-96": None,
                                                     "Mo-97": None, "Mo-98": "Mo-99", "Mo-100": "Mo-101"}}}
DAUGHTER = {"Mo-99": ("Tc-99m", 0.878864), "Mo-101": ("Tc-101", 1.0)}


def _decay_energy(name: str) -> tuple[float, float, float]:
    """(half-life s, light particles MeV, photons MeV) per decay."""
    if name == "Cu-64":
        n = data.nuclear()["nuclides"]["Cu-64"]
        lp = (float(n["beta_minus"]["intensity"]) * float(n["beta_minus"]["mean_keV"])
              + float(n["beta_plus"]["intensity"]) * float(n["beta_plus"]["mean_keV"])) / 1e5
        em = (float(n["annihilation_pct"]) * 511.0 + sum(g["E_keV"] * g["I_pct"] for g in n["gammas"])) / 1e5
        return float(n["half_life"]["value"]) * 3600.0, lp, em
    for ln in data.nuclear()["decay_heat_library"]["table"].splitlines():
        p = ln.split(",")
        if p[0] == name:
            return float(p[3]), float(p[4]) / 1e3, float(p[5]) / 1e3
    raise KeyError(name)


def own_heating(name: str, f: float, up: float) -> dict:
    """Heating of a capsule by its own neutron reactions at the trap centre,
    midplane: capture photons kept by the rod (mu_en rho 4R/3 at 1.25 MeV,
    as for TeO2), plus the beta, positron and electron energy of the products
    and of their daughters, all kept, after the operating history of
    ch23.history; the decay photons are kept like the capture photons."""
    th = data.nuclear()["neutron_xs"]["nuclides"]
    spec = OWN[name]
    tg = t23("targets")[name]
    el = spec["el"]
    m_form = atomic_weight(el) + (3 * atomic_weight("O") if name == "MoO3" else 0.0)
    rho = prop(name, "density") * float(tg["rel_density"])
    r = float(tg["radius_cm"])
    kept = min(1.0, muen(name, 1.25) * rho * 4 * r / 3)
    t_op = float(t23("history")["t_operate_d"]) * 86400.0
    phi = phi_th_trap() * up
    rows, sig_mac = [], 0.0
    for iso, prod in spec["iso"].items():
        x = th[iso]
        eff = float(x["sigma_g"]["value"]) * float(x["g_g"]["value"]) + float(x["I_g"]["value"]) / f
        n = NA / m_form * float(data.abundance(iso))
        sig_mac += n * rho * float(x["sigma_g"]["value"]) * 1e-24
        rows.append([iso, prod, eff, n])
    ss = self_shield(max(sig_mac * r, 1e-9))
    q_cap = q_dec_lp = q_dec_em = 0.0
    out_rows = []
    for iso, prod, eff, n in rows:
        cap = phi * eff * 1e-24 * n * ss                     # captures per gram per second
        qc = cap * s_n(iso) * model.MEV_J
        lp = em = 0.0
        if prod is not None:
            chain = [(prod, 1.0)] + ([DAUGHTER[prod]] if prod in DAUGHTER else [])
            for nuc, br in chain:
                t_half, e_lp, e_em = _decay_energy(nuc)
                sat = 1.0 - math.exp(-math.log(2.0) / t_half * t_op)
                lp += br * sat * e_lp
                em += br * sat * e_em
        q_cap += qc
        q_dec_lp += cap * lp * model.MEV_J
        q_dec_em += cap * em * model.MEV_J
        out_rows.append([iso, eff, cap, qc])
    q = q_cap * kept + q_dec_lp + q_dec_em * kept
    return {"rows": out_rows, "ss": ss, "kept": kept, "q_cap_all": q_cap, "q_cap_kept": q_cap * kept,
            "q_lp": q_dec_lp, "q_em_kept": q_dec_em * kept, "q": q}


def main() -> None:
    w = water_heating()
    e = fission_energy()
    rep = Report()
    rep.line("Energy balance: kinetic energy of the fission neutrons")
    rep.kv("neutron energy per fission", e["ENP"] + e["END"], ".4f", "MeV")
    rep.kv("share of deposited energy", w["share"], ".4f")
    rep.kv("water partial density", w["pw"], ".4f", "g/cm3")
    rep.kv("if all stays in the core water, mean", w["q_all"], ".3f", "W/g")
    rep.kv("  the same at the midplane", w["q_all_mid"], ".3f", "W/g")
    rep.kv("part that stays in the water of the cells (Monte Carlo)", w["part"], ".3f")
    rep.kv("q_n water between the plates, midplane", w["q_core_mid"], ".3f", "W/g")
    rep.kv("q_n water, trap centre, midplane (Monte Carlo)", w["trap"], ".3f", "W/g")
    rep.kv("  standard error", w["trap_se"], ".3f", "W/g")
    save(rep, "l_neutron_balance")
    fa = fission_average_loss()
    rep = Report()
    rep.line("Elastic kerma per gram over the fission spectrum (E > 0.1 MeV)")
    rep.kv("mean energy of that part", fa["mean_E"], ".4f", "MeV")
    for n in ("H-1", "O-16"):
        rep.kv(f"<sigma_s> {n}", fa[n + "_sigma"], ".3f", "b")
        rep.kv(f"<sigma_s (1-alpha)/2 E> {n}", fa[n], ".4f", "b MeV")
    rep.table(["material", "kerma MeV cm2/g", "ratio"], [[k, v[0], v[1]] for k, v in kerma_table().items()],
              ["", ".4e", ".4f"])
    rep.kv("Te, Mo, Lu, Cu: bound sigma_s", BOUND_SIGMA_B, ".1f", "b")
    save(rep, "l_neutron_kerma")
    d = local()
    rep = Report()
    rep.line("Energy of the reactions inside the bodies (trap centre, midplane)")
    rep.kv("trap mean -> centre, midplane", d["up"], ".3f")
    for n in ("Te", "Lu"):
        x = d[n]
        rep.line(f"{n}:")
        if n == "Lu":
            rep.kv("thin-sample rate per atom", x["thin"], ".3e", "1/s")
            rep.kv("Sigma_a R", x["sr"], ".2f")
            rep.kv("mean flux in the pellet / outside", x["ss"], ".3f")
        rep.kv("rate per atom", x["R"], ".3e", "1/s")
        rep.kv("atoms per gram", x["n"], ".3e")
        rep.kv("S_n", x["sn"], ".3f", "MeV")
        rep.kv("capture energy, all", x["all"], ".4g", "W/g")
        rep.kv("photon part kept (mu_en rho 4R/3)", x["kept"], ".4f")
    rep.kv("Te: kept", d["Te"]["q"], ".4f", "W/g")
    x = d["Lu"]
    rep.kv("Lu: kept from capture photons", x["q_photon"], ".2f", "W/g")
    rep.kv(f"Lu-177 decays per g after {x['t_irr']:.0f} d", x["act"], ".3e", "1/(g s)")
    rep.kv("Lu-177 mean beta energy", x["ebeta"], ".4f", "MeV")
    rep.kv("Lu: beta heating then", x["q_beta"], ".2f", "W/g")
    rep.kv("each 0.1 MeV of electrons per capture would add", x["per_100keV"], ".2f", "W/g")
    rep.kv("Al wall: Al-28 beta", d["Al"]["q"], ".3f", "W/g")
    rep.kv(f"Te-130: epithermal part of the rate at f = {d['f']:.0f}", d["Te"]["epi_share"], ".3f")
    rep.kv("Te-130: rate at f = 40 over rate at this f", d["Te"]["rate_f40_over_f"], ".4f")
    for n in ("Cu", "MoO3"):
        x = d[n]
        rep.line(f"{n}: own reactions (captures per g and s, heating if all kept)")
        rep.table(["isotope", "sigma_eff b", "captures 1/(g s)", "capture energy W/g"], x["rows"],
                  ["", ".3f", ".3e", ".4f"])
        rep.kv(f"{n}: mean flux in the rod / outside", x["ss"], ".3f")
        rep.kv(f"{n}: capture photons, all", x["q_cap_all"], ".3f", "W/g")
        rep.kv(f"{n}: photon part kept (mu_en rho 4R/3)", x["kept"], ".4f")
        rep.kv(f"{n}: capture photons kept", x["q_cap_kept"], ".3f", "W/g")
        rep.kv(f"{n}: beta, positron, electron of the products", x["q_lp"], ".3f", "W/g")
        rep.kv(f"{n}: decay photons kept", x["q_em_kept"], ".4f", "W/g")
        rep.kv(f"{n}: own reactions, total", x["q"], ".3f", "W/g")
    save(rep, "l_neutron_local")


if __name__ == "__main__":
    main()
