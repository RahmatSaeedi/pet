"""Lesson sec-ch23-b-capture: capture gammas. Separation energies from
AME2020 mass excesses; the neutron balance per fission with the in-core Al
and water captures from Chapter 9's cell absorption balance (named output
lesson_f.txt), U-238 capture as a teaching share (A-441) and the remainder
captured outside the core; the Al-28 decay gamma; the photon balance of the
core (source of the core) and of the whole reactor, checked against the
benchmark convention.

    python companion/ch23/l_capture.py
"""
import os
import re

from common import (COMP, Report, data, fission_energy, mass_excess, model, nu_bar, s_n,
                    save, t23, u235_xs, write_csv)


def ch9_cell() -> dict:
    """Thermal absorption rates Sigma_a w of the Ch 9 plate cell by region."""
    txt = open(os.path.join(COMP, "ch09", "expected", "lesson_f.txt"), encoding="utf-8").read()
    out = {}
    for key, pat in (("U", r"^U in meat\s+\S+\s+\S+\s+(\S+)"), ("Al_meat", r"^Al in meat\s+\S+\s+\S+\s+(\S+)"),
                     ("clad", r"^clad\s+\S+\s+\S+\s+(\S+)"), ("water", r"^water\s+\S+\s+\S+\s+(\S+)"),
                     ("extra", r"^extra\s+\S+\s+\S+\s+(\S+)")):
        out[key] = float(re.search(pat, txt, re.M).group(1))
    return out


def budget() -> dict:
    """Photon balance per fission (MeV): core source and whole reactor."""
    e = fission_energy()
    sg, sf = u235_xs()
    alpha = sg / sf
    nu = nu_bar()
    cell = ch9_cell()
    per_u = (1.0 + alpha) / cell["U"]            # absorptions per fission per unit U rate
    al = per_u * (cell["Al_meat"] + cell["clad"] + cell["extra"])
    h_core = per_u * cell["water"]
    u238 = float(t23("capture_shares")["U-238"])
    caps_core = {"U-235": alpha, "U-238": u238, "H-1": h_core, "Al-27": al}
    outside = nu - 1.0 - sum(caps_core.values())
    sn = {k: s_n(k) for k in caps_core}
    e_cap_core = model.capture_gamma_per_fission(caps_core, sn)
    e_cap_out = outside * sn["H-1"]
    al28 = data.nuclear()["nuclides"]["Al-28"]
    eg28 = float(al28["gammas"][0]["E_keV"]) / 1000.0
    eb28 = float(al28["beta_minus"]["mean_keV"]) / 1000.0
    ph_core = e["EGP"] + e["EGD"] + e_cap_core + al * eg28
    total = e["ER"] + e_cap_core + e_cap_out + al * (eg28 + eb28)
    return {"e": e, "alpha": alpha, "nu": nu, "caps": caps_core, "outside": outside,
            "sn": sn, "e_cap": e_cap_core, "e_cap_out": e_cap_out, "al28_g": al * eg28,
            "al28_b": al * eb28, "eg28": eg28, "eb28": eb28, "photons": ph_core,
            "photons_all": ph_core + e_cap_out, "total": total, "cell": cell, "per_u": per_u}


def main() -> None:
    b = budget()
    rep = Report()
    rep.line("Neutron separation energy S_n = Delta(A) + Delta(n) - Delta(A+1)")
    rows = []
    for k in b["caps"]:
        el, a = k.split("-")
        comp = f"{el}-{int(a) + 1}"
        rows.append([f"{k} -> {comp}", mass_excess(k), mass_excess(comp), b["sn"][k]])
    rep.table(["capture", "Delta(A) MeV", "Delta(A+1) MeV", "S_n MeV"], rows,
              ["", ".4f", ".4f", ".4f"])
    rep.kv("Delta(n)", data.mass_excess("n"), ".5f", "MeV")
    save(rep, "l_capture_sn")
    rep = Report()
    c = b["cell"]
    rep.line("In-core thermal captures from the Ch 9 cell balance (Sigma_a w)")
    rep.kv("U in meat", c["U"], ".6f", "1/cm")
    rep.kv("Al: meat Al + clad + extra", c["Al_meat"] + c["clad"] + c["extra"], ".6f", "1/cm")
    rep.kv("water", c["water"], ".6f", "1/cm")
    rep.kv("absorptions per fission in U, 1 + alpha", 1 + b["alpha"], ".4f")
    rep.line()
    rep.line("Neutron balance per fission")
    rep.kv("nu (U-235 thermal)", b["nu"], ".4f")
    rows = [["next fission", 1.0, 0.0, 0.0]]
    for k, cc in b["caps"].items():
        rows.append([f"capture in {k} (core)", cc, b["sn"][k], cc * b["sn"][k]])
    rows.append(["outside the core (H)", b["outside"], b["sn"]["H-1"], b["e_cap_out"]])
    rep.table(["fate", "per fission", "S_n MeV", "MeV/fission"], rows,
              ["", ".4f", ".4f", ".4f"])
    rep.kv("capture gammas born in the core", b["e_cap"], ".3f", "MeV")
    rep.kv("capture gammas outside the core", b["e_cap_out"], ".3f", "MeV")
    save(rep, "l_capture_balance")
    rep = Report()
    e = b["e"]
    rep.line("Photon balance per fission (source of the core)")
    rep.kv("prompt fission gammas EGP", e["EGP"], ".3f", "MeV")
    rep.kv("delayed fission gammas EGD", e["EGD"], ".3f", "MeV")
    rep.kv("capture gammas in the core", b["e_cap"], ".3f", "MeV")
    rep.kv("Al-28 decay gamma (1.779 MeV x Al)", b["al28_g"], ".3f", "MeV")
    rep.kv("photons born in the core", b["photons"], ".3f", "MeV")
    rep.kv("photons outside the core (H capture)", b["e_cap_out"], ".3f", "MeV")
    rep.kv("deposited energy per fission", b["total"], ".3f", "MeV")
    rep.kv("core photon share of deposited energy", b["photons"] / b["total"], ".4f")
    rep.kv("prompt (EGP + capture) share", (e["EGP"] + b["e_cap"]) / b["total"], ".4f")
    rep.kv("delayed (EGD + Al-28) share", (e["EGD"] + b["al28_g"]) / b["total"], ".4f")
    fpj = float(data.reg("hrr.fissions_per_joule"))
    e_bm = 1.0 / (fpj * model.MEV_J)
    rep.kv("benchmark energy per fission", e_bm, ".2f", "MeV")
    rep.kv("deposited - benchmark", b["total"] - e_bm, ".2f", "MeV")
    rep.kv("Al-28 beta (mean) per fission", b["al28_b"], ".3f", "MeV")
    save(rep, "l_capture_budget")
    write_csv("budget", ["part", "mev"],
              [["EGP", e["EGP"]], ["EGD", e["EGD"]], ["capture", b["e_cap"]], ["Al28", b["al28_g"]]])


if __name__ == "__main__":
    main()
