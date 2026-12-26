"""Lesson sec-ch14-d-worth: how much reactivity the xenon of the core takes.

The one-group number of lesson sec-ch14-d-xenon is the SHARE of the produced
neutrons that xenon absorbs. Chapter 10's two-group model of the core gives the
REACTIVITY of the same absorption: solve the core with and without the extra
thermal absorption and subtract the two reactivities. Their ratio is the
factor W. The chapter uses W = 1.5 for the benchmark core.

Where W comes from: one thermal neutron absorbed in the fuel cell makes
nuSf2/Sa2 new neutrons, one new fission neutron makes k of them. The ratio
nuSf2/(k Sa2) is printed beside W; the core solution is a few per cent lower,
because some thermal neutrons diffuse out of the fuel.

Also the weekend of the opening page. Writes expected/l_coreworth.txt.
"""
from __future__ import annotations

import math

import common as c
import lib_de
from common import data, model
from homayoun.chapters import load
from homayoun.report import Report

PCM, H = lib_de.PCM, model.HOUR
W_CORE = 1.5          # rounded from the table below; every "in the core" number


# [start: solve]
def core_case(row: str, share: float) -> dict:
    """Worth of a fuel absorber that takes `share` of the produced neutrons."""
    c10, m10 = load(10, "common"), load(10, "model")
    fuel, rt = c10.fuel(row), c10.trap_radius_one_position()
    sol, base = c10.hrr_solve(rt, fuel_mat=fuel)
    core = sol.region == 1
    unit = float((sol.phi2 * sol.vol)[core].sum() / sol.total_source())
    dsa = -share / unit              # removed: burned rows already hold xenon
    _, less = c10.hrr_solve(rt, fuel_mat=m10.with_extra_absorption(fuel, dsa))
    worth = 1 / base["k"] - 1 / less["k"]
    return dict(k=base["k"], dsa=-dsa, worth=worth, ratio=worth / share,
                eta2=fuel.nSf2 / fuel.Sa2, importance=fuel.nSf2 / fuel.Sa2 / base["k"])
# [end: solve]


def state(phase: str = "bol") -> dict:
    """Equilibrium and peak numbers: share, and worth in the core."""
    inp = lib_de.xe_inputs(phase)
    phi = inp["phi"]
    i0, x0 = inp["xe"].equilibrium(lib_de.core_fission_density(), phi)
    tp = model.xe_peak_time(i0, x0, inp["lamI"], inp["lamX"])
    ratio = float(model.xe_after_shutdown(i0, x0, inp["lamI"], inp["lamX"], tp)) / x0
    share = -model.worth_equilibrium(inp["g"], inp["nu"], phi, inp["phiX"])
    return dict(inp=inp, i0=i0, x0=x0, tp=tp, ratio=ratio, share=share,
                worth=W_CORE * share)


def xe_ratio(s: dict, hours: float) -> float:
    return float(model.xe_after_shutdown(s["i0"], s["x0"], s["inp"]["lamI"],
                                         s["inp"]["lamX"], hours * H)) / s["x0"]


def window(s: dict, excess: float, dt: float = 0.002) -> tuple[float, float]:
    """First and last hour with W*share*(X/X0 - 1) above the excess (or 0, 0)."""
    inside = [i * dt for i in range(int(72 / dt))
              if s["worth"] * (xe_ratio(s, i * dt) - 1.0) > excess]
    return (inside[0], inside[-1]) if inside else (0.0, 0.0)


def weekend() -> dict:
    """Rods-out reactivity at the three moments of the opening page (pcm)."""
    w = c.reg14("weekend_case")
    s, sm = state("eol"), lib_de.sm_inputs("eol")
    bol, eol = (1e5 * model.rho(c.anl_keff(x)) for x in ("bol", "eol"))
    slope = (bol - eol) / 40.1418
    excess = eol + w["days_before_eoc"] * slope
    sm_eq = W_CORE * sm["gP"] / sm["nu"] * PCM
    sm_inf = sm_eq * sm["sS"] * sm["phi"] / sm["lamP"]
    out = {"excess": excess, "s": s, "sm_inf": sm_inf, "rows": []}
    for name, t in (("Friday 18:00", 0.0), ("Saturday 8:00", w["saturday_h"]),
                    ("Monday 8:00", w["monday_h"])):
        x = xe_ratio(s, t)
        dx = -s["worth"] * PCM * (x - 1.0)
        ds = -sm_inf * (1.0 - math.exp(-sm["lamP"] * t * H))
        rho = excess + dx + ds
        out["rows"].append([name, t, x, dx, ds, rho, 1 / (1 - rho / PCM)])
    return out


def published(r: Report) -> None:
    """Printed calculations of this same core, and ANL's xenon atoms."""
    p = c.reg14("xe_worth_same_core")
    r.line("Equilibrium xenon worth printed for the same core or cell (pcm)")
    r.table(["source", "k without", "k with", "worth"],
            [[n, *p[k], (1 / p[k][1] - 1 / p[k][0]) * PCM] for n, k in
             (("CEA, start of cycle", "cea_k_bol"), ("CEA, end of cycle", "cea_k_eol"),
              ("OSGAE, fresh cell", "osgae_kinf"),
              ("EIR, xenon at the maximum flux", "eir_k_max_flux"))],
            ["", ".5f", ".5f", ".0f"])
    r.line()
    d, bal = c.reg14("xe_density_published"), c.anl_balance_eol()
    w = (8.0, 6 + 4 * c.control_fraction(), 7.0)       # 10, 30, 50 % at the end
    meat = data.reg("hrr.plates_standard") * 0.051 * 6.3 * 60.0 * c.equivalent_elements()
    atoms = sum(a * b for a, b in zip(w, d["atoms_per_b_cm"])) / sum(w) * 1e24 * meat
    rate = bal["abs"]["Xe-135"] / sum(bal["fis"].values()) * c.power_w() * c.fiss_per_joule()
    s = state("eol")
    mine = s["x0"] * lib_de.core_volume_cm3()
    r.line("ANL's printed xenon atoms, end of cycle, against this chapter")
    r.kv("atoms in the core, ANL", atoms, ".3e")
    r.kv("atoms in the core, here", mine, ".3e")
    r.kv("  ratio", atoms / mine, ".3f")
    r.kv("absorptions per atom, ANL", rate / atoms, ".2e", "1/s")
    r.kv("absorptions per atom, here", s["inp"]["sx"] * s["inp"]["phi"], ".2e", "1/s")


def main() -> None:
    r = Report()
    share = state("bol")["share"]
    r.line("Worth in the core against share of the neutrons (Ch 10's model)")
    r.kv("xenon share at equilibrium, BOL", share * PCM, ".0f", "pcm")
    rows = []
    for row in ("bu0", "bu5", "bu10", "bu29", "bu48"):
        e = core_case(row, share)
        rows.append([row, e["eta2"], e["k"], e["importance"], e["worth"] * PCM,
                     e["ratio"]])
    r.table(["fuel", "nuSf2/Sa2", "k core", "nuSf2/(k Sa2)", "worth pcm", "ratio W"],
            rows, ["", ".3f", ".4f", ".2f", ".0f", ".3f"])
    r.kv("W used in the chapter", W_CORE, ".1f")
    r.line()
    published(r)
    r.line()
    r.line("Xenon in the core: worth = W x share")
    rows = []
    for st in ("bol", "eol"):
        s = state(st)
        rows.append([st.upper(), s["share"] * PCM, s["worth"] * PCM, s["tp"] / H,
                     s["ratio"], s["worth"] * s["ratio"] * PCM,
                     s["worth"] * (s["ratio"] - 1) * PCM])
    r.table(["state", "share", "worth eq", "t_peak h", "Xmax/X0", "worth peak",
             "extra"], rows, ["", ".0f", ".0f", ".2f", ".3f", ".0f", ".0f"])
    r.line("share, worth and extra in pcm")
    r.line()
    r.line("Hours after the stop in which the extra xenon exceeds the excess")
    rows = []
    for st in ("bol", "eol"):
        s = state(st)
        for ex in c.reg14("restart_cases")["rho_ex_pcm"]:
            a, b = window(s, ex / PCM)
            rows.append([st.upper(), ex, a, b, b - a])
    r.table(["state", "excess pcm", "from h", "to h", "span h"], rows,
            ["", ".0f", ".2f", ".2f", ".2f"])
    r.line()
    r.line("End of the dead time at the end of the cycle, by the k of each centre")
    rows = []
    for lab, k in zip(data.reg("bench16.labs"), data.reg("bench16.keff_leu_eol")):
        rows.append([lab, k, 1e5 * model.rho(k), window(state("eol"), model.rho(k))[1]])
    r.table(["centre", "k EOL", "excess pcm", "to h"], rows, ["", ".4f", ".0f", ".1f"])
    r.line("one-point model; 0.0 = the added xenon never exceeds the excess")
    r.line()
    w = weekend()
    r.line("The weekend of the opening page (EOL flux, rods out, no cooling)")
    r.kv("excess at the stop", w["excess"], ".0f", "pcm")
    r.kv("extra samarium after long time", w["sm_inf"], ".0f", "pcm")
    r.table(["moment", "t h", "X/X0", "d rho Xe", "d rho Sm", "rho", "k"],
            w["rows"], ["", ".0f", ".3f", ".0f", ".0f", ".0f", ".4f"])
    a, b = window(w["s"], w["excess"] / PCM)
    r.kv("xenon alone blocks from, to", f"{a:.2f}, {b:.2f}", "", "h")
    r.kv("one week: U-235 used, share", f"{7 * 11.6394:.1f} g, "
         f"{100 * 7 * 11.6394 / c.m235_core():.2f} %")
    r.save("companion/ch14/expected/l_coreworth.txt")


if __name__ == "__main__":
    main()
