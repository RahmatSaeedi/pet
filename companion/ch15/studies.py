"""Chapter 15: evaluation of a candidate core with the 2D teaching model
(used by the lessons of groups g, h, i and by WE 15-3, 15-5, 15-7, 15-8).

Every quantity is a teaching result. Reactivities are bias-corrected with
the benchmark (eq-ch15-bias): the model's BOL reactivity minus ANL's is
subtracted from every model reactivity of the same kind.
"""
from __future__ import annotations

import itertools

from common import R, model, cores, read_kv, read_row, ch14


def bias() -> float:
    """rho_model(BOL benchmark map) - rho_ANL(BOL): 0.0342 with the
    12-per-pitch mesh."""
    k_model = cores.solve(cores.benchmark_map())["k"]
    return model.rho(k_model) - model.rho(R("hrr_anl.keff_leu_bol"))


def rate_factor() -> float:
    """ANL burnup reactivity rate / model rate for the benchmark map: the
    slope correction that goes with the level correction bias()."""
    cm = cores.benchmark_map()
    step = R("hrr_cycle14.burnup_step_pct")
    k0 = cores.solve(cm)["k"]
    k1 = cores.solve(cm, frozenset(), 0.0, None, False, step)["k"]
    anl = model.drho(R("hrr_anl.keff_leu_bol"), R("hrr_anl.keff_leu_eol"))
    return anl / model.drho(k0, k1)


def reserve() -> float:
    """Reactivity the hot, loaded core must keep beyond the cold state with
    xenon: temperature defect 20 -> 38 C, power defect and the trap
    experiments (row 2, 3 and 5 of the budget of lesson b-budget)."""
    from lessons_b import consumers
    c = consumers()
    return -(c["temp"] + c["pdef"] + c["te"] + c["lu"] + c["cap"])


def g_per_mwd() -> float:
    """U-235 destroyed per MWd, Chapter 14's EOL neutron balance (by name)."""
    return ch14()["g_mwd"]


def fresh_u235(cmap) -> float:
    g0 = R("hrr.u235_per_standard")
    n = 0.0
    for row in cores.split(cmap):
        for t in row:
            if t.startswith("C"):
                n += cores.PLATES_CFE / cores.PLATES_SFE
            elif t not in "WGT":
                n += cores.c11.token_width(t)
    return g0 * n


def evaluate(cmap, step: float = 5.0, trap_load: float = 0.0) -> dict:
    """k, corrected excess, rod worth, worst-rod-out reactivity, fluxes per
    MW, peaking, burnup reactivity rate and cycle days of a core map."""
    cmap = tuple(cmap)
    s = cores.solve(cmap, frozenset(), trap_load)
    ctrl = cores.control_positions(cmap)
    w4 = cores.worth(cmap, ctrl, trap_load)
    w3 = max(cores.worth(cmap, [x for x in ctrl if x != rc], trap_load) for rc in ctrl)
    et = cores.element_table(s)
    rc_max, e_max = max(et.items(), key=lambda kv: kv[1]["rl"])
    r_max = max(e["radial"] for e in et.values())
    b = bias()
    rho_c = model.rho(s["k"]) - b
    k_step = cores.solve(cmap, frozenset(), trap_load, None, False, step)["k"]
    d_step = model.drho(s["k"], k_step)                      # < 0
    days_step = step / 100 * fresh_u235(cmap) / (g_per_mwd() * R("hrr.power"))
    rate = -d_step / days_step * rate_factor()
    res = reserve()
    p = R("hrr.power")
    return dict(npos=elements(cmap), k=s["k"], rho_c=rho_c,
                w4=w4, w3=w3, sd_out=rho_c + w3 + ch14()["xe_core"],
                trap=cores.trap_flux(s) / p, core=cores.core_thermal_flux(s) / p,
                rl=e_max["rl"], rl_at=rc_max, rmax=r_max, d_step=d_step,
                days_step=days_step, rate=rate, reserve=res,
                days=(rho_c - res) / rate, u235=cores.u235_grams(cmap),
                u235_fresh=fresh_u235(cmap), sol=s, table=et)


def elements(cmap) -> int:
    """Number of fuel elements (the two halves beside the trap are one)."""
    return int(round(sum(cores.c11.token_width(t) for row in cores.split(cmap)
                         for t in row if t not in "WGT")))


def remap(cmap, f) -> tuple:
    return tuple(" ".join(f(t) for t in row.split()) for row in cmap)


def substitute(cmap, rc, tok) -> tuple:
    rows = [row.split() for row in cmap]
    rows[rc[0]][rc[1]] = tok
    return tuple(" ".join(r) for r in rows)


def patterns() -> dict:
    """The three teaching loading patterns of A-284."""
    bench = cores.benchmark_map()
    rev = remap(bench, lambda t: {"5": "45", "45": "5", "45h": "5h"}.get(t, t))
    scatter = ("W G G G G W", "W 25 5 45 25 W", "45 C 5 25 C 5",
               "5 45 25h T 25h 45 5", "5 C 25 5 C 45", "W 25 45 5 45 W",
               "W G G G G W")
    return {"benchmark": bench, "reversed": rev, "scatter": scatter}


def mean_burnup(cmap) -> float:
    cfe_bu = R("ch11.cfe_burnup_pct")
    tot = wid = 0.0
    for row in cores.split(cmap):
        for t in row:
            if t in "WGT":
                continue
            w = cores.c11.token_width(t)
            if t.startswith("C"):
                b = cfe_bu if t == "C" else float(t[1:])
            else:
                b = cores.c11.token_burnup(t)
            tot, wid = tot + w * b, wid + w
    return tot / wid


def pairs(items):
    return list(itertools.combinations(items, 2))
