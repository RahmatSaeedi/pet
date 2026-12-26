"""Chapter 38 shared inputs: the teaching PSA model, built once.

Register group `psa` (data/register.d/ch38.yml, tag c, A-740 ... A-749) holds
every teaching input; `reliability.common_cause_beta` (Chapter 5, A-083) is the
beta factor and `ram.*` / `reliability.daily_availability.*` are Chapter 5's
supplier and cyclotron numbers, read by name. Nothing is typed here that the
register holds.

Two trees:
  small_tree()  six basic events, the hand-worked tree of lessons f and WE 38-1
  sd_tree(), dhr_tree()  the shutdown and decay-heat-removal functions of the
                         chapter's event tree (lessons g, i, j and WE 38-2...)
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
import model as m  # noqa: E402  (companion/ch38/model.py)

ROOT = os.path.dirname(COMP)
m5 = load(5, "model")


def out(name: str) -> str:
    return f"companion/ch38/expected/{name}.txt"


NL = chr(10)


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json. The
    validation table of lesson w-valid reads this file, never the rounded
    print-out in expected/*.txt (a table that divides two printed, rounded
    numbers can disagree with the program in the third digit)."""
    import json
    path = os.path.join(HERE, "expected", "valid.json")
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: float(v) for k, v in values.items()})
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(NL)


C = data.reg("psa.components")
TST = data.reg("psa.testing")
IE = data.reg("psa.initiating_events")
HRA = data.reg("psa.recovery_and_hra")
UNC = data.reg("psa.uncertainty")
BAYES = data.reg("psa.bayes")
BATH = data.reg("psa.bathtub")
SMALL = data.reg("psa.small_tree")
BETA = float(data.reg("reliability.common_cause_beta"))
GAMMA_MGL = float(data.reg("psa.ccf_mgl_gamma"))
HOURS_PER_YEAR = 8766.0   # 365.25 d x 24 h; a unit conversion, not data


def mission(lam_per_h: float, t_h: float) -> float:
    """Failure probability over a mission time with constant hazard."""
    return 1.0 - math.exp(-lam_per_h * t_h)


# ---------------------------------------------------------------- small tree
SMALL_TREE = {
    "TOP": ("OR", ["ELEC", "CCF", "BOTH"]),
    "BOTH": ("AND", ["TRA", "TRB"]),
    "TRA": ("OR", ["PA", "VA"]),
    "TRB": ("OR", ["PB", "VB"]),
}


def small_p(beta: float = BETA) -> dict:
    qp, qv = SMALL["pump_q"], SMALL["valve_q"]
    return {"PA": (1 - beta) * qp, "PB": (1 - beta) * qp, "CCF": beta * qp,
            "VA": qv, "VB": qv, "ELEC": SMALL["elec_q"]}


# ---------------------------------------------------------------- SD and DHR
SD_TREE = {
    "SD_FAIL": ("OR", ["RODS", "TRIP"]),
    "RODS": ("OR", ["ROD2OF4", "CCF_ROD"]),
    "ROD2OF4": ("VOT:2", ["R1", "R2", "R3", "R4"]),
    "TRIP": ("OR", ["TRIPBOTH", "CCF_S", "CCF_L"]),
    "TRIPBOTH": ("AND", ["TA", "TB"]),
    "TA": ("OR", ["SA", "LA"]),
    "TB": ("OR", ["SB", "LB"]),
}
DHR_TREE = {
    "DHR_FAIL": ("OR", ["CORE_FAIL", "SINK_FAIL"]),
    "CORE_FAIL": ("AND", ["FORCED", "NATC"]),
    "FORCED": ("OR", ["NOPOWER", "BUS", "PUMPS"]),
    "NOPOWER": ("AND", ["LOOPSTATE", "NOREC", "EDG"]),
    "EDG": ("OR", ["EDG_FTS", "EDG_FTR"]),
    "PUMPS": ("OR", ["PUMPPAIR", "CCF_PS", "CCF_PR"]),
    "PUMPPAIR": ("AND", ["PA", "PB"]),
    "PA": ("OR", ["PAS", "PAR"]),
    "PB": ("OR", ["PBS", "PBR"]),
    "NATC": ("AND", ["FLAP", "OPER"]),
    "SINK_FAIL": ("AND", ["SEC_FAIL", "MAKEUP"]),
    "SEC_FAIL": ("OR", ["BUS", "SECPAIR", "CCF_SP"]),
    "SECPAIR": ("AND", ["SPA", "SPB"]),
}
NAMES = {
    "R1": "میله ۱ وارد نمی‌شود", "R2": "میله ۲ وارد نمی‌شود",
    "R3": "میله ۳ وارد نمی‌شود", "R4": "میله ۴ وارد نمی‌شود",
    "CCF_ROD": "علت مشترک میله‌ها", "SA": "حسگر ردیف الف", "SB": "حسگر ردیف ب",
    "LA": "منطق ردیف الف", "LB": "منطق ردیف ب", "CCF_S": "علت مشترک حسگرها",
    "CCF_L": "علت مشترک منطق‌ها",
    "LOOPSTATE": "برق بیرونی قطع است (رویداد خانه‌ای)", "NOREC": "برق بیرونی برنمی‌گردد",
    "EDG_FTS": "دیزل اضطراری روشن نمی‌شود", "EDG_FTR": "دیزل اضطراری از کار می‌افتد",
    "BUS": "تابلو برق از کار می‌افتد", "PAS": "پمپ الف روشن نمی‌شود",
    "PAR": "پمپ الف از کار می‌افتد", "PBS": "پمپ ب روشن نمی‌شود",
    "PBR": "پمپ ب از کار می‌افتد", "CCF_PS": "علت مشترک روشن‌نشدن پمپ‌ها",
    "CCF_PR": "علت مشترک از کارافتادن پمپ‌ها", "FLAP": "دریچه گردش طبیعی باز نمی‌شود",
    "OPER": "اپراتور مسیر دستی را باز نمی‌کند", "SPA": "پمپ مدار دوم الف",
    "SPB": "پمپ مدار دوم ب", "CCF_SP": "علت مشترک پمپ‌های مدار دوم",
    "MAKEUP": "اپراتور آب‌رسانی استخر را انجام نمی‌دهد",
}


def sd_p(beta: float = BETA) -> dict:
    qs = m.q_mean_periodic(C["sensor_per_h"], TST["test_interval_h"])
    ql = m.q_mean_periodic(C["logic_per_h"], TST["test_interval_h"])
    qr = C["rod_fti"]
    p = {f"R{i}": (1 - beta) * qr for i in range(1, 5)}
    p.update({"CCF_ROD": beta * qr, "SA": (1 - beta) * qs, "SB": (1 - beta) * qs,
              "LA": (1 - beta) * ql, "LB": (1 - beta) * ql,
              "CCF_S": beta * qs, "CCF_L": beta * ql})
    return p


def hep_values() -> tuple[float, float]:
    """(operator fails to open the manual path, operator fails to start pool
    make-up) with their available times 90 min and 720 min."""
    h1, _ = m.hep_time(HRA["hra_window_min"], HRA["hra_median_min"],
                       HRA["hra_sigma"], HRA["hra_exec"])
    h2, _ = m.hep_time(720.0, 60.0, HRA["hra_sigma"], HRA["hra_exec"])
    return h1, h2


def dhr_p(beta: float = BETA) -> dict:
    t = TST["mission_h"]
    qs, qr = C["pump_fts"], mission(C["pump_ftr_per_h"], t)
    h1, h2 = hep_values()
    qsec = qs + qr
    return {
        "NOREC": math.exp(-HRA["offsite_window_h"] / HRA["offsite_tau_h"]),
        "EDG_FTS": C["edg_fts"], "EDG_FTR": mission(C["edg_ftr_per_h"], t),
        "BUS": mission(C["bus_per_h"], t),
        "PAS": (1 - beta) * qs, "PBS": (1 - beta) * qs,
        "PAR": (1 - beta) * qr, "PBR": (1 - beta) * qr,
        "CCF_PS": beta * qs, "CCF_PR": beta * qr,
        "FLAP": C["flap_fto"], "OPER": h1,
        "SPA": (1 - beta) * qsec, "SPB": (1 - beta) * qsec,
        "CCF_SP": beta * qsec, "MAKEUP": h2,
    }


HOUSE_LOOP = {"LOOPSTATE": True}
HOUSE_NOLOOP = {"LOOPSTATE": False}


def cutsets(tree, top, house=None):
    return m.mocus(tree, top, house)


def fmt_set(cs, names=None) -> str:
    return " . ".join(sorted(cs))


def state_p(p: dict, house: dict | None) -> dict:
    """Probabilities with house events set (1 or 0) for quantifiers that
    enumerate every event."""
    q = dict(p)
    q["LOOPSTATE"] = 1.0
    if house:
        for k, v in house.items():
            q[k] = 1.0 if v else 0.0
    return q


# ---------------------------------------------------------------- event tree
def end_states():
    """Frequencies (per year) of the three end-state classes for the three
    initiating events: OK, LH (shutdown but heat removal lost), UT
    (shutdown fails)."""
    psd = m.exact_mcs(m.mocus(SD_TREE, "SD_FAIL"), sd_p())
    p = dhr_p()
    mcs_loop = m.mocus(DHR_TREE, "DHR_FAIL", HOUSE_LOOP)
    mcs_no = m.mocus(DHR_TREE, "DHR_FAIL", HOUSE_NOLOOP)
    pd = {"LOOP": m.exact_mcs(mcs_loop, p), "LOF": m.exact_mcs(mcs_no, p),
          "RIA": m.exact_mcs(mcs_no, p)}
    f_ie = {"LOOP": IE["loop_per_a"], "LOF": IE["lof_per_a"],
            "RIA": IE["ria_per_a"]}
    rows = {}
    for ie in f_ie:
        f = f_ie[ie]
        rows[ie] = {"f_ie": f, "p_sd": psd, "p_dhr": pd[ie],
                    "ok": f * (1 - psd) * (1 - pd[ie]),
                    "lh": f * (1 - psd) * pd[ie], "ut": f * psd}
    return rows, psd, pd


FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")


def sci(x: float, d: int = 2) -> str:
    """Math-mode scientific notation for generated Persian tables."""
    if x == 0:
        return "$0$"
    if x == math.inf:
        return r"$\infty$"
    e = int(math.floor(math.log10(abs(x))))
    a = x / 10 ** e
    if round(a, d) >= 10:
        a, e = a / 10, e + 1
    return f"${a:.{d}f}\\times10^{{{e}}}$"


def num(x: float, spec: str = ".4g") -> str:
    return f"${format(x, spec)}$"


def rng(offset: int = 0):
    return np.random.default_rng(int(UNC["mc_seed"]) + offset)
