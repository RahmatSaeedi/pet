r"""DS-IX: one outage night on the campus; for every store the time store / flow.

Inputs come by key from the hand-over files, by name from the registers, or from the owner's
own functions; no printed row is read. Nothing here is a design value.
"""
from __future__ import annotations

import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
for p_ in (COMP, HERE):
    if p_ not in sys.path:
        sys.path.insert(0, p_)

from homayoun import data  # noqa: E402
from homayoun import report as _report  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import ROOT  # noqa: E402

R = data.reg
NL = chr(10)
FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
SUP, CONS, REF = R("aux56.supply"), R("aux56.consumers"), R("aux56.ref_conditions")
P0 = REF["p_ref_Pa"]
OUT_H = R("ds9.outage")["length_h"]
NIGHT = load(52, "night")
EV = NIGHT.EV
EV_PF = next(x["pf"] for x in R("elec.loads") if x["id"] == "utility_plant")
STEP = {g: t for t, g in EV["steps"]}
RUN_UP = EV["t_runup_s"]


class Report(_report.Report):
    """The book's report, with long text wrapped instead of refused."""

    def line(self, text=""):
        t = str(text)
        for x in textwrap.wrap(t, _report.WIDTH, subsequent_indent="      ", drop_whitespace=True) if len(t) > _report.WIDTH else [t]:
            super().line(x)


def val(chapter: int, key: str) -> float:
    path = os.path.join(COMP, f"ch{chapter:02d}", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        return float(json.load(fh)[key]["value"])


SFC = load(52, "common").DSL["sfc_L_per_kWh"]
FUEL_H = R("ds9.night_rules")["evening_fuel_h"]
# The night of the studio has ONE load list: Chapter 52's evening. The full list, with the pool's pumps
# (if built) and its own larger diesel, is the other case and never adds to the first.
EVENING_KW = NIGHT.totals()[0]
FULL_KW = val(52, "load.classes_1_to_3.demand_kW")


# ---- the compressed-air store ----------------------------------------------------
AIR = dict(V=SUP["receiver_m3"] + SUP["pipe_m3"], p1=SUP["p_gauge_bar"], p2=SUP["p_min_actuator_gauge_bar"],
           use=val(56, "air.use_free_L_min"), share=SUP["essential_share"],
           leak=val(56, "air.capacity_free_L_min") * SUP["leak_share"])


def air_store_L(z=AIR) -> float:
    """Free air (L) that leaves while the gauge pressure goes from p1 to p2."""
    return max(z["p1"] - z["p2"], 0.0) * 1e5 / P0 * z["V"] * 1000


def air_flow(z=AIR) -> float:
    return z["use"] * z["share"] + z["leak"]


def air_h(z=AIR) -> float:
    return air_store_L(z) / air_flow(z) / 60


_T = R("aux56.gauge_test")
LEAK_BOUND = round(_T["division_bar"] * 1e5 / P0 * AIR["V"] * 1000 / _T["minutes"])   # Chapter 56 prints 14 L/min
CAP = val(56, "air.capacity_free_L_min")


def puzzle_leak() -> float:
    """Hole and timed drain of Chapter 56's puzzle, free L/min at 7 bar(g)."""
    z = load(56, "l_a_puzzle")
    return z.ring(z.BASE)["q"]


def loop_gauge(leak, t_min, p2=None, V=None, p1=None) -> float:
    """Gauge pressure (bar) t_min after the dampers closed, when only the leak draws: Chapter 56's hole law
    (flow proportional to absolute pressure; `leak` is its value at p1), never below the outside air."""
    a = AIR
    p2, V, p1 = a["p2"] if p2 is None else p2, V or a["V"], p1 or a["p1"]
    pa = P0 / 1e5
    return max((p2 + pa) * math.exp(-t_min * leak * pa / (V * 1000 * (p1 + pa))) - pa, 0.0)


def refill_min(z=AIR, out_h=OUT_H, cap=CAP) -> float:
    """Minutes after the grid returns until the loop is back at the closing pressure p2. After closing only the
    leak draws; while the compressor fills, all flows of air_flow() go on at their constant values."""
    left = 60 * (out_h - air_h(z))
    if left <= 0:
        return 0.0
    p = loop_gauge(z["leak"], left, min(z["p1"], z["p2"]), z["V"], z["p1"])
    net = cap - air_flow(z)
    return (z["p2"] - p) * 1e5 / P0 * z["V"] * 1000 / net if net > 0 else math.inf


def air_adiabatic_min(z=AIR) -> float:
    """The other extreme of the receiver: no heat from the wall, exponent 1.4; same constant flow."""
    pa = P0 / 1e5
    return z["V"] * 1000 * (z["p1"] + pa) / pa * (1 - ((z["p2"] + pa) / (z["p1"] + pa)) ** (1 / 1.4)) / air_flow(z)


def air_proportional_min(z=AIR) -> float:
    """All flows fall with the absolute pressure."""
    pa = P0 / 1e5
    return z["V"] * 1000 * (z["p1"] + pa) / (pa * air_flow(z)) * math.log((z["p1"] + pa) / (z["p2"] + pa))


def air_floor_kW() -> float:
    """Isothermal work rate for the capacity of Chapter 56 at the working pressure."""
    q = val(56, "air.capacity_free_L_min") / 60000
    return P0 * q * math.log((SUP["p_gauge_bar"] * 1e5 + P0) / P0) / 1e3


# ---- the tower's water ------------------------------------------------------------
_E: dict = {}


def decay_MWh(t_h: float, cycles: int = 1) -> float:
    """Decay energy of the pool's core (if built) from shutdown, Chapter 48's function (MWh);
    computed once on a grid of 0.05 decades, straight lines between."""
    if cycles not in _E:
        c48 = load(48, "common")
        ts = [10 ** (-2 + 0.05 * k) for k in range(116)]
        _E[cycles] = ([0.0] + ts, [0.0] + [c48.decay_energy(t * 3600, cycles) / 3.6e9 for t in ts])
    ts, e = _E[cycles]
    k = next((i for i in range(1, len(ts)) if ts[i] >= t_h), len(ts) - 1)
    return e[k - 1] + (e[k] - e[k - 1]) * (t_h - ts[k - 1]) / (ts[k] - ts[k - 1])


def pump_heat_MW() -> float:
    """Upper estimate of what the secondary pumps give to the water: motor input times motor efficiency,
    minus the shaft power of the tower fan. No chapter gives the pump power."""
    c = load(52, "common")
    p = next(x["P_kW"] * x["df"] for x in R("elec.loads") if x["id"] == "secondary")
    return (p * c.MOT["eta_motor"] - val(49, "tower.fan_power_design") / 1000) / 1000


def blow_kg_h() -> float:
    return val(49, "water.blowdown_at_reference_cycles") * 3600


def tower_loss_kg(t_h: float, heat_MW=None, cycles: int = 1, blow: bool = False, extra_MW: float = 0.0) -> tuple:
    """Evaporation and drift in t_h hours, pumps at full flow; with blow the open blowdown is a third term.
    heat_MW None: decay heat."""
    e = heat_MW * t_h if heat_MW is not None else decay_MWh(t_h, cycles)
    w = (val(49, "water.evaporation_per_heat_rejected") * (e + extra_MW * t_h), val(49, "water.drift_with_eliminator") * 3600 * t_h)
    return w + ((blow_kg_h() * t_h,) if blow else ())


def tower_h(heat_MW=None, cycles: int = 1, volume: float = 1.0, loss: float = 1.0, share: float = 0.10, blow: bool = False, extra_MW: float = 0.0) -> float:
    """Hours until `share` of the circuit water is gone (one m3 taken as a tonne)."""
    kg = share * volume * R("ch49.water_cycle")["system_volume_m3"] * 1000
    lo, hi = 0.0, 3000.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if loss * sum(tower_loss_kg(mid, heat_MW, cycles, blow, extra_MW)) < kg else (lo, mid)
    return 0.5 * (lo + hi)


# ---- fragments ----------------------------------------------------------------
def M(x, spec: str = "") -> str:
    return "$" + (format(x, spec) if spec else str(x)) + "$"


def table(head, rows, caption, label, source, align, widths=None) -> str:
    out = [f"<!-- GENERATED by {source}; do not edit. -->", "", "| " + " | ".join(head) + " |",
           "|" + "|".join(align) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    attr = "{#" + label + (' tbl-colwidths="[' + ",".join(map(str, widths)) + ']"' if widths else "") + "}"
    return NL.join(out + ["", f": {caption} {attr}", ""])


def write_fragment(name: str, text: str) -> None:
    with open(os.path.join(ROOT, "chapters", "56", name), "w", encoding="utf-8", newline=NL) as fh:
        fh.write(text)


def save(name: str, rep) -> None:
    rep.save(f"companion/ch56/expected/{name}.txt")
