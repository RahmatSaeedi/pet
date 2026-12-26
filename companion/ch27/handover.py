"""Chapter 27 hand-over to the design studio and later chapters (read by name).

Names are dotted: group.what.detail.  Each entry carries
{value, unit, note, tag, source, retrieved} (D-929; the tag is AUTHORED per key,
read off what the value is, never inferred from the source or the file; D-936
adds tag m, computed by this book).
  a  evaluated data, read from (or a ratio inside) one evaluated compilation
  b  published benchmark / reference value, read as printed
  c  illustrative teaching assumption of the book
  m  computed by this book's own arithmetic; the note names each input's tag,
     and a result resting on a (c) input says that assumption.
Retrieved convention (one per chapter, D-929): a and b keys carry the retrieval date
of the register entry they are read from (nuclear-data.yml 2026-11-19; the NEA
report 2026-12-02); EVERY m key carries the computation date of this hand-over,
RETRIEVED_M below.  A note that states a basis is built from the variables that
compute the value (D-929(b)).
Writes expected/handover.json and expected/handover.txt.
Use:  import handover; handover.load()["sixday.factor.eop_to_6day"]
"""
from __future__ import annotations

import json
import os

import common as c
from common import data, model
from homayoun.report import Report

HERE = os.path.dirname(os.path.abspath(__file__))
JSON = os.path.join(HERE, "expected", "handover.json")

R_ND = "2026-11-19"        # data/nuclear-data.yml retrieval date (ENDF/B-VIII.0, ENSDF, AME2020)
R_NEA = "2026-12-02"       # NEA/NDC/R(2023)1 read on the rendered page (register ch27)
RETRIEVED_M = "2026-12-23"  # computation date of this hand-over, for every tag-m key

TAGS = ("a", "b", "c", "m")


def _put(d, key, value, unit, note, tag, source, retrieved):
    assert tag in TAGS, key
    assert note.strip() and source.strip() and retrieved.strip(), key
    d[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
              "source": source, "retrieved": retrieved}


def _m(d, key, value, unit, note, source="Chapter 27 model"):
    """A key computed by this book (tag m), dated by RETRIEVED_M."""
    _put(d, key, value, unit, note, "m", source, RETRIEVED_M)


# [start: build]
def build() -> dict:
    out: dict = {}
    th = c.T_MO_H
    t5 = 5.0                        # the basis written into the '.5d' key names
    t_irr, dly = c.T_IRR_D, c.DELAY_H
    eta = float(data.reg("ch27.recovery_efficiency"))
    wk_y = float(data.reg("ch27.weeks_per_year_demand"))
    q_h = float(data.reg("nea27.distribution_loss_per_hour_quoted"))
    q_d = float(data.reg("nea27.extra_day_loss_quoted"))
    q_x = float(data.reg("nea27.extra_day_production_increase_quoted"))
    orc = float(data.reg("reliability.nea_orc_margin"))
    ENDF = "ENDF/B-VIII.0 neutron-induced fission yields via data/nuclear-data.yml"
    for nuc in ("Mo-99", "I-131", "Cs-137", "Sr-90"):
        k = nuc.lower().replace("-", "")
        _put(out, f"yield.u235.thermal.{k}.cumulative", model.yield_cum(nuc),
             "per fission", "cumulative yield of " + nuc + ", U-235 thermal fission; "
             "read from the evaluated file (Ch 14 data set)", "a", ENDF, R_ND)
        _put(out, f"yield.pu239.thermal.{k}.cumulative",
             model.yield_cum(nuc, "Pu-239"), "per fission",
             "cumulative yield of " + nuc + ", Pu-239 thermal fission; read from the evaluated file",
             "a", ENDF, R_ND)
    _put(out, "yield.u235.thermal.mo99.independent", model.yield_ind("Mo-99"),
         "per fission", "independent (direct) yield of Mo-99, U-235 thermal; read from the "
         "evaluated file", "a", ENDF, R_ND)
    _put(out, "yield.u235.thermal.mo99.relative_unc_1sigma",
         model.yield_unc("Mo-99") / c.Y_MO, "fraction",
         "evaluation uncertainty of the Mo-99 cumulative yield, one sigma, as a fraction of the "
         "yield; a ratio of two entries of the same evaluated file", "a", ENDF, R_ND)
    chain_src = "Chapter 27 chain model (companion/ch27/model.py), lesson sec-ch27-c-chain"
    _m(out, "chain.mo99.arrival_fraction.5d",
       model.arrival_fraction("mo99", t5 * 86400.0), "1",
       f"atoms of Mo-99 present at {t5:g} d of constant-rate fission / atoms at the cumulative-yield "
       "value; chain Zr-99, Nb-99, Nb-99m, Mo-99 with ENSDF half-lives and branchings (tag a) and "
       "ENDF/B-VIII.0 yields (tag a); upstream members faster than the first state are folded "
       "into it (stated approximation)", chain_src)
    te_h = data.half_life("Te-131m", "h")
    _m(out, "chain.i131.arrival_fraction.5d",
       model.arrival_fraction("i131", t5 * 86400.0), "1",
       f"same definition at {t5:g} d for the I-131 chain; Te-131m ({te_h:g} h) delays the last member; "
       "ENSDF half-lives and ENDF/B-VIII.0 yields (tag a)", chain_src)
    f_mw = model.fission_rate(1e6, c.FPJ)
    _m(out, "fission.rate_per_MW", f_mw, "1/s",
       f"1 MW x {c.FPJ:.3g} fission/J; the conversion is the benchmark convention of "
       "IAEA-TECDOC-233 (tag b), the product is this book's arithmetic")
    _m(out, "mo99.activity.eob.per_MW.5d",
       model.activity_growth(f_mw, c.Y_MO, c.LAM_MO, t5 * 86400.0) / c.CI,
       "Ci/MW", f"Mo-99 activity at end of irradiation per MW of fission power in the targets, "
       f"{t5:g} d at constant power, no decay delay applied (EOB basis); the {t5:g} d is the "
       "teaching irradiation of A-520 (tag c); fission conversion tag b, yield and half-life tag a; "
       "teaching result, not a design value")
    _m(out, "mo99.activity.saturation.per_MW", f_mw * c.Y_MO / c.CI,
       "Ci/MW", "F Y: fission rate per MW times the cumulative Mo-99 yield, the saturation limit "
       "(EOB basis, no decay delay); fission conversion tag b, yield tag a")
    _put(out, "sixday.half_life_used", th, "h",
         "Mo-99 half-life used throughout the chapter (the NEA report uses "
         f"{c.NEA_T_MO_H:g} h, tag b); the book's evaluated value, D-009",
         "a", "ENSDF (NuDat 3) via data/nuclear-data.yml, D-009", R_ND)
    f6 = model.decay_factor(144.0, th)
    _m(out, "sixday.factor.eop_to_6day", f6, "1",
       f"2^(-144 h / T) with T = {th:g} h; NEA convention (tag b): six days after end of "
       "processing (EOP); measured from EOP, so independent of the EOB->EOP delay")
    _m(out, "sixday.factor.6day_to_eop", 1.0 / f6, "1",
       "EOP activity per six-day curie; the reciprocal of the EOP->six-day factor; measured "
       "from EOP, so independent of the EOB->EOP delay (the delay basis enters only through the "
       "delay_*h keys)")
    _m(out, "sixday.loss_per_hour", model.loss_per_hour(th), "fraction/h",
       f"decay loss per hour of distribution at T = {th:g} h; NEA quotes about {100 * q_h:g} %/h "
       f"(T = {c.NEA_T_MO_H:g} h, tag b)")
    _m(out, "sixday.loss_per_day", 1 - model.decay_factor(24, th), "fraction/day",
       f"decay loss per day at T = {th:g} h; NEA quotes {100 * q_d:g} % (tag b)")
    _m(out, "sixday.extra_day_increase", model.extra_day_increase(th), "fraction",
       f"increase of EOP production that offsets one extra day of distribution, T = {th:g} h; "
       f"NEA quotes {100 * q_x:g} % (tag b)")
    for d in data.reg("ch27.decay_grid_hours"):
        _m(out, f"sixday.factor.eob_to_6day.delay_{int(d)}h",
           model.decay_factor(d + 144.0, th), "1",
           f"EOB activity to six-day activity for a delay of {d:g} h from EOB to EOP "
           f"(2^(-({d:g} + 144) h / {th:g} h)); the delay grid is the teaching grid A-530 (tag c)")
    # capacity arithmetic
    tab = model.reactor_table()
    wk, yr = model.weekly_sum(tab), model.yearly_sum(tab)
    nea_tab = "NEA/NDC/R(2023)1 Appendix 1 Table 1, ten reactors (tag b)"
    _m(out, "capacity.weekly_nameplate_sum", wk, "6-day Ci/week",
       f"sum of the per-week column of {nea_tab}; the sum is this book's arithmetic; it includes "
       f"MURR ({tab['MURR']['per_week']:g}), whose customer stopped in 2023; without it "
       f"{wk - tab['MURR']['per_week']:g}")
    _m(out, "capacity.yearly_sum", yr, "6-day Ci/year",
       f"sum of the printed per-year column of {nea_tab} (2027 level); the sum is this "
       "book's arithmetic")
    _m(out, "capacity.average_weekly", yr / wk_y, "6-day Ci/week",
       f"yearly sum / {wk_y:g} weeks (A-527, tag c); without MURR "
       f"{(yr - tab['MURR']['per_year']) / wk_y:.0f}")
    _put(out, "demand.weekly.end_2022", c.DEMAND_WEEK, "6-day Ci/week",
         "global weekly demand at end of 2022, approximately, in six-day curies (EOP + 6 d "
         "convention); read as printed", "b", "NEA/NDC/R(2023)1 p. 12 (register nea27.demand_end_2022)",
         R_NEA)
    _m(out, "demand.weekly.with_orc", model.required_capacity(c.DEMAND_WEEK, orc),
       "6-day Ci/week", f"demand x (1 + {orc:g}), NEA outage reserve capacity; demand and "
       "margin both tag b, the product is this book's arithmetic")
    n1 = model.n_minus_one(tab, c.DEMAND_WEEK)
    _m(out, "capacity.n_minus_1.rest_weekly", n1["rest"], "6-day Ci/week",
       f"weekly nameplate with the largest unit ({n1['largest']}) removed; {nea_tab}; without MURR "
       f"{n1['rest'] - tab['MURR']['per_week']:g}")
    _m(out, "capacity.n_minus_1.rest_over_demand", n1["ratio"], "1",
       f"rest / demand ({c.DEMAND_WEEK:g} six-day Ci per week, tag b)")
    from l_ladder import floor, solve as ladder
    from l_sixday import cost
    a_eop, a_eob, f, p, g = cost(c.DEMAND_WEEK, t_irr, dly, eta)
    k6 = model.from_six_day(1.0, th)
    case = (f"{t_irr:g} d irradiation (A-520, tag c), {dly:g} h from EOB to EOP (A-521, tag c), "
            f"{100 * eta:g} % recovery (A-522, tag c; no loss in processing)")
    _m(out, "world.demand.activity_at_eop", a_eop, "Ci",
       f"{c.DEMAND_WEEK:g} six-day Ci per week (tag b) x {k6:.4g} (EOP per six-day curie); "
       "EOP basis, independent of the delay and irradiation assumptions "
       f"(recovery {100 * eta:g} %, A-522 tag c)")
    _m(out, "world.fission_power_lower_bound", p, "MW",
       f"fission power in the targets so that one weekly batch delivers the demand; {case}; "
       "a LOWER BOUND ONLY for this irradiation length and this delay, and only against losses after "
       f"the irradiation; a shorter irradiation or delay needs less (floor for T -> 0 and no delay: "
       f"{p * floor() / ladder(t_irr, dly)['six']:.3g} MW), a longer delay needs more; not a design value")
    _m(out, "world.u235_fissioned_per_week", g, "g",
       f"U-235 fissioned in one weekly batch of the same case ({case})")
    from l_ng import solve as ng
    s = ng()
    _m(out, "ng.rate_per_atom.trap", s["rate"], "1/s",
       f"Mo-98(n,gamma) rate per atom: sigma_0 and I_0 of Mo-98 (tag a, Hogdahl form), "
       f"phi_th = n_th v0 of the Ch 10 trap (teaching conversion of the benchmark group flux, "
       f"tag c), f = {s['f']:g} (mean of the water-filled trap, Ch 17 Monte Carlo, tag m); "
       "rests on the (c) spectrum of phi_th")
    m_eop = k6 / (s["sa"] / c.CI)
    m_eob = (k6 / model.decay_factor(dly, th)) / (s["sa"] / c.CI)
    _m(out, "ng.specific_activity.5d_natural", s["sa"] / c.CI, "Ci/g Mo",
       f"natural Mo, {s['t_d']:g} d irradiation (A-525, tag c), no decay delay (EOB basis), flux as "
       f"in ng.rate_per_atom.trap (tag c spectrum); teaching result; published range "
       f"{data.reg('nea27.sa_ng_range')[0]:g}-{data.reg('nea27.sa_ng_range')[1]:g} Ci/g (tag b). "
       f"Mass of Mo per six-day curie: {m_eop:.4g} g if the delay from EOB to EOP is 0 h "
       f"(EOP per six-day curie {k6:.4g} / this SA), {m_eob:.4g} g if it is {dly:g} h (A-521)")
    _m(out, "ng.specific_activity.carrier_free", s["cf"] / c.CI, "Ci/g",
       "lambda N_A / M with M = 98.9077 g/mol (Mo-99 atomic mass, AME2020 tag a) and the "
       "ENSDF half-life (tag a); carrier-free, independent of flux and irradiation time")
    return out
# [end: build]


def load() -> dict:
    """Name -> value as one flat dict (reads the JSON)."""
    d = json.load(open(JSON, encoding="utf-8"))
    return {k: v["value"] for k, v in d.items()}


def main():
    d = build()
    os.makedirs(os.path.dirname(JSON), exist_ok=True)
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    r = Report()
    r.line("Chapter 27 hand-over (name, value, unit, tag); six fields in handover.json")
    r.table(["name", "value", "unit", "tag"],
            [[k, v["value"], v["unit"], v["tag"]] for k, v in d.items()],
            ["s", ".5g", "s", "s"])
    r.save("companion/ch27/expected/handover.txt")


if __name__ == "__main__":
    main()
