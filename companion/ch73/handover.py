r"""Chapter 73 hand-over: RESULTS only, six fields per key, all the book's own arithmetic (tag m) on invented inputs."""
import json
import math
import os

import common as c
import l_number as ln
import l_supply as ls
import model as m
from homayoun.report import ROOT

SRC = "Chapter 73 teaching models (register group acc73, tag c; Chapters 1, 5 and 60 read by name)"


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": c.RET}

    a1, a2, D = c.AVAIL5["onsite_cyclotron"], c.AVAIL5["regional_supplier"], c.WORK_DAYS
    s = ls.spells()
    put("supply.days_without_product.onsite_cyclotron", (1 - a1) * D, "d/a", f"(1-{a1}) x {D} working days (Chapter 5, c)")
    put("supply.days_without_product.cyclotron_plus_regional_independent", m.diverse_unavailability(a1, a2, 0.0) * D, "d/a", f"{1 - a1:.2f} x {1 - a2:.2f} x {D}; no shared cause (Chapter 5, c)")
    put("supply.days_without_product.cyclotron_plus_regional_shared_cause", m.diverse_unavailability(a1, a2, c.BETA) * D, "d/a", f"shared part {c.BETA} of the smaller unavailability (Chapter 5, c)")
    put("supply.interruptions_per_year.daily_model", s["n_daily"], "1/a", f"{D} a (1-a), a = {a1}; every day independent of the others")
    put("supply.interruptions_per_year.renewal_model", s["n_ren"], "1/a", f"{D}/(up {s['mtbf']:.1f} d + repair {s['mttr']} d); exponential up and repair times")
    put("supply.longest_interruption_mean.daily_model", s["long_daily"], "d", f"mean of the longest outage of a year, {s['Y']} simulated years, seed 7373, se {s['se_d']:.4f}")
    put("supply.longest_interruption_mean.renewal_model", s["long_ren"], "d", f"same, se {s['se_r']:.4f}")
    put("capacity.suite_scans_per_year.full", ls.SLOTS, "1/a", "every slot of two scanners: 18 a day, 250 days")
    put("capacity.suite_scans_per_year.after_downtime_and_no_show", ls.cap_real(), "1/a", f"(4500 - {c.LOST60:.1f} slots lost, Chapter 60) x (1 - {c.NO_SHOW})")
    put("capacity.suite_scans_per_year.after_downtime_no_product_and_no_show", ls.cap_with_product(), "1/a", "as above, and the slots of the 7.5 days without product taken off (causes independent)")
    put("capacity.scans_over_need_all_tracers", ls.cap_real() / ls.need_total(), "fraction", f"over the yearly need of Chapter 1, {ls.need_total():.1f} scans, no growth")
    for F in (3, 5):
        t, km = ls.reach(F)
        put(f"reach.f18_km.decay_factor_{F}", km, "km", f"{t:.1f} min of road at a constant {c.SPEED:g} km/h; {c.PROC['F-18']} min process and {c.WAIT_INJ:g} min wait taken off; minutes, not kilometres, decide")
    put("measurement.records_per_period.8_to_6_percent", m.n_per_period(.08, .06), "count", "two-sided 5 per cent test, 80 per cent power, independent records")
    put("measurement.funnel_bounds_width", 1 - c.CH["linked"][0] / c.CH["referred"], "fraction", "width of the worst-case bounds = share of referrals without a known end")
    mc = ln.its_mc()
    put("measurement.its_level_step_sd.24_pre_24_post", ln.step_sd_exact()[0], "d", f"sd of the least-squares step for the known noise, exact; {mc['runs']} simulated series give {mc['sd']:.4f} (A-1447, c)")
    put("measurement.its_classical_interval_coverage.24_pre_24_post", mc["cover"], "fraction", f"share of {mc['runs']} intervals meant for 95 per cent that hold the true step; monthly errors with correlation {c.ITS['rho']}")
    return out


if __name__ == "__main__":
    d = build()
    with open(os.path.join(ROOT, "companion", "ch73", "expected", "handover.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    for k, v in d.items():
        print(f"{k:<72} {v['value']:>10.5g}  {v['unit']}")
