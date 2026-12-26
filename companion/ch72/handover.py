r"""Chapter 72 hand-over: results only, six fields per key, all the book's own arithmetic on teaching values (tag m)."""
import json
import os

import common as c
import l_sheet as s
import model as m
from homayoun.report import ROOT
from l_worked import crews, limit, one_crew_bound

JSON = os.path.join(ROOT, "companion", "ch72", "expected", "handover.json")
SRC = "Chapter 72 teaching models (register group coord72, A-1420 ... A-1431, tag c; no project record was opened)"


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": c.RET}

    I, V, G, D, C, R, P = c.IF, c.VE, c.GR, c.DA, c.CO, c.RE, c.PZ
    put("supply.full_patients_sheet_2000_MBq", s.answer(), "patients",
        f"patients of {P['patients']} who get {P['dose_MBq']} MBq at their own injection, {P['total_MBq']} MBq at the first, every {P['interval_min']} min, F-18 (A-1420, c)")
    put("supply.factor_eight_patients_thirty_minutes", m.total(s.N, s.DT, c.F18) / s.N, "-",
        f"sum of shares over {s.N}: activity needed at the first injection over the sum of the amounts (A-1420, c)")
    put("owner.exactly_one_share", m.owners(I["take"], I["take"])[1], "fraction", f"2a(1-a), a = {I['take']}, two independent sides (A-1421, c)")
    put("vendor.mean_rework_days", sum(d * m.p_over(q * V["assumed_kW"], V["sd_kW"]) for q, d in zip(V["margin"], V["redo_days"])), "days",
        f"sum of R(1-Phi(m/sd)), margins {V['margin']}, days {V['redo_days']}, sd {V['sd_kW']} of {V['assumed_kW']} kW (A-1422, c)")
    put("scope.confidence_after_five_requests", m.conf(G["contingency"] - 5 * G["request"], c.SD_GROW), "fraction",
        f"Phi((C-g)/sd), C = {G['contingency']}, g = {5 * G['request']}, budget set for {G['confidence']} (A-1423, c)")
    put("change.late_days_three_requests", max(0, sum(G["requests_days"]) - G["float_days"]), "days", f"{G['requests_days']} against a shared float of {G['float_days']} (A-1423, c)")
    put("site.sd_after_halving_ground", m.quad([4, 2, 4]), "units", f"root-sum-square of {c.SI['sd']} with the last one halved (A-1425, c)")
    day = [D["good_doses"]] * (D["days"] - D["bad_days"]) + [0] * D["bad_days"]
    put("capacity.scanned_over_mean_capacity", m.scanned(day, [D["slots"]] * D["days"]) / (D["days"] * D["slots"]), "fraction",
        f"sum of daily minima over the smaller sum; {D['good_doses']} doses on good days, {D['bad_days']} bad day of {D['days']}, {D['slots']} slots (A-1426, c)")
    put("commission.weeks_six_people", m.crew_bound(c.DEMAND, c.CR["people"]), "weeks", f"weekly need {c.DEMAND}, {c.CR['people']} people; bound, reached (A-1427, c)")
    L1, L2 = crews(1), crews(2)
    put("commission.delay_one_test_crew", L1 - L2, "days", f"{L1:.0f} - {L2:.0f}: Chapter 65's network laid out by its chain rule with one and two crews (not proved best)")
    put("commission.break_even_crew_day_over_delay_day", (L1 - L2) / (2 * L2 - L1), "-", f"days saved over extra crew days, both crews paid to the end; one crew by the chain rule, {L1:.0f} d (Chapter 65's network)")
    lb = one_crew_bound()
    put("commission.break_even_at_lower_bound", limit(lb, L2), "-", f"the same limit if a plan of {lb:.0f} d exists for one crew, Chapter 65's lower bound; the true limit lies between the two keys")
    put("turnover.condition_kept_after_four_copies", C["keep"] ** C["copies"], "fraction", f"{C['keep']}^{C['copies']} (A-1429, c)")
    put("detect.posterior_four_who_ask", m.posterior(R["prior"], (1 - R["find"]) ** R["readers"]), "fraction",
        f"prior {R['prior']}, {R['readers']} independent readers, each asks with chance {R['find']} (A-1430, c); readers with one and the same reading leave {R['prior']}")
    r8, r9 = (m.sigma_from_band(-.2, .3, p) for p in c.BA["readings"])
    put("assume.sigma_ratio_reading_090_over_080", r9 / r8, "-", "z(0.90)/z(0.95): any band, lognormal shape assumed (A-1431, c)")
    return out


if __name__ == "__main__":
    h = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(h, fh, ensure_ascii=False, indent=1)
    print(f"{len(h)} keys written")
