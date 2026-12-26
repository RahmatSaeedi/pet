r"""Lessons c-anchor and c-slot: the IAEA planning anchors read by name against the book's own
capacity arithmetic, the scanner slot, the patients per day, overbooking."""
import math

import common as c
import model as m

# ---------------------------------------------------------------- anchors
r = c.Report()
r.line("planning anchors READ from the register (IAEA HHS No. 11, EANM, OECD)")
r.kv("scans per scanner per year", c.IAEA_SCANS, ".0f", "1/a")
r.kv("scanners per million (lo,dev lo,dev hi)", " ".join(str(x) for x in c.IAEA_PER_MILLION))
r.kv("uptake places per scanner (lo, hi)", " ".join(str(x) for x in c.IAEA_PLACES))
r.kv("EANM uptake window (min)", " ".join(str(x) for x in c.WINDOW))
r.kv("OECD exams per 1000 (4 countries)", " ".join(str(x) for x in c.OECD))
# [start: anchors]
per_1000_lo = c.IAEA_PER_MILLION[0] * c.IAEA_SCANS / 1000.0
per_1000_hi = c.IAEA_PER_MILLION[2] * c.IAEA_SCANS / 1000.0
# millions served at the dense end
people_lo = c.PET_SCANNERS / c.IAEA_PER_MILLION[2]
people_hi = c.PET_SCANNERS / c.IAEA_PER_MILLION[0]
# [end: anchors]
r.line()
r.kv("exams per 1000 implied (1.0/M)", per_1000_lo, ".2f", "per 1000")
r.kv("exams per 1000 implied (2.5/M)", per_1000_hi, ".2f", "per 1000")
r.kv("population for 2 scanners at 2.5/M", people_lo, ".2f", "million")
r.kv("population for 2 scanners at 1.0/M", people_hi, ".2f", "million")
r.kv("inside OECD range [1.2, 31.1]?",
     str(min(c.OECD) <= per_1000_lo and per_1000_hi <= max(c.OECD)))
r.kv("Chapter 43 base exam rate", c.C43_DEM["base_exam_rate_per_1000"], ".1f", "per 1000")
# [start: served]
exams_year = c.PET_SCANNERS * math.floor(m.patients_per_scanner_day(c.DAY_H, c.AVAIL, m.slot_min(c.ACQ, c.OVERHEAD))) * c.C34["days_per_year"]
r.line()
r.kv("suite exams per year (2 scanners x 9 x 250)", exams_year, ".0f", "1/a")
r.kv("scanner-equivalents at 2000 per scanner", exams_year / c.IAEA_SCANS, ".3f")
for rate in (per_1000_lo, per_1000_hi, c.C43_DEM["base_exam_rate_per_1000"]):
    r.kv(f"population served at {rate:.1f} per 1000", exams_year / rate / 1000.0, ".3f", "million")
# [end: served]
c.save(r, "l_anchor")

# ---------------------------------------------------------------- slot and capacity
r = c.Report()
# [start: slot]
slot = m.slot_min(c.ACQ, c.OVERHEAD)
real = m.patients_per_scanner_day(c.DAY_H, c.AVAIL, slot)
whole = math.floor(real)
per_year = whole * c.C34["days_per_year"]
used = whole * slot
slack = c.DAY_H * 60.0 - used
# [end: slot]
r.kv("acquisition (Chapter 2)", c.ACQ, ".0f", "min")
r.kv("overhead (Chapter 2)", c.OVERHEAD, ".0f", "min")
r.kv("slot = acquisition + overhead", slot, ".0f", "min")
r.kv("register slot_min (A-007)", c.SLOT_REG, ".0f", "min")
r.kv("available minutes per day", c.DAY_H * 60 * c.AVAIL, ".0f", "min")
r.kv("patients per scanner-day (real)", real, ".3f")
r.kv("whole slots booked", whole, "d")
r.kv("scans per scanner per year", per_year, ".0f", "1/a")
r.kv("ratio to IAEA planning figure", per_year / c.IAEA_SCANS, ".3f")
r.kv("minutes of slots in an 8 h day", used, ".0f", "min")
r.kv("slack left in the day", slack, ".0f", "min")
r.kv("slack share of the day", slack / (c.DAY_H * 60), ".4f")
r.kv("1 - availability", 1 - c.AVAIL, ".4f")
r.line()
# [start: overbook]
booked = m.booked_for_scanned(whole, c.CANCEL)
extra_per_day = booked - whole
suite = c.PET_SCANNERS * whole
# [end: overbook]
r.kv("bookings for 9 arrivals", booked, ".3f")
r.kv("extra bookings per scanner-day", extra_per_day, ".3f")
r.kv("expected arrivals if booking 9", whole * (1 - c.CANCEL), ".3f")
r.kv("suite patients per day (2 scanners)", suite, "d")
r.kv("suite patients per year", suite * c.C34["days_per_year"], ".0f", "1/a")
r.kv("Chapter 43 gate: patients per day", 18, "d")
r.kv("Chapter 34 patients per scanner-day", c.C34["patients_per_scanner_day"], "d")
r.line()
r.line("what a long-field-of-view scanner would change (hypothetical)")
for acq in (c.ACQ, c.LAF["acq_min"]):
    s = m.slot_min(acq, c.OVERHEAD)
    n = math.floor(m.patients_per_scanner_day(c.DAY_H, c.AVAIL, s))
    r.kv(f"acquisition {acq:.0f} min -> slot {s:.0f} min", n, "d", "patients/day")
c.save(r, "l_slot")
