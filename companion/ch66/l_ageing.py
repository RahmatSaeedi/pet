r"""Lesson h-mech: ageing mechanisms of this facility's materials, read from Chapter 24's printed output (A-1309).
Nothing about a material is restated: every rate is read by name.  Raw strings only."""
import os

import common as c
import model as m
from homayoun.report import Report, ROOT

MAIN = __name__ == "__main__"
c.WRITE = MAIN
AG = c.AG
r = Report()
G = "companion/ch24/expected/"
fl_yr = c.read_kv(G + "we4_be_replace.txt", "front-face fluence per CDR year")
fl_plan = c.read_kv(G + "we4_be_replace.txt", "illustrative planning fluence")
life_a = c.read_kv(G + "we4_be_replace.txt", "A: front-row life, no row swap")
life_b = c.read_kv(G + "we4_be_replace.txt", "B: life with row swap (mean)")
dpa20 = c.read_kv(G + "we2_dpa.txt", "structure at 0.1 x flux, 20 a")
conc40 = c.read_kv(G + "we8_concrete.txt", "fluence at the concrete face, 40 a")
conc_ref = float(c.data.reg("materials24.concrete_field")["fluence_n_cm2"])
cyc = c.read_kv("companion/ch14/expected/l_hrr_cycle.txt", "cycles per year")
fpd = c.read_kv("companion/ch14/expected/l_hrr_cycle.txt", "full-power days per cycle")
out_d = c.read_kv("companion/ch14/expected/l_hrr_cycle.txt", "teaching outage between cycles")
frac = c.read_kv("companion/ch14/expected/l_hrr_cycle.txt", "time fraction at power")
ox_hot = None
with open(os.path.join(ROOT, G + "l_griess.txt"), encoding="utf-8") as fh:
    for line in fh:
        cells = line.split()
        if cells[:1] == ["hot"] and "5.7-7.0" in cells:
            ox_hot = float(cells[-1])
assert ox_hot is not None
pen = ox_hot / c.GF["oxide_per_penetration"]
ox_lo = c.read_kv(G + "l_griess.txt", "Pawel, hot: residence")
pen_lo = ox_lo / c.GF["oxide_per_penetration"]
r.line("Read from Chapter 24 and Chapter 14 printed output (not restated)")
r.kv("Be front-face fluence per CDR year", fl_yr, ".3e", "n/cm2")
r.kv("Be illustrative planning fluence", fl_plan, ".3e", "n/cm2")
r.kv("Be front-row life, no row swap", life_a, ".1f", "a")
r.kv("Be life with row swap", life_b, ".1f", "a")
r.kv("Al structure at 0.1 x flux, 20 a", dpa20, ".3f", "dpa")
r.kv("fluence at concrete face, 40 a", conc40, ".3e", "n/cm2")
r.kv("concrete reference fluence (materials24)", conc_ref, ".1e", "n/cm2")
r.kv("hot-spot oxide over the fuel residence", ox_hot, ".2f", "um")
r.kv("oxide per penetration (materials24)", c.GF["oxide_per_penetration"], ".1f")
r.kv("cycles per year (Chapter 14)", cyc, ".3f")
r.kv("full-power days per cycle", fpd, ".2f", "d")
r.line()
# [start: usage]
def used(rate_per_year, reference, years):
    """fraction of a reference consumed after `years` at a constant rate."""
    return rate_per_year * years / reference
# [end: usage]
hdr = ["years"] + ["Be/plan", "Al dpa", "conc/ref", "cycles", "hours at power"]
rows = []
for y in AG["years"]:
    rows.append([y, used(fl_yr, fl_plan, y), dpa20 / 20 * y, conc40 / 40 * y / conc_ref, cyc * y, frac * 8766.0 * y])
r.table(hdr, rows, [".0f", ".3f", ".2f", ".1f", ".0f", ".0f"])
r.line()
r.line("Cladding metal consumed by the fuel-plate oxide (replaced with fuel)")
r.kv("oxide at the hot spot, one residence", ox_hot, ".2f", "um")
r.kv("metal penetration = oxide / 1.4", pen, ".2f", "um")
r.kv("cladding thickness (benchmark core)", c.CLAD_MM * 1000, ".0f", "um")
r.kv("fraction consumed, Griess upper end", pen / (c.CLAD_MM * 1000), ".4f")
r.kv("oxide at the hot spot, Pawel lower end", ox_lo, ".3f", "um")
r.kv("fraction consumed, Pawel lower end", pen_lo / (c.CLAD_MM * 1000), ".5f")
r.kv("ratio of the two ends of the band", ox_hot / ox_lo, ".0f")
r.kv("teaching trigger fraction (A-1309)", AG["trigger_fraction"], ".2f")
r.line()
r.line("What the usage clocks say a long-lived component sees in 40 years")
r.kv("start-stop cycles in 40 a", cyc * 40, ".0f")
r.kv("hours at power in 40 a", frac * 8766.0 * 40, ".0f", "h")
r.kv("pump-hours of one always-running pump, 40 a", 8766.0 * 40, ".0f", "h")
if MAIN:
    r.save(c.out("l_ageing"))
c.publish(ag_fl_yr=fl_yr, ag_be_frac_30=used(fl_yr, fl_plan, 30), ag_be_frac_40=used(fl_yr, fl_plan, 40),
          ag_conc_ratio_40=conc40 / conc_ref, ag_dpa_40=dpa20 / 20 * 40, ag_cycles_40=cyc * 40,
          ag_hours_40=frac * 8766.0 * 40, ag_clad_frac=pen / (c.CLAD_MM * 1000), ag_ox=ox_hot, ag_pen=pen, ag_clad_frac_lo=pen_lo / (c.CLAD_MM * 1000), ag_ox_lo=ox_lo)
