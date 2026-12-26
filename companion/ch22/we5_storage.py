"""WE 22-5 (A): decay heat of a discharged element and of targets in pool
storage (links to Ch 48 and Ch 55)."""
import common as c
import model as m
import we_common as w
from homayoun import data
from homayoun.report import Report

st = c.ch22("storage")
share = int(data.reg("hrr.plates_standard")) / int(data.reg("hrr_safety13.plates_total"))
ncyc = int(st["cycles_in_core"])
seg = c.cycle_segments(ncyc, frac=share)
T_fpd = ncyc * w.T1
EV = 1.602176634e-19
r = Report()
r.line("WE 22-5: one standard element after 10 cycles, and two targets")
r.kv("element mean power", share * w.P0 / 1e3, ".1f", "kW")
r.kv("full-power time in the core", T_fpd / 86400, ".1f", "d")
for lab, t in [("30 d", 2.592e6), ("1 a", 3.1536e7)]:
    ww = float(m.way_wigner_ratio(t, T_fpd)) * share * w.P0
    pr = float(w.ratio([t], seg)[0]) * w.P0
    r.kv(f"{lab}: WW (continuous T), program", f"{ww:.1f} W, {pr:.1f} W")
tde = data.nuclear()["target_decay_energy"]
E_lu = (tde["Lu-177"]["E_lp_keV"] + tde["Lu-177"]["E_em_keV"]) * 1e3 * EV
r.kv("Lu-177 energy per decay", E_lu / EV / 1e3, ".2f", "keV")
r.kv("Lu-177 heat per TBq", 1e12 * E_lu * 1e3, ".2f", "mW/TBq")
r.kv("Lu-177 target at EOB (teaching)", float(st["lu177_TBq"]) * 1e12 * E_lu, ".3f", "W")
iI = w.net.index("I-131")
E_I = w.net.e_tot[iI] * 1e6 * EV
r.kv("I-131 energy per decay", w.net.e_tot[iI] * 1e3, ".2f", "keV")
r.kv("I-131 target at EOB (teaching)", float(st["i131_TBq"]) * 1e12 * E_I, ".3f", "W")
r.save(c.out("we5_storage"))
