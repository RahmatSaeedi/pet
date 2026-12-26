"""Lesson h2: one product's activity through its timeline: build-up under
irradiation, decay in transit, decay inside the cell. Why an end-of-bombardment
entry activity is a conservative input (and by how much)."""
import math
import common as c

r = c.Report()
hc = c.reg("hotcell_week")
t_tr = float(hc["fdg_eob_to_cell_min"]) * 60.0     # s, EOB to cell entry
t_cell = float(hc["fdg_cell_hours"]) * 3600.0      # s, time in the cell
A_eob = float(hc["fdg_batch_GBq_EOB"])             # GBq at EOB
# [start: timeline]


def buildup(lam, T):                 # fraction of saturation after time T
    return 1.0 - math.exp(-lam * T)


def cell_integral(lam, A0, t_c):     # GBq s: integral of A0 e^{-lam t} dt
    return A0 * (1.0 - math.exp(-lam * t_c)) / lam
# [end: timeline]


lamF = c.lam("F-18")
r.kv("F-18 half-life", c.nuc()["F-18"]["half_life_s"] / 60, ".2f", "min")
rows = [[k, buildup(lamF, k * c.nuc()["F-18"]["half_life_s"])] for k in (0.5, 1, 2, 3, 4, 5)]
r.table(["T in half-lives", "fraction of saturation"], rows, [".1f", ".4f"])
r.line()
for n in ("Cu-64", "Lu-177", "I-131"):
    T12 = c.nuc()[n]["half_life_s"]
    r.kv(n + " half-life", T12 / 3600, ".2f", "h")
r.line()
r.kv("EOB activity of the FDG batch (A-624)", A_eob, ".1f", "GBq")
f_tr = math.exp(-lamF * t_tr)
r.kv("transit EOB to cell", t_tr / 60, ".0f", "min")
r.kv("fraction left at cell entry", f_tr, ".4f")
r.kv("entry activity if decay in transit counted", A_eob * f_tr, ".2f", "GBq")
I_eob = cell_integral(lamF, A_eob, t_cell)
I_dec = cell_integral(lamF, A_eob * f_tr, t_cell)
r.kv("time integral in the cell, EOB value", I_eob / 3600, ".2f", "GBq h")
r.kv("time integral in the cell, decayed entry", I_dec / 3600, ".2f", "GBq h")
r.kv("EOB entry over decayed entry", I_eob / I_dec, ".4f")
r.kv("same ratio from exp(+lam t_tr)", math.exp(lamF * t_tr), ".4f")
r.line()
r.line("peak activity in the cell is the entry activity itself; the")
r.line("integral over the stay differs by the same factor for any cell time")
for tc in (1.0, 3.0, 6.0):
    a = cell_integral(lamF, A_eob, tc * 3600)
    b = cell_integral(lamF, A_eob * f_tr, tc * 3600)
    r.kv(f"  integral ratio, stay {tc:g} h", a / b, ".4f")
r.save(c.out("l_h2_timeline"))
