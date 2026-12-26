r"""Lessons f-cost, f-class, f-alloc: cost per FDG dose for A and B at the three named rates and the three volume
bases, the break-even volume under the Chapter 41 estimate-class bands, and what a share of the reactor charged to
PET does to option C.  Raw strings only.
Run from the project root:  python -X utf8 companion/ch71/l_cost.py"""
import itertools

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN

life, capex, fixed, var = c.COSTS["lifetime_a"], c.COSTS["capex_M"], c.COSTS["fixed_opex_M"], c.COSTS["variable_per_dose"]
V = c.VOLUMES
r = Report()
r.line("Volume bases (Chapter 5 DS-I, reading Chapter 1)")
r.table(["basis", "doses a year"], [[k, v] for k, v in V.items()], ["", ".1f"])
r.line()
# ---------------------------------------------------------------- A and B at three rates and three volumes
# [start: perdose]
def per_dose(n, vol, rate, cap_scale=1.0):
    return m.cost_per_dose(capex[n] * cap_scale, fixed[n], var[n],
                           vol, rate, life[n])
# [end: perdose]
rows = []
for rn, rt in c.RATES.items():
    be = m.breakeven_doses(capex["A"], fixed["A"], var["A"], life["A"], capex["B"], fixed["B"], var["B"], life["B"], rt)
    cells = []
    for vk, vol in V.items():
        a, b = per_dose("A", vol, rt), per_dose("B", vol, rt)
        cells.append("A" if a < b else "B")
    rows.append([rn, rt, be] + cells)
r.line("break-even volume of A against B, and the cheaper option at each volume")
r.table(["rate from", "rate", "break-even", "catchment", "reach", "network"], rows, ["", ".2f", ".1f", "", "", ""])
be5 = m.breakeven_doses(capex["A"], fixed["A"], var["A"], life["A"], capex["B"], fixed["B"], var["B"], life["B"], c.RATES["ch5"])
be68 = m.breakeven_doses(capex["A"], fixed["A"], var["A"], life["A"], capex["B"], fixed["B"], var["B"], life["B"], c.RATES["ch68"])
r.kv("Chapter 69 key, break-even at its rate ch5", c.ho(69, "money.breakeven_doses_A_vs_B.at_rate_ch5"), ".1f")
r.kv("this chapter, same rate and same formula", be5, ".1f")
r.kv("Chapter 69 key, break-even at its rate ch68", c.ho(69, "money.breakeven_doses_A_vs_B.at_rate_ch68"), ".1f")
r.kv("this chapter, same rate and same formula", be68, ".1f")
r.line()
rows = []
for vk, vol in V.items():
    rows.append([vk, vol, per_dose("A", vol, c.RATES["ch5"]), per_dose("B", vol, c.RATES["ch5"]),
                 per_dose("A", vol, c.RATES["ch68"]), per_dose("B", vol, c.RATES["ch68"])])
r.line("cost per FDG dose, rate ch5 (0.08) and ch68 (0.05)")
r.table(["volume", "doses", "A 0.08", "B 0.08", "A 0.05", "B 0.05"], rows, ["", ".1f", ".1f", ".1f", ".1f", ".1f"])
r.kv("Chapter 69 B per dose at its demand 4310, rate ch5", c.ho(69, "money.cost_per_dose.B.at_rate_ch5"), ".2f")
r.kv("this chapter B per dose, volume 4309.5, rate ch5", per_dose("B", V["catchment"], c.RATES["ch5"]), ".2f")
r.kv("this chapter B per dose, volume 4310, rate ch5", per_dose("B", 4310.0, c.RATES["ch5"]), ".2f")
r.line()
# ---------------------------------------------------------------- WE 10: recover H and v from FOUR PRINTED (one-decimal) costs
# [start: recover]
x1, x2 = V["catchment"], V["reach"]
inv = 1.0 / x1 - 1.0 / x2
def recover(c1, c2):
    H = (c1 - c2) / inv
    return H, c1 - H / x1
HAr, vAr = recover(round(per_dose("A", x1, c.RATES["ch5"]), 1), round(per_dose("A", x2, c.RATES["ch5"]), 1))
HBr, vBr = recover(round(per_dose("B", x1, c.RATES["ch5"]), 1), round(per_dose("B", x2, c.RATES["ch5"]), 1))
Vstar = (HBr - HAr) / (vAr - vBr)
# [end: recover]
r.line("WE 10: fixed part H and variable part v recovered from the printed costs")
r.kv("1 / 4309.5", 1.0 / x1, ".6e")
r.kv("1 / 7809.5", 1.0 / x2, ".6e")
r.kv("difference of the reciprocals", inv, ".6e")
r.kv("H_A recovered", HAr, ".1f")
r.kv("v_A recovered", vAr, ".3f")
r.kv("H_B recovered", HBr, ".1f")
r.kv("v_B recovered", vBr, ".3f")
r.kv("V* recovered", Vstar, ".1f")
r.kv("program break-even, rate ch5", be5, ".1f")
r.kv("recovered minus program, doses", Vstar - be5, ".2f")
r.kv("same as a share of the program value", (Vstar - be5) / be5, ".5f")
r.kv("cost of A at V*, recovered H and v", HAr / Vstar + vAr, ".4f")
r.kv("cost of B at V*, recovered H and v", HBr / Vstar + vBr, ".4f")
r.kv("cost of A at V* with H_A rounded to 3 figures", 0.834e6 / Vstar + vAr, ".3f")
r.kv("cost of B at V* with H_B rounded to 4 figures", 3.626e6 / Vstar + vBr, ".3f")
r.kv("change in H from rounding all four costs by 0.05", 2 * 0.05 / inv, ".1f")
r.kv("that change over H_A", 2 * 0.05 / inv / HAr, ".5f")
r.kv("that change over H_B", 2 * 0.05 / inv / HBr, ".5f")
r.line()
# ---------------------------------------------------------------- estimate-class bands on capex
# [start: bands]
def corner_breakeven(rate, cls_A, cls_B):
    loA, hiA = c.band(cls_A)
    loB, hiB = c.band(cls_B)
    out = []
    for sa, sb in itertools.product((1 + loA, 1 + hiA), (1 + loB, 1 + hiB)):
        out.append(m.breakeven_doses(
            capex["A"] * sa, fixed["A"], var["A"], life["A"],
            capex["B"] * sb, fixed["B"], var["B"], life["B"], rate))
    return min(out), max(out)
# [end: bands]
rows = []
for cls in (5, 3):
    lo, hi = c.band(cls)
    for rn, rt in c.RATES.items():
        bmin, bmax = corner_breakeven(rt, cls, cls)
        rows.append([cls, f"{lo:+.0%} {hi:+.0%}", rn, bmin, bmax])
r.line("break-even volume over the four capex corners (A and B in the same class)")
r.table(["class", "band", "rate from", "lowest", "highest"], rows, ["d", "", "", ".1f", ".1f"])
r.line()
# what the lowest class-5 figure (6459) mixes, and each piece held alone at ONE rate (the 0.08 of this lesson)
lo5, hi5 = c.band(5)
def be_at(sa, sb, rate):
    return m.breakeven_doses(capex["A"] * sa, fixed["A"], var["A"], life["A"], capex["B"] * sb, fixed["B"], var["B"], life["B"], rate)
r.kv("class 5 lowest corner, rate ch68 (B -50, A +100, rate 0.05)", be_at(1 + hi5, 1 + lo5, c.RATES["ch68"]), ".1f")
r.kv("class 5 lowest corner, rate ch5 (B -50, A +100, rate 0.08)", be_at(1 + hi5, 1 + lo5, c.RATES["ch5"]), ".1f")
r.kv("B capex -50 percent alone, rate ch5", be_at(1.0, 1 + lo5, c.RATES["ch5"]), ".1f")
r.kv("A capex +100 percent alone, rate ch5", be_at(1 + hi5, 1.0, c.RATES["ch5"]), ".1f")
r.kv("no band, rate ch5 (the Chapter 5 value)", be_at(1.0, 1.0, c.RATES["ch5"]), ".1f")
r.line()
rows = []
for vk, vol in V.items():
    for cls in (5, 3):
        res = set()
        for rn, rt in c.RATES.items():
            bmin, bmax = corner_breakeven(rt, cls, cls)
            if vol < bmin:
                res.add("A")
            elif vol > bmax:
                res.add("B")
            else:
                res.add("band")
        rows.append([vk, vol, cls, "/".join(sorted(res))])
r.line("cheaper option at every corner (band: depends on the corner)")
r.table(["volume", "doses", "class", "result"], rows, ["", ".1f", "d", ""])
r.kv("class 5 low and high from the Chapter 41 table", c.band(5)[0], ".2f")
r.kv("class 5 high", c.band(5)[1], ".2f")
r.kv("class 3 low", c.band(3)[0], ".2f")
r.kv("class 3 high", c.band(3)[1], ".2f")
r.line()
# ---------------------------------------------------------------- the PET share and option C
# [start: share]
reactor_ann = (capex["C"] * 1e6 * m.crf(c.RATES["ch5"], life["C"])
               + fixed["C"] * 1e6)
vol = V["catchment"]
a_pd = per_dose("A", vol, c.RATES["ch5"])
b_pd = per_dose("B", vol, c.RATES["ch5"])
unit = reactor_ann / vol
# [end: share]
grid = list(c.A("pet_share_grid"))
rows = []
for s in grid:
    cpd = b_pd + s * unit
    rows.append([s, cpd, cpd / b_pd, cpd / a_pd])
r.line("C per FDG dose when a share s of the reactor annual cost is charged to PET")
r.table(["share s", "C per dose", "over B", "over A"], rows, ["", ".1f", ".3f", ".3f"])
r.kv("slope: cu per FDG dose per unit share", unit, ".1f")
r.kv("share at which C per dose equals A per dose", (a_pd - b_pd) / unit, ".4f")
r.kv("share at which C per dose is double B", b_pd / unit, ".4f")
r.kv("share at which C per dose is 1.10 times B", 0.10 * b_pd / unit, ".4f")
r.kv("Chapter 69 C row, whole reactor, rate ch5", c.C69_WHOLE_REACTOR_PER_DOSE, ".2f")
r.kv("this chapter, increment plus variable, 4309.5", unit + var["C"], ".2f")
r.kv("this chapter, B plus the whole increment", b_pd + unit, ".2f")
r.kv("Chapter 69 full cost at rate ch5, Mcu/a", c.ho(69, "fcr.full_cost_Mcu_per_a.at_rate_ch5"), ".4f")
r.kv("this chapter, increment capital plus fixed", reactor_ann / 1e6, ".4f")
r.kv("difference (Chapter 69 other elements), Mcu/a", c.ho(69, "fcr.full_cost_Mcu_per_a.at_rate_ch5") - reactor_ann / 1e6, ".4f")
r.line()
# allocation key: the same increment at the three rates
rows = []
for rn, rt in c.RATES.items():
    inc = capex["C"] * 1e6 * m.crf(rt, life["C"]) + fixed["C"] * 1e6
    rows.append([rn, rt, inc / 1e6, inc / vol, inc / V["network_y10"]])
r.line("reactor increment annual cost at the three rates; per FDG dose at two volumes")
r.table(["rate from", "rate", "Mcu/a", "per dose catchment", "per dose network"], rows, ["", ".2f", ".3f", ".1f", ".1f"])
if MAIN:
    r.save(c.out("l_cost"))
    bm = [corner_breakeven(rt, 5, 5) for rt in c.RATES.values()]
    b3 = [corner_breakeven(rt, 3, 3) for rt in c.RATES.values()]
    c.publish(cost_be_ch5=be5, cost_be_ch68=be68, cost_A_catch_ch5=a_pd, cost_B_catch_ch5=b_pd,
              cost_unit_per_dose=unit, cost_reactor_ann=reactor_ann, cost_share_equal_A=(a_pd - b_pd) / unit,
              cost_share_10pct=0.10 * b_pd / unit, cost_be5_lo_c5=min(x[0] for x in bm), cost_be5_hi_c5=max(x[1] for x in bm),
              cost_be5_lo_c3=min(x[0] for x in b3), cost_be5_hi_c3=max(x[1] for x in b3),
              cost_be_corner_ch68=be_at(1 + hi5, 1 + lo5, c.RATES["ch68"]), cost_be_corner_ch5=be_at(1 + hi5, 1 + lo5, c.RATES["ch5"]),
              we10_Vstar=Vstar, we10_HA=HAr, we10_HB=HBr, we10_vA=vAr, we10_vB=vBr, cost_be_Bhalf_ch5=be_at(1.0, 1 + lo5, c.RATES["ch5"]), cost_be_A2_ch5=be_at(1 + hi5, 1.0, c.RATES["ch5"]))
