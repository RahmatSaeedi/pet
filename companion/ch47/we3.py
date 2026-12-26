"""WE 47-3: rational-method peak runoff and collector size for a service-road catchment."""
import math

import common as c
import model as m
from homayoun.report import Report

RF = c.R("rainfall")
PI = c.R("pipes")
a, b, cc = RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"]
A, C = RF["we3_area_ha"], RF["we3_C"]
n, L, S = RF["we3_n"], RF["we3_L_m"], RF["we3_S"]
Lp, vp, Sp = RF["we3_pipe_L_m"], RF["we3_pipe_v_m_s"], RF["we3_pipe_S"]
r = Report()


# [start: solve]
t_pipe = Lp / vp / 60.0
tc = t_pipe + 3.0
for _ in range(200):
    i = m.idf(a, b, cc, tc)
    new = m.sheet_tc_min(n, L, S, i) + t_pipe
    if abs(new - tc) < 1e-12:
        break
    tc = new
i = m.idf(a, b, cc, tc)
Q = m.rational_Q(C, i, A)
D = m.manning_full_D(Q, PI["manning_n"], Sp)
# [end: solve]
r.kv("catchment area", A, ".2f", "ha")
r.kv("runoff coefficient", C, ".2f")
r.kv("pipe travel time", t_pipe, ".4f", "min")
r.kv("overland time at the final intensity", m.sheet_tc_min(n, L, S, i), ".4f", "min")
r.kv("tc = overland + pipe (fixed point)", tc, ".4f", "min")
r.kv("intensity i(tc)", i, ".3f", "mm/h")
r.kv("Q = C i A / 360", Q, ".5f", "m3/s")
r.kv("Q in L/s", Q * 1000, ".2f")
r.kv("required full-pipe diameter", D, ".4f", "m")
size = min(s for s in PI["diameters_mm"] if s / 1000.0 >= D)
Qf = m.manning_full_Q(size / 1000.0, PI["manning_n"], Sp)
r.kv("chosen size", size, ".0f", "mm")
r.kv("full-pipe capacity of that size", Qf, ".5f", "m3/s")
r.kv("peak as fraction of capacity", Q / Qf, ".4f")
# sensitivity to the intensity curve: i x 1.2
Q12 = m.rational_Q(C, 1.2 * i, A)
r.kv("Q with the curve 20 % higher", Q12, ".5f", "m3/s")
r.kv("diameter with the curve 20 % higher", m.manning_full_D(Q12, PI["manning_n"], Sp), ".4f", "m")
# the 5-minute shortcut: use i(5) instead of i(tc)
Q5 = m.rational_Q(C, m.idf(a, b, cc, 5.0), A)
r.kv("Q if i(5 min) were used", Q5, ".5f", "m3/s")
r.kv("ratio to the tc-based peak", Q5 / Q, ".4f")
r.save(c.out("we3"))
c.publish(we3_tpipe=t_pipe, we3_tc=tc, we3_i=i, we3_Q=Q, we3_D=D, we3_size=size, we3_Qf=Qf, we3_frac=Q / Qf, we3_Q12=Q12, we3_Q5=Q5)
