r"""Lessons c-roles, c-kinds, c-line.  Raw strings only.
Run from the project root: python -X utf8 companion/ch57/l_c.py"""
import math
import common as c
import model as m
from homayoun.report import Report

d, P = c.D_OP, c.P_T
muPb = c.mu_total("lead")

# ------------------------------------------------------------- c-roles
r = Report()
r.line("Required attenuation of the wall for one batch (A-1120; Chapter 32 gammaK)")
rows = []
# [start: roles]
for n in ("Lu-177", "I-131"):
    A_MBq = c.BATCH_GBQ[n] * 1000.0
    kept, dropped = c.weights(n)
    K0 = m.kerma_rate(A_MBq, c.GK(n), d)
    T = m.required_T(P, A_MBq, c.GK(n), d)
    x = m.thickness_for(T, kept, muPb)
    rows.append([n, c.BATCH_GBQ[n], K0, T, 10 * x, 100 * dropped])
# [end: roles]
r.table(["nuclide", "GBq", "K0 uGy/h", "T required", "Pb mm", "dropped %"], rows,
        ["s", ".3f", ".1f", ".3e", ".2f", ".2f"])
r.line()
for n in ("Lu-177", "I-131"):
    kept, dropped = c.weights(n)
    top = sorted(kept, key=lambda t: -t[1])[:3]
    tail = min(kept, key=lambda t: muPb(t[0]))
    r.line(f"{n}: strongest lines (MeV, share): " + "; ".join(f"{E:.3f} {w:.3f}" for E, w in top))
    r.kv(f"{n} tail line (smallest mu)", tail[0], ".3f", "MeV")
    r.kv(f"{n} mu of lead at the tail line", muPb(tail[0]), ".4f", "1/cm")
    r.kv(f"{n} mu of lead at the strongest line", muPb(top[0][0]), ".4f", "1/cm")
    r.kv(f"{n} tail tenth-value layer", 10 * m.tvl_asymptote(kept, muPb), ".2f", "mm Pb")
    r.kv(f"{n} lines kept / lines in file", f"{len(kept)} / {len(c.P32[n]['lines'])}")
r.line()
for n in ("Lu-177", "I-131"):
    kept, dropped = c.weights(n)
    A_MBq = c.BATCH_GBQ[n] * 1000.0
    x = m.thickness_for(m.required_T(P, A_MBq, c.GK(n), d), kept, muPb)
    low = c.dropped_lines(n)
    surv = sum(w * math.exp(-float(c.MED_LO.mu(E, "total_with_coh")) * x) for E, w in low)
    r.kv(f"{n} dropped 50-100 keV lines, kerma share", sum(w for _, w in low), ".4f")
    r.kv(f"{n} their share left after the wall", surv, ".2e")
r.kv("same wall with the no-coherent mu: I-131", 10 * m.thickness_for(
    m.required_T(P, c.BATCH_GBQ["I-131"] * 1000, c.GK("I-131"), d), c.weights("I-131")[0],
    c.mu_nocoh("lead")), ".2f", "mm Pb")
if __name__ == "__main__":
    r.save(c.out("l_roles"))

# ------------------------------------------------------------- c-kinds
r = Report()
r.line("Lead thickness against activity: the three kinds of cell (A-1121)")
iso, mini = c.KIND["iso_max_Pb_mm"], c.KIND["mini_max_Pb_mm"]
# [start: kinds]
def kind_of(x_mm):
    if x_mm <= iso:
        return "isolator"
    return "mini-cell" if x_mm <= mini else "heavy cell"
table = {}
for n in ("F-18", "Lu-177", "I-131"):
    kept, _ = c.weights(n)
    row = []
    for a in c.KIND["activities_GBq"]:
        T = m.required_T(P, a * 1000.0, c.GK(n), d)
        row.append(10 * m.thickness_for(T, kept, muPb))
    table[n] = row
# [end: kinds]
hdr = ["GBq"] + list(table)
rows = [[a] + [table[n][i] for n in table] for i, a in enumerate(c.KIND["activities_GBq"])]
r.table(hdr, rows, [".1f", ".2f", ".2f", ".2f"])
r.line()
for n in table:
    ks = [kind_of(x) if x > 0 else "no wall" for x in table[n]]
    r.line(f"{n}: " + ", ".join(ks))
for n in ("F-18", "Lu-177", "I-131"):
    kept, _ = c.weights(n)
    r.kv(f"{n} added Pb per decade of activity", 10 * math.log(10) / min(muPb(E) for E, _ in kept), ".2f", "mm")
    steps = [table[n][i + 1] - table[n][i] for i in range(4)]
    r.line(f"{n} measured steps per decade (mm): " + " ".join(f"{s:.2f}" for s in steps))
r.kv("doubling the working distance saves, F-18 at 100 GBq", 10 * (
    m.thickness_for(m.required_T(P, 1e5, c.GK("F-18"), d), c.weights("F-18")[0], muPb)
    - m.thickness_for(m.required_T(P, 1e5, c.GK("F-18"), 2 * d), c.weights("F-18")[0], muPb)), ".2f", "mm Pb")
if __name__ == "__main__":
    r.save(c.out("l_kinds"))

# ------------------------------------------------------------- c-line
r = Report()
r.line("Decay along the line: fraction of the activity left at each station (A-1122)")
st, tr = c.LINE["station_min"], c.LINE["transfer_min"]
# [start: line]
def times(transfers):
    t, out = 0.0, []
    for i, s in enumerate(st):
        out.append(t)
        t += s + (transfers[i] if i < len(transfers) else 0.0)
    return out, t
t_near, tot_near = times(tr)
t_far, tot_far = times([c.LINE["extra_transfer_min"]] * 3)
# [end: line]
r.kv("total, nearby stations", tot_near, ".1f", "min")
r.kv("total, distant stations", tot_far, ".1f", "min")
r.table(["station", "t near min", "t far min"], [[nm, a, b] for nm, a, b in zip(c.LINE["station_names"], t_near, t_far)],
        ["s", ".1f", ".1f"])
r.line()
rows = []
for n in ("F-18", "Cu-64", "Lu-177", "I-131"):
    rows.append([n, c.T12(n) / 3600.0, m.decay_fraction(tot_near, c.T12(n)), m.decay_fraction(tot_far, c.T12(n)),
                 100 * (1 - m.decay_fraction(tot_far, c.T12(n)) / m.decay_fraction(tot_near, c.T12(n)))])
r.table(["nuclide", "T1/2 h", "left near", "left far", "extra loss %"], rows, ["s", ".3f", ".5f", ".5f", ".3f"])
r.line()
r.kv("ratio of the far to the near transit", tot_far / tot_near, ".3f")
r.kv("F-18: minutes for 1 % loss", c.T12("F-18") / 60.0 * math.log2(1 / 0.99), ".3f", "min")
if __name__ == "__main__":
    r.save(c.out("l_line"))
