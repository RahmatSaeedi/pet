"""WE 32-5: Cs-137 in a discharged element. Hand route: piecewise
irradiation from the CUMULATIVE yield (closed form, one nuclide); network
route: Chapter 22's matrix integration with INDEPENDENT yields."""
import math
import common as c
import model as m
from homayoun import data
from homayoun.chapters import load

c22 = load(22, "common")
m22 = load(22, "model")
r = c.Report()
share = int(data.reg("hrr.plates_standard")) / int(data.reg("hrr_safety13.plates_total"))
ncyc = int(c22.ch22("storage")["cycles_in_core"])
seg = c22.cycle_segments(ncyc, frac=share)
Fcore = float(data.reg("hrr.power")) * 1e6 * float(data.reg("hrr.fissions_per_joule"))
mix = c22.mix_hrr()
r.line("fission shares (Ch 22): " + " ".join(f"{k} {v:.3f}" for k, v in mix.items())[:50])
for k, v in mix.items():
    r.kv("  share " + k, v, ".4f")
y_u = c.ho(27, "yield.u235.thermal.cs137.cumulative")
y_p = c.ho(27, "yield.pu239.thermal.cs137.cumulative")
Y = (mix.get("U-235", 0) * y_u + mix.get("Pu-239", 0) * y_p) / (mix.get("U-235", 0) + mix.get("Pu-239", 0))
r.kv("cumulative Cs-137 yield, U-235 (Ch 27)", y_u, ".5f")
r.kv("cumulative Cs-137 yield, Pu-239 (Ch 27)", y_p, ".5f")
r.kv("mixed yield, U-235 and Pu-239 shares", Y, ".5f")
lam = c.lam("Cs-137")
tend = sum(d for d, _ in seg)
# [start: hand]
N, t = 0.0, 0.0
for d, f in seg:
    t += d
    if f > 0:
        N += (f * Y * (1 - math.exp(-lam * d)) / lam
              * math.exp(-lam * (tend - t)))
# [end: hand]
N *= Fcore
r.kv("fissions in one element (all cycles)", sum(d * f for d, f in seg) * Fcore, ".4e")
r.kv("Cs-137 atoms at discharge, hand route", N, ".4e")
net = c22.network()
N0 = m22.history_inventory(net, mix, seg)
i, j = net.index("Cs-137"), net.index("Ba-137m")
r.kv("Cs-137 atoms at discharge, network", N0[i] * Fcore, ".4e")
r.kv("network / hand", N0[i] * Fcore / N, ".4f")
r.line()
rows = []
for lab, tt in (("1 a", 3.1536e7), ("10 a", 3.1536e8)):
    Nt = m22._ode(net, N0, (0.0, tt), [tt])[:, -1] * Fcore
    A = net.lam * Nt
    Ah = lam * N * math.exp(-lam * tt)
    rows.append([lab, Ah, A[i], A[j] / (0.9469945 * A[i])])
r.table(["cooling", "A hand Bq", "A network", "Ba/(0.947 Cs)"], rows, ["", ".4e", ".4e", ".4f"])
r.save(c.out("we5_spent"))
