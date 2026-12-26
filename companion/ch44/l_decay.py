"""Lesson h-decay: waiting as decontamination; the long-lived impurity that
waiting cannot remove (Chapter 29 ratios, read by name; half-lives from the
nuclear data file)."""
import math

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

r = Report()
r.line("time to reach a decay factor DF = 2^(t/T) by waiting only:")
r.line("nuclide    T1/2 h     DF=10     DF=100    DF=1000   (hours)")
for nm in ("C-11", "Ga-68", "F-18", "Cu-64", "Zr-89", "Mo-99", "I-131"):
    T = data.half_life(nm, "h")
    r.line(f"{nm:<8} {T:9.3f} {m.wait_time_h(10, T):9.2f} {m.wait_time_h(100, T):9.2f} {m.wait_time_h(1000, T):9.2f}")
r.line()
T = data.half_life("F-18", "h")
lam = math.log(2) / T
r.kv("F-18 lambda", lam, ".5f", "1/h")
r.kv("F-18 DF after 12 h", math.exp(lam * 12), ".2f")
r.kv("F-18 DF after 24 h", math.exp(lam * 24), ".2f")
r.line()
r.line("wait t, then wipe n cycles (stainless 90 %, bare concrete 60 %):")
D = c.R("decon")
film = D["film_um"]
for nm in ("stainless", "bare_concrete"):
    i = D["finishes"].index(nm)
    phi = m.pen_fraction(D["s_um"][i], film)
    rs, rp = D["r_surface"][i], D["r_pore"][i]
    dfw = lambda t: math.exp(lam * t)
    for t in (0.0, 6.0, 12.0, 18.0):
        n = None
        for k in range(0, 200):
            if m.decon_residual(phi, rs, rp, k) / dfw(t) <= 0.01 / 100:
                n = k
                break
        r.line(f"  {nm:<13} wait {t:4.0f} h -> cycles for total DF 10^4: {n}")
r.line()
# composition after waiting: Ga-68 with Ga-66 (activity ratio at 3 h after EOB from Ch 29)
r66 = c.hv(29, "impurity.Ga66_per_Ga68")
l68 = math.log(2) / data.half_life("Ga-68", "h")
l66 = math.log(2) / data.half_life("Ga-66", "h")
t0 = 3.0
r.line("Ga-66 per Ga-68 (activity ratio) read from Chapter 29 at 3 h after EOB:")
r.kv("  ratio at 3 h", r66, ".5f")
for t in (3.0, 6.0, 12.0, 24.0):
    ratio = r66 * math.exp((l68 - l66) * (t - t0))
    dfw = math.exp(l68 * (t - t0))
    r.line(f"  at {t:4.0f} h: ratio {ratio:9.4f}  Ga-68 reduced by {dfw:9.2f}  Ga-66 share {ratio / (1 + ratio):.4f}")
r89 = c.hv(29, "impurity.Zr88_per_Zr89")
l89 = math.log(2) / data.half_life("Zr-89", "h")
l88 = math.log(2) / data.half_life("Zr-88", "h")
r.line("Zr-88 per Zr-89 (ratio at 24 h after EOB, Chapter 29):")
for t in (24.0, 240.0, 720.0):
    ratio = r89 * math.exp((l89 - l88) * (t - 24.0))
    r.line(f"  at {t:5.0f} h: ratio {ratio:8.5f}  (Zr-89 down by {math.exp(l89 * (t - 24.0)):9.2f})")
r.kv("time at which Zr-88 activity equals Zr-89", 24.0 + math.log(1 / r89) / (l89 - l88), ".1f", "h")
c.publish(decay_ga_ratio3=r66, decay_F18_df12=math.exp(lam * 12), decay_ga66_ratio_24h=r66 * math.exp((l68 - l66) * 21))
r.save(c.out("l_decay"))
