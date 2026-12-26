"""Lesson j1: environmental monitoring.  Decision and detection limits for a
weekly air sample (Chapter 35's rule L_C = z sigma_net, L_D = 2 L_C) against
the predicted I-131 and Ar-41 signals."""
import math

import chain as ch
import common as c
from common import Report, data, m

s = c.reg("monitoring.air_sampler")
V = s["flow_m3_h"] * s["hours"]
B = s["background_counts"]
sig = math.sqrt(2.0 * B)
Lc = s["z"] * sig
Ld = 2.0 * Lc
eff = s["efficiency"] * s["gamma_yield"] * s["count_s"] * V
r = Report()
r.line("Weekly air sample, gamma counting of I-131")
r.kv("sampled volume", V, ".1f", "m3")
r.kv("background counts B", B, ".0f")
r.kv("sigma_net = sqrt(2 B)", sig, ".2f", "counts")
r.kv("decision threshold L_C", Lc, ".2f", "counts")
r.kv("detection limit L_D", Ld, ".2f", "counts")
r.kv("counts per (Bq/m3)", eff, ".1f")
lld = Ld / eff
lc_c = Lc / eff
r.kv("decision concentration", lc_c, ".4e", "Bq/m3")
r.kv("detection concentration", lld, ".4e", "Bq/m3")
r.line()
Q = ch.released_activity("RC1", "vented")
d = ch.dose_per_nuclide(Q, "D", 300.0, "vented")
net = ch.network()
i = net.index("I-131")
mean_week = d["T"][i] / (s["hours"] * 3600.0)
r.line("RC1 vented at 300 m: I-131 time-integrated %.3e Bq s/m3" % d["T"][i])
r.kv("mean over the sampling week", mean_week, ".4e", "Bq/m3")
r.kv("signal / detection concentration", mean_week / lld, ".3f")
Qi = ch.released_activity("RC1", "isolated")
di = ch.dose_per_nuclide(Qi, "D", 300.0, "isolated")
mi = di["T"][i] / (s["hours"] * 3600.0)
r.kv("isolated path, same week", mi, ".4e", "Bq/m3")
r.kv("signal / detection concentration", mi / lld, ".3f")
r.line()
r.kv("one or more false alarms in 52 samples", 1 - 0.95 ** 52, ".3f")
k = data.nuclear()  # noqa
lim = float(__import__("json").load(open(c.os.path.join(c.COMP, "ch35", "expected",
            "handover.json"), encoding="utf-8"))["monitor.detection_limit.one_badge_net"]["value"])
r.kv("Chapter 35 one-badge detection limit", lim, ".4f", "mSv")
r.line("Ar-41 annual kerma at 500 m, busiest sector (lesson h2): see that output")
c.save(r, "l_j1_monitor")
