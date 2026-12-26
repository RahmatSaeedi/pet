"""Lessons i-uncert and j-scope: spread of the total end-state frequency and
its sensitivity to the main teaching assumptions, one change at a time."""
import math
import common as c
import model as m
from homayoun.report import Report, write_csv

N = int(c.UNC["mc_n"])


def freqs(beta=c.BETA, ie_scale=1.0, hep_scale=1.0, flap_scale=1.0):
    psd = m.exact_mcs(m.mocus(c.SD_TREE, "SD_FAIL"), c.sd_p(beta))
    p = c.dhr_p(beta)
    p["OPER"] = min(1.0, p["OPER"] * hep_scale)
    p["MAKEUP"] = min(1.0, p["MAKEUP"] * hep_scale)
    p["FLAP"] = p["FLAP"] * flap_scale
    lh = ut = 0.0
    for ie, house in (("loop_per_a", c.HOUSE_LOOP), ("lof_per_a", c.HOUSE_NOLOOP),
                      ("ria_per_a", c.HOUSE_NOLOOP)):
        f = c.IE[ie] * ie_scale
        q = m.exact_mcs(m.mocus(c.DHR_TREE, "DHR_FAIL", house), p)
        lh += f * (1 - psd) * q
        ut += f * psd
    return lh, ut


r = Report()
b_lh, b_ut = freqs()
r.line("one change at a time (teaching model, per year)")
rows = [["base", b_lh, b_ut, 1.0, 1.0]]
for lab, kw in (("beta 0.02", dict(beta=0.02)), ("beta 0.20", dict(beta=0.20)),
                ("all IE x 3", dict(ie_scale=3.0)), ("HEP x 5", dict(hep_scale=5.0)),
                ("flap valve x 10", dict(flap_scale=10.0))):
    lh, ut = freqs(**kw)
    rows.append([lab, lh, ut, lh / b_lh, ut / b_ut])
r.table(["case", "f(LH)", "f(UT)", "LH ratio", "UT ratio"], rows,
        ["s", ".3e", ".3e", ".3f", ".3f"])
r.line()
# distribution of the total frequency (rare-event sums, independent draws)
rng = c.rng(7)
tot = 0.0
sd_m, dl_m = m.mocus(c.SD_TREE, "SD_FAIL"), m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP)
dn_m = m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_NOLOOP)


def efs(mcs):
    return {e: (c.UNC["ef_hep"] if e in ("OPER", "MAKEUP") or e.startswith("CCF")
                else (1.0 if e == "NOREC" else c.UNC["ef_component"]))
            for cs in mcs for e in cs}


psd = m.mc_rare_event(sd_m, c.sd_p(), efs(sd_m), N, rng)
ql = m.mc_rare_event(dl_m, c.dhr_p(), efs(dl_m), N, rng)
qn = m.mc_rare_event(dn_m, c.dhr_p(), efs(dn_m), N, rng)
fl = {k: m.sample_lognormal(c.IE[k], c.UNC["ef_ie"], N, rng)
      for k in ("loop_per_a", "lof_per_a", "ria_per_a")}
f_ut = sum(fl.values()) * psd
f_lh = fl["loop_per_a"] * ql + (fl["lof_per_a"] + fl["ria_per_a"]) * qn
total = f_ut + f_lh
mean, se, q5, q50, q95 = m.summarize(total)
r.line(f"total f(LH)+f(UT), N = {N} samples")
r.kv("mean", mean, ".3e")
r.kv("standard error of the mean", se, ".1e")
r.kv("point estimate (means in)", b_lh + b_ut, ".3e")
r.kv("5 % / 50 % / 95 %", f"{q5:.2e} / {q50:.2e} / {q95:.2e}")
p_mean = float((total > mean).mean())
r.kv("share of samples above the mean", p_mean, ".3f")
r.kv("95 % over 5 %", q95 / q5, ".1f")
r.kv("beta q_rod x total frequency, share of the total",
     c.BETA * c.C["rod_fti"] * sum(c.IE.values()) / (b_lh + b_ut), ".3f")
r.line()
r.line("order of the two end states: f(UT) / f(LH)")
import l_depend
v = l_depend.results()
for lab, x in (("base", v["base"]), ("second circuit without power", v["fA"]),
               ("loss of flow takes the pumps", v["fB"]), ("both", v["both"])):
    r.kv("  " + lab, v["ut"] / x, ".0f")
r.save(c.out("l_scope"))
edges = [10 ** (-6 + 0.1 * k) for k in range(31)]
hist = [int(((total >= a) & (total < b)).sum()) for a, b in zip(edges, edges[1:])]
write_csv("diagrams/data/ch38-total.csv", ["f", "share"],
          [[a, h / N] for a, h in zip(edges, hist)] + [[edges[-1], 0.0]])
