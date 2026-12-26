r"""Lesson e-fmea: FMEA of a generic cooling pump (A-1303).  The total pump failure-to-run rate is READ from
Chapter 38 (psa.components.pump_ftr_per_h).  RPN = S x O x D; ranks; a monotone relabelling of D;
severity-first action priority.  Raw strings only."""
import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
F = c.FM
modes, S, O, D, share, hidden = F["modes"], F["S"], F["O"], F["D"], F["share"], F["hidden"]
lam = c.COMP["pump_ftr_per_h"]
r = Report()
r.line("FMEA of a generic cooling pump: eight modes (A-1303)")
r.kv("pump failure-to-run rate (Chapter 38)", lam, ".1e", "per h")
r.kv("sum of mode shares", sum(share), ".4f")
r.kv("expected failures per pump-year (8760 h)", lam * 8760, ".4f")
r.line()
# [start: rpn]
rp = m.rpn(S, O, D)                         # S x O x D, one number per mode
rk = m.ranks(rp)                            # 1 = worst
# [end: rpn]
D2 = [d * d for d in D]
rp2 = m.rpn(S, O, D2)
rk2 = m.ranks(rp2)
rows = []
for i, nm in enumerate(modes):
    rows.append([nm, S[i], O[i], D[i], rp[i], rk[i], rp2[i], rk2[i], share[i] * lam * 8760 * 1000])
r.table(["mode", "S", "O", "D", "RPN", "rank", "RPN(D^2)", "rank2", "per 1000 pump-a"], rows,
        ["", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f", ".0f", ".1f"])
r.line()
moved = [modes[i] for i in range(len(modes)) if rk[i] != rk2[i]]
r.kv("modes whose rank changes under D -> D^2", len(moved))
r.kv("pairs whose ORDER flips", sum(1 for i in range(8) for j in range(i + 1, 8)
                                    if (rp[i] > rp[j]) != (rp2[i] > rp2[j]) and rp[i] != rp[j] and rp2[i] != rp2[j]))
r.line()
smin = c.FS["action_priority_severity_min"]
r.line("Severity-first: modes with S >= %d come first, then by RPN" % smin)
order = sorted(range(8), key=lambda i: (-(S[i] >= smin), -rp[i]))
for i in order:
    r.line("  %s (S=%d, RPN=%d)" % (modes[i], S[i], rp[i]))
r.line()
r.line("Rate that sits in the top three by RPN against by rate share")
top_rpn = sorted(range(8), key=lambda i: -rp[i])[:3]
top_rate = sorted(range(8), key=lambda i: -share[i])[:3]
r.kv("share of rate in top three by RPN", sum(share[i] for i in top_rpn), ".2f")
r.kv("share of rate in top three by rate", sum(share[i] for i in top_rate), ".2f")
r.kv("modes in both lists", len(set(top_rpn) & set(top_rate)))
r.line()
r.line("Pump set: four pumps, any mode fails the pump")
r.kv("failures per year, four pumps", 4 * lam * 8760, ".4f")
r.kv("mean time between pump failures, set", 1 / (4 * lam), ".0f", "h")
r.kv("same in days", 1 / (4 * lam) / 24, ".1f", "d")
if MAIN:
    r.save(c.out("l_fmea"))
c.publish(fmea_rpn_top=max(rp), fmea_rpn_sum=sum(rp), fmea_nflip=sum(1 for i in range(8) for j in range(i + 1, 8)
          if (rp[i] > rp[j]) != (rp2[i] > rp2[j]) and rp[i] != rp[j] and rp2[i] != rp2[j]),
          fmea_top3_rate_share=sum(share[i] for i in top_rpn), fmea_year_rate=lam * 8760)
