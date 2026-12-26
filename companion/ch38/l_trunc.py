"""Lesson j-levels: how much of the total the biggest cut sets carry, and what
a probability cutoff discards (truncation), for the two trees."""
import common as c
import model as m
from homayoun.report import Report

r = Report()
for name, tree, top, house, p in (
        ("shutdown", c.SD_TREE, "SD_FAIL", None, c.sd_p()),
        ("heat removal, power lost", c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP, c.dhr_p())):
    mcs = m.mocus(tree, top, house)
    pr = sorted(((m.p_cut(s, p), s) for s in mcs), reverse=True)
    tot = sum(x for x, _ in pr)
    r.line(f"{name}: {len(pr)} cut sets, rare-event total {tot:.3e}")
    cum, rows = 0.0, []
    for i, (x, s) in enumerate(pr, 1):
        cum += x
        rows.append([i, " . ".join(sorted(s)), x, cum / tot])
    r.table(["rank", "cut set", "P(cut)", "cum. share"], rows,
            [".0f", "s", ".2e", ".4f"])
    r.line()
    for cut in (1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10):
        kept = [x for x, _ in pr if x >= cut]
        r.kv(f"cutoff {cut:.0e}: kept / lost share", f"{len(kept)} / {1 - sum(kept) / tot:.4f}")
    r.line()
r.save(c.out("l_trunc"))
