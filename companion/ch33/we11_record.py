"""WE 33-11: decision record on the chapter's method route (generated from checks)."""
import json
import os

import common as C
from homayoun.report import ROOT


# [start: solve]
def solve():
    p = os.path.join(ROOT, "companion", "ch33", "expected", "checks.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)
# [end: solve]


def main():
    r = C.Report()
    chk = solve()
    for x in chk:
        r.line(f"{x['diff']:+.2e}  {x['what'][:60]}")
    r.line()
    r.line("absolute differences (percent), in row order:")
    for i in range(0, len(chk), 8):
        r.line("  " + "  ".join(f"{100 * abs(x['diff']):.3f}" for x in chk[i:i + 8]))
    for lim in (0.01, 0.05, 0.10, 0.11):
        k = sum(abs(x["diff"]) < lim for x in chk)
        r.line(f"  below {lim:.0%}: {k} of {len(chk)}")
    n_ind = sum(x["indep"].startswith("independent") for x in chk)
    r.line(f"rows labelled independent: {n_ind}; same model: "
           f"{len(chk) - n_ind}")
    sn = [x for x in chk if "S_N" in x["what"]][0]
    sig = abs(sn["diff"]) / (sn["se"] * (1.0 + sn["diff"]))
    r.line(f"S_N row: {abs(sn['diff']):.3%} against MC se {sn['se']:.3%};")
    r.line(f"  both on the S_N base: {sig:.2f} se")
    kn = [x for x in chk if "Klein" in x["what"]][0]
    r.line(f"Klein-Nishina row: {abs(kn['diff']) / kn['se']:.2f} se with "
           f"{kn['n']} draws")
    r.save("companion/ch33/expected/we11_record.txt")


if __name__ == "__main__":
    main()
