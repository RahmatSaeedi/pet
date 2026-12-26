"""Chapter 5 lesson: hub-and-spoke network - how many production hubs cover
an illustrative region (supply_market.region_area_km2) for the F-18 road
radius of WE 5-1 at each overfill limit."""
from __future__ import annotations

from common import data, model
from homayoun.report import Report
import we1_radius


# [start: solve]
def solve():
    area = data.reg("supply_market.region_area_km2")
    pack = data.reg("supply_market.hub_packing_factor")
    v, wait, limits, rows = we1_radius.solve()
    f18 = next(x for x in rows if x[0] == "F-18")
    out = []
    for f, rad in zip(limits, f18[4]):
        hubs = model.hubs_needed(area, rad, pack) if rad > 0 else None
        out.append((f, rad, hubs))
    return area, pack, out
# [end: solve]


def main():
    area, pack, out = solve()
    r = Report()
    r.line(f"Region {area:.0f} km2, packing factor {pack:.1f}; F-18 hubs")
    r.line()
    r.table(["F_max", "radius km", "hubs"],
            [[f, rad, str(h) if h else "impossible"] for f, rad, h in out],
            [".0f", ".0f", "s"])
    r.save("companion/ch05/expected/network.txt")


if __name__ == "__main__":
    main()
