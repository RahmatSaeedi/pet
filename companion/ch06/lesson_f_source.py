"""Lesson f-slowing: an order-of-magnitude check of the 1/E law in the HRR.
The fission neutron source of the 10 MW benchmark core, spread over the
fuelled volume (21 standard + 4 control positions of 77 x 81 mm, 600 mm
high), is taken as the slowing-down density q; with the moderating power of
water (WE 6-1 program) the 1/E law gives a flux per unit lethargy that is
compared with the value read from the ANL group fluxes."""
from __future__ import annotations

import inputs as inp
import lesson_benchmark
import lesson_fission
import we1_thermalize
from homayoun.report import Report


# [start: solve]
def solve():
    px, py = (float(x) for x in inp.reg("hrr.pitch").split("x"))
    h = float(inp.reg("hrr.active_height"))
    n_pos = int(inp.reg("hrr.n_standard")) + int(inp.reg("hrr.n_control"))
    vol = n_pos * px * py * h / 1000.0             # mm3 -> cm3
    src = lesson_fission.solve()["neutrons"] / vol  # n per cm3 per s
    water = next(x for x in we1_thermalize.solve()[2] if x["name"] == "H2O")
    phi_epi = src / water["power"]                 # q / (xi Sigma_s)
    bench = lesson_benchmark.solve()["phi_epi"]
    return dict(vol=vol, src=src, power=water["power"], phi_epi=phi_epi,
                bench=bench)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("1/E law with q = average fission source density of the HRR core")
    r.kv("fuelled volume (25 positions)", s["vol"], ".4e", "cm3")
    r.kv("neutron source density S", s["src"], ".3e", "1/(cm3 s)")
    r.kv("moderating power of water xi Sigma_s", s["power"], ".4f", "1/cm")
    r.kv("phi_epi = S / (xi Sigma_s), pure water", s["phi_epi"], ".3e",
         "1/(cm2 s)")
    r.kv("phi_epi from the ANL middle group", s["bench"], ".3e", "1/(cm2 s)")
    r.kv("ratio estimate / benchmark", s["phi_epi"] / s["bench"], ".3f")
    r.save("companion/ch06/expected/lesson_f_source.txt")


if __name__ == "__main__":
    main()
