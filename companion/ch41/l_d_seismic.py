"""Lesson sec-ch41-d-seismic: a design level read off a hazard curve is not a failure
frequency; P_F = H(A_m) exp(p^2 beta^2 / 2) for a power-law hazard (A-804).
Output: expected/l_d_seismic.txt"""
import common as c
from common import Report, m


def main():
    v = c.reg("seismic")
    a0, h0, p = v["a0_g"], v["H0_per_a"], v["slope_p"]
    r = Report()
    r.line("seismic design level and failure frequency (invented power-law hazard)")
    r.kv("H(a) = H0 (a/a0)^-p, H0", h0, ".1e", "1/a")
    r.kv("a0", a0, ".2f", "g")
    r.kv("p", p, ".2f")
    ad = m.level_for(v["design_exceedance_per_a"], h0, a0, p)
    r.kv("design level at 1e-4 per year", ad, ".4f", "g")
    r.kv("level ratio for 10x lower frequency", 10 ** (1 / p), ".4f")
    r.line()
    # [start: solve]
    r.line("beta   Am/Ad   H(Am)     closed    numeric   P_F/H(Am)")
    for b in v["beta_values"]:
        for k in (1.0, 2.0):
            am = k * ad
            cl = m.pf_closed(am, b, h0, a0, p)
            nu = m.pf_numeric(am, b, h0, a0, p)
            hz = m.hazard(am, h0, a0, p)
            r.line(f"{b:4.2f}{k:7.1f}{hz:10.2e}{cl:10.2e}{nu:10.2e}"
                   f"{cl / hz:10.3f}")
    r.line()
    tgt = v["target_failure_per_a"]
    r.line(f"median capacity needed for P_F = {tgt:.0e} per year")
    for b in v["beta_values"]:
        am = m.capacity_for(tgt, b, h0, a0, p)
        r.line(f"beta {b:4.2f}  Am = {am:7.4f} g   Am/Ad = {am / ad:6.3f}")
    # [end: solve]
    r.save("companion/ch41/expected/l_d_seismic.txt")
    return ad


if __name__ == "__main__":
    main()
