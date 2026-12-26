"""Lesson sec-ch41-c-inputs: a design input carries a provenance tag, and the tag is
a price. Torricelli drain time of Chapter 37 as the worked case (A-801).
Output: expected/l_c_inputs.txt"""
import common as c
from common import Report, m, data


def main():
    br = data.reg("ch37.breach")
    pool = data.reg("ch22.pool")
    v = c.reg("inputs")
    names = ["area", "depth", "opening_diameter", "discharge_coefficient", "core_top_height"]
    x = [pool["surface_m2"], pool["depth_m"], br["diameter_m"], br["Cd"], br["core_top_m"]]
    f = lambda A, H, d, cd, h: m.drain_time_s(A, cd, d, H, h)
    r = Report()
    r.line("input uncertainty budget of the pool drain time (Chapter 37 inputs)")
    r.kv("drain time to core top", f(*x) / 3600.0, ".4f", "h")
    r.kv("Chapter 37 published", c.hv(37, "loca.drain_time_to_core_top_h"), ".4f", "h")
    r.line()
    # [start: solve]
    sens = [m.log_sens(f, x, i) for i in range(5)]
    r.line("input                   S      sig(pub)  share   sig(firm)  share")
    for label, tags in (("pub", v["as_published_tags"]),
                        ("firm", v["firmed_tags"])):
        sig = [v["rel_unc_by_tag"][tags[n]] for n in names]
        parts, tot = m.variance_budget(sens, sig)
        if label == "pub":
            sp, tp, gp = sig, parts, tot
        else:
            sf, tf, gf = sig, parts, tot
    for i, n in enumerate(names):
        r.line(f"{n:<22}{sens[i]:6.3f}{sp[i]:9.2f}{tp[i] / gp:8.3f}"
               f"{sf[i]:10.2f}{tf[i] / gf:8.3f}")
    r.line()
    r.kv("relative sigma of drain time, as published", gp ** 0.5, ".3f")
    r.kv("relative sigma of drain time, after firming", gf ** 0.5, ".3f")
    # [end: solve]
    r.save("companion/ch41/expected/l_c_inputs.txt")
    return sens, gp, gf


if __name__ == "__main__":
    main()
