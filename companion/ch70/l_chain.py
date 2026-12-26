r"""Lessons i-chain and i-real: the hand chain, the first-order estimate, and the real path by this chapter's own short formulas."""
import common as c
import model as m


def real(k=1.1):
    """This chapter's own route from the activity of a patient to four results, k times today's activity."""
    v = c.all_values()
    a = v["door4"] * k / v["chain4"]
    t = m.minutes(a, v["sat4"], c.F18)
    t0 = m.minutes(v["door4"] / v["chain4"], v["sat4"], c.F18)
    window = v["gap4"] + round(t0, 2)
    t10 = m.minutes(v["eob10"] * k, v["sat4"], c.F18)
    import math
    return dict(eob4=a, beam4=t, beam0=t0, window=window, gap4=window - t, dose5=v["dose5"] * k, bare5y=v["bare5y"] * k, office5=v["office5"] * k,
                office5b=v["office5b"] * k, lead5=v["lead5"] + v["slope5"] * math.log(k), eob10=v["eob10"] * k, beam10=t10)


def main():
    p, d = c.A("four_box"), c.A("change")
    r = c.Rep()
    r.line("Chapter 70: the hand chain (teaching values A-1380) and the real path")
    rows = []
    for k in ("flow", "dp", "fan", "total", "need", "left"):
        f = lambda q, k=k: m.chain(p, q)[k]
        rows.append([k, f(1), f(1 + d), 100 * m.rel(f(1 + d), f(1)), f(1 - d), 100 * m.rel(f(1 - d), f(1)), m.elasticity(f), 100 * m.rel(f(1.01), f(1))])
    r.table(["box", "today", "+10 %", "pct", "-10 %", "pct", "elast.", "+1 % pct"], rows, ["", ".3f", ".3f", "+.2f", ".3f", "+.2f", ".2f", "+.3f"])
    v = c.all_values()
    x = v["eob4"] / v["sat4"]
    now, new = real(1.0), real(1 + d)
    r.line()
    r.table(["real path", "today", "+10 %", "pct"], [[k, now[k], new[k], 100 * m.rel(new[k], now[k])] for k in now if k not in ("beam0", "window")], ["", ".3f", ".3f", "+.1f"])
    et = m.minutes_elasticity(x)
    r.kv("A/A_sat today", x, ".4f").kv("elasticity of the beam time", et, ".3f")
    r.kv("elasticity of the gap", -now["beam4"] / now["gap4"] * et, ".1f").kv("first order, ten per cent (pct)", -now["beam4"] / now["gap4"] * et * 10, ".0f")
    lim = v["sat4"] * (1 - 2 ** (-now["window"] / c.F18))
    r.kv("batch that fills the window, GBq", lim, ".2f").kv("  over today", lim / now["eob4"], ".4f")
    r.kv("five per cent less, gap (min)", real(.95)["gap4"], ".2f")
    r.kv("arrival 30 min before injection, MBq", 250 * 2 ** (30 / c.F18), ".1f").kv("arrival 60 min before", 250 * 2 ** (60 / c.F18), ".1f")
    import math
    mu = c.pick(57, "we2", "mu lead, glass at 511 keV", 0)
    r.kv("lead for 46.3 over 31.4 GBq, cm", math.log(v["eob10"] / c.data.reg("ch32.hotcell_week")["fdg_batch_GBq_EOB"]) / mu, ".3f")
    r.save(c.out("l_chain"))


if __name__ == "__main__":
    main()
