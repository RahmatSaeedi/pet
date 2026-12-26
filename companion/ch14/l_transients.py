"""Lessons sec-ch14-e-shutdown (KEY d2) and sec-ch14-e-power: xenon after a
shutdown from equilibrium (exact two-member solution, peak time and height
by the closed form, flux family), the condition for a peak, the comparison
of the overshoot with an available excess reactivity (physics study with
the teaching values A-274), power steps 100 -> 50 % and 50 -> 100 %, and a
restart at the xenon peak.

Writes expected/l_shutdown.txt, expected/l_xe_steps.txt and
diagrams/data/ch14-xe-shutdown.csv.
"""
from __future__ import annotations

import numpy as np

import common as c
from common import model
from homayoun.report import Report, write_csv

import lib_de

PCM = lib_de.PCM
H = model.HOUR


# [start: solve]
def shutdown(inp: dict, phi: float) -> dict:
    """Shutdown from equilibrium at flux phi (power proportional to phi)."""
    xe = inp["xe"]
    f = lib_de.core_fission_density() * phi / inp["phi"]
    i0, x0 = xe.equilibrium(f, phi)
    r = phi / inp["phiX"]
    tp = model.xe_peak_time(i0, x0, xe.lp, xe.lx)
    _, tp_c, ratio_c = lib_de.xe_peak_closed(r, xe.lp, xe.lx, inp["gI"],
                                             inp["gX"])
    ratio = float(model.xe_after_shutdown(i0, x0, xe.lp, xe.lx, tp)) / x0
    rho_eq = model.worth_equilibrium(inp["g"], inp["nu"], phi, inp["phiX"])
    q = xe.lp * i0 / (xe.lx * x0)
    return dict(phi=phi, r=r, i0=i0, x0=x0, q=q, tp=tp, tp_c=tp_c,
                ratio=ratio, ratio_c=ratio_c, rho_eq=rho_eq,
                extra=rho_eq * (ratio - 1.0))
# [end: solve]


def back_to_eq(inp: dict, s: dict) -> tuple[float, float]:
    """Times (h) when X returns to X_eq and falls to 10 % of X_eq."""
    t = np.linspace(0.0, 120 * H, 120001)
    x = model.xe_after_shutdown(s["i0"], s["x0"], inp["lamI"], inp["lamX"], t)
    k = int(np.argmax(x))
    return (lib_de.first_crossing(t, x / s["x0"], 1.0, k) / H,
            lib_de.first_crossing(t, x / s["x0"], 0.1, k) / H)


# [start: step]
def step_power(inp: dict, frac0: float, frac1: float, hours: float = 72.0):
    """Xenon worth after a step from power frac0 to frac1 (flux and fission
    rate proportional to power), starting from equilibrium at frac0."""
    xe = inp["xe"]
    f0 = lib_de.core_fission_density()
    phi0 = inp["phi"]
    i0, x0 = xe.equilibrium(f0 * frac0, phi0 * frac0)
    t = np.linspace(0.0, hours * H, 14401)
    _, x = xe.step(i0, x0, f0 * frac1, phi0 * frac1, t)
    rho = lib_de.rho_of_x(x, f0, phi0, inp["sx"], inp["nu"])
    _, x_new = xe.equilibrium(f0 * frac1, phi0 * frac1)
    rho_new = float(lib_de.rho_of_x(x_new, f0, phi0, inp["sx"], inp["nu"]))
    return t, rho, float(rho[0]), rho_new
# [end: step]


def main():
    inp = lib_de.xe_inputs("bol")
    eol = lib_de.xe_inputs("eol")
    s = shutdown(inp, inp["phi"])
    r = Report()
    r.line("Shutdown from equilibrium at the ANL BOL core-average flux")
    r.kv("I0 / X0", s["i0"] / s["x0"], ".4f")
    r.kv("q = lambda_I I0/(lambda_X X0)", s["q"], ".4f")
    r.kv("(gamma_I/gamma)(1 + r_X)", inp["gI"] / inp["g"] * (1 + s["r"]), ".4f")
    r.kv("peak time (root, closed form)", f"{s['tp'] / H:.3f}, "
         f"{s['tp_c'] / H:.3f}", "", "h")
    r.kv("X_max / X0 (exact, closed form)", f"{s['ratio']:.4f}, "
         f"{s['ratio_c']:.4f}")
    r.kv("equilibrium worth", s["rho_eq"] * PCM, ".1f", "pcm")
    r.kv("extra worth at the peak", s["extra"] * PCM, ".1f", "pcm")
    r.kv("total worth at the peak", s["rho_eq"] * s["ratio"] * PCM, ".1f", "pcm")
    tb, t10 = back_to_eq(inp, s)
    r.kv("back to X_eq after", tb, ".2f", "h")
    r.kv("down to 10 % of X_eq after", t10, ".2f", "h")
    r.kv("peak needs r_X > gamma_X/gamma_I", inp["gX"] / inp["gI"], ".4f")
    r.kv("  i.e. phi above", inp["gX"] / inp["gI"] * inp["phiX"], ".3e")
    r.line()
    r.line("Flux family (power proportional to flux)")
    fam = c.reg14("restart_cases")["flux_family"]
    rows, curves = [], []
    for phi in fam:
        e = shutdown(inp, phi)
        tb_, _ = back_to_eq(inp, e)
        rows.append([phi, e["r"], e["tp"] / H, e["ratio"], e["rho_eq"] * PCM,
                     e["extra"] * PCM, tb_])
        curves.append(e)
    r.table(["phi", "r_X", "t_peak h", "Xmax/X0", "rho_eq", "extra",
             "t_back h"], rows, [".3e", ".3f", ".2f", ".4f", ".1f", ".1f",
                                 ".2f"])
    r.line("rho_eq and extra in pcm (one group, U-235 yields)")
    r.line()
    r.line("Overshoot against an available excess (physics comparison only)")
    rows = []
    for state, d in (("BOL", inp), ("EOL", eol)):
        e = shutdown(d, d["phi"])
        for rex in c.reg14("restart_cases")["rho_ex_pcm"]:
            allowed = 1.0 + rex / (-e["rho_eq"] * PCM)
            t_on, t_off = model.dead_time(e["i0"], e["x0"], d["lamI"],
                                          d["lamX"], allowed)
            rows.append([state, rex, e["extra"] * PCM, t_on / H, t_off / H,
                         (t_off - t_on) / H])
    r.table(["state", "rho_ex", "extra", "from h", "to h", "span h"], rows,
            ["", ".0f", ".1f", ".2f", ".2f", ".2f"])
    r.line("span 0: the overshoot never exceeds the excess")
    r.save("companion/ch14/expected/l_shutdown.txt")

    t = np.linspace(0, 72 * H, 721)
    out = []
    for i, tt in enumerate(t):
        row = [tt / H]
        for e in curves:
            x = model.xe_after_shutdown(e["i0"], e["x0"], inp["lamI"],
                                        inp["lamX"], tt)
            row.append(float(x) / e["x0"])
        out.append(row)
    write_csv("diagrams/data/ch14-xe-shutdown.csv",
              ["t"] + [f"f{k}" for k in range(len(curves))], out)

    # ---------------------------------------------------------------- power
    r = Report()
    r.line("Power steps from equilibrium (BOL flux at 100 %)")
    for a, b in ((1.0, 0.5), (0.5, 1.0)):
        tt, rho, r0, rn = step_power(inp, a, b)
        k = int(np.argmin(rho)) if b < a else int(np.argmax(rho))
        r.line(f"step {100 * a:.0f} % -> {100 * b:.0f} %")
        r.kv("  rho_X before, new equilibrium", f"{r0 * PCM:.1f}, "
             f"{rn * PCM:.1f}", "", "pcm")
        r.kv("  extreme rho_X, at", f"{rho[k] * PCM:.1f} pcm, "
             f"{tt[k] / H:.2f} h")
        r.kv("  overshoot beyond new equilibrium", (rho[k] - rn) * PCM, ".1f",
             "pcm")
    r.line()
    xe = inp["xe"]
    f0 = lib_de.core_fission_density()
    i0, x0 = xe.equilibrium(f0, inp["phi"])
    tp = s["tp"]
    ip = float(i0 * np.exp(-xe.lp * tp))
    xp = float(model.xe_after_shutdown(i0, x0, xe.lp, xe.lx, tp))
    t2 = np.linspace(0, 72 * H, 14401)
    _, x2 = xe.step(ip, xp, f0, inp["phi"], t2)
    rho2 = lib_de.rho_of_x(x2, f0, inp["phi"], inp["sx"], inp["nu"])
    k = int(np.argmax(rho2))
    r.line(f"Restart to full power at the peak ({tp / H:.2f} h)")
    r.kv("  rho_X at restart", rho2[0] * PCM, ".1f", "pcm")
    r.kv("  least negative rho_X, at", f"{rho2[k] * PCM:.1f} pcm, "
         f"{t2[k] / H:.2f} h")
    r.kv("  rho_X one hour after restart",
         lib_de.rho_of_x(x2[200], f0, inp["phi"], inp["sx"], inp["nu"]) * PCM,
         ".1f", "pcm")
    r.kv("  burnout time 1/(lambda_X + sigma phi)",
         1 / (inp["lamX"] + inp["sx"] * inp["phi"]) / H, ".2f", "h")
    r.save("companion/ch14/expected/l_xe_steps.txt")


if __name__ == "__main__":
    main()
