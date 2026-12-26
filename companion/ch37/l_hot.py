"""Lessons l_hot_ria, l_hot_lof, l_race: the explicit hot channel (hot.py)
driven by the core-average transients, against the temperatures ANL published
for its hot channel (TECDOC-643 vol. 3, Tables 26-29 and 34), and the energy
account that answers the opening puzzle of the chapter."""
from __future__ import annotations

import numpy as np

import common as c
import hot
import scen as s
from homayoun import data
from homayoun.report import Report, write_csv

D = c.dollar()
# the two steady correlations of Chapter 21 at its nominal hot channel
CHF = (float(c.handover(21)["chfr_mirshak"])
       * float(c.handover(21)["q_peak_W_m2"]))
CHF_SK = (float(c.handover(21)["chfr_sudo_kaminaga"])
          * float(c.handover(21)["q_peak_W_m2"]))


def ria_case(boiling=True, scale_h=1.0, dt=1e-4, film="DB", **kw):
    a = dict(rho_dollar=1.5, t_ramp=0.5, t_end=1.2, trip=True, scale_h=scale_h)
    a.update(kw)
    r = s.ria(**a)
    H = hot.HotChannel(boiling=boiling, scale_h=scale_h, film=film)
    return r, H.run(r.t, r.P, np.full(len(r.t), H.W0), dt=dt)


def ria_full_case(rho_dollar, P0=None, film_x=1.0, core_x=1.0, boiling=True,
                  lead=2.0, **kw):
    """The insertion followed until the shutdown has acted (scen.ria_full),
    and the hot channel along the last `lead` seconds before the trip and to
    the end. film_x scales the film coefficient of the hot channel only,
    core_x the plate-to-water exchange of the core model."""
    r = s.ria_full(rho_dollar, 0.5, P0=P0, scale_h=core_x, **kw)
    H = hot.HotChannel(boiling=boiling, scale_h=film_x)
    t = np.linspace(max(0.0, r.t_trip - lead), r.t[-1], 6001)
    P = np.array([r.at("P", x) for x in t])
    return r, H.run(t, P, np.full(len(t), H.W0), dt=1e-4)


def lof_case(tau, dt=1e-3, film="DB", exact_flow=False, y=None):
    """exact_flow: the core flow itself decays as exp(-t/tau), as ANL
    defines it; otherwise the pump does and the core water lags behind."""
    y = s.lof(tau=tau) if y is None else y
    H = hot.HotChannel(film=film)
    k = y["t"] <= y["t15"]
    W = y["M"].W0 * np.exp(-y["t"][k] / tau) if exact_flow else y["W"][k]
    return y, H.run(y["t"][k], y["n"][k] * y["M"].P_init, W, dt=dt)


def main():
    # -------------------------------------------------- insertion
    anl = {1.5: (156.7, 183.4, 82.0), 1.35: (108.0, 114.8, 58.2)}
    r = Report()
    r.line("Hot channel in the benchmark insertions against ANL (Table 29)")
    rows = []
    keep = {}
    for rd in (1.35, 1.5):
        res, x = ria_case(rho_dollar=rd)
        keep[rd] = (res, x)
        rows.append([f"{rd} $", x["clad"], anl[rd][0], x["centre"], anl[rd][1],
                     x["outlet"], anl[rd][2]])
    r.table(["ramp", "clad C", "ANL", "centre C", "ANL", "outlet C", "ANL"],
            rows, ["", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    r.line()
    r.line("1.50 $ in 0.5 s: one thing changed at a time")
    rows = []
    for lab, kw, a in (("shutdown, boiling", {}, 157.0),
                       ("shutdown, no boiling", dict(boiling=False), 157.0),
                       ("no shutdown, boiling", dict(trip=False), 263.0),
                       ("no shutdown, no boiling",
                        dict(trip=False, boiling=False), 263.0)):
        res, x = ria_case(**kw)
        q = float(x["trace"][:, 4].max())
        rows.append([lab, res.P.max() / 1e6, x["clad"], a, q / 1e6, q / CHF,
                     q / CHF_SK])
    r.table(["case", "peak MW", "clad C", "ANL", "flux MW/m2", "flux/Mir",
             "flux/S-K"],
            rows, ["", ".4g", ".1f", ".0f", ".2f", ".2f", ".2f"])
    r.kv("steady critical heat flux of Ch 21 (Mirshak)", CHF / 1e6, ".2f", "MW/m2")
    r.kv("steady critical heat flux of Ch 21 (Sudo-Kaminaga)", CHF_SK / 1e6,
         ".2f", "MW/m2")
    res, x = keep[1.5]
    tr = x["trace"]
    for lab, lim in (("Mirshak", CHF), ("Sudo-Kaminaga", CHF_SK)):
        kk = tr[tr[:, 4] > lim][:, 0]
        r.kv(f"time above the {lab} value", (kk[-1] - kk[0]) * 1e3, ".0f", "ms")
    kq = tr[tr[:, 4] > CHF_SK]
    r.kv("clad when the flux first passes Sudo-Kaminaga", kq[0, 1], ".1f", "C")
    b = s.scram()
    r.kv("power when the rods start to move",
         res.at("P", res.t_trip + b.delay) / 1e6, ".1f", "MW")
    j = int(res.Tf.argmax())
    fd = float(data.reg("hrr_safety13.moderator_direct_heating"))
    Cf = c.c13.thermal().Cf
    r.kv("mean plate maximum at", res.t[j], ".3f", "s")
    r.kv("  its rise", res.Tf[j] - res.Tf[0], ".1f", "K")
    r.kv("  energy released until then", res.E[j] / 1e6, ".2f", "MJ")
    r.kv("  rise if none had left the plates", (1 - fd) * res.E[j] / Cf, ".1f", "K")
    Hf = hot.HotChannel()
    r.kv("hot-point power factor", Hf.f.max(), ".2f")
    r.kv("hot clad at 10 MW steady (this channel)",
         Hf.run(np.linspace(0, .2, 11), np.full(11, c.P_NOM),
                np.full(11, Hf.W0), dt=1e-3)["clad0"], ".1f", "C")
    qa = (183.4 - 156.7) / (float(c.handover(19)["R_meat_m2K_W"])
                            + float(c.handover(19)["R_clad_m2K_W"]))
    r.kv("flux implied by ANL centre minus clad", qa / 1e6, ".2f", "MW/m2")
    r.line("(CHF = steady correlation at nominal flow; the flux stands above")
    r.line(" it for milliseconds only; the model has no critical heat flux)")
    r.save(c.out("l_hot_ria"))
    res, x = keep[1.5]
    tr = x["trace"][::20]
    k = (tr[:, 0] >= 0.45) & (tr[:, 0] <= 1.0)
    write_csv("diagrams/data/ch37-ria.csv", ["t", "P_MW", "E_MJ", "clad"],
              [[a[0], float(np.interp(a[0], res.t, res.P)) / 1e6,
                float(np.interp(a[0], res.t, res.E)) / 1e6, a[1]] for a in tr[k]])
    tt = x["trace"][x["trace"][:, 1] > x["trace"][:, 5]][:, 0]

    # -------------------------------------------------- loss of flow
    r2 = Report()
    r2.line("Hot channel in the benchmark loss of flow against ANL (12 MW)")
    rows = []
    al = {1.0: ("hrr_safety13.anl_lof_fast_leu", 87.5),
          25.0: ("hrr_safety13.anl_lof_slow_leu", 83.7)}
    lofs = {}
    for tau in (1.0, 25.0):
        y, h = lof_case(tau)
        lofs[tau] = (y, h)
        a = data.reg(al[tau][0])
        rows.append([f"{tau:.0f} s", h["clad0"], h["clad"], h["t_clad"], al[tau][1],
                     h["centre"], a["fuel_C"], h["outlet"], a["outlet_C"], y["hc1"]])
    r2.table(["tau", "clad 0", "clad C", "at s", "ANL", "centre", "ANL",
              "outlet", "ANL", "estimate"], rows,
             ["", ".1f", ".1f", ".3f", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f"])
    r2.line("(up to 15 % flow, downward; ANL peak times 0.371 and 4.29 s;")
    r2.line(" estimate = Ch 13 hot-spot formula, all factors at one point)")
    r2.line()
    r2.line("Clad peak minus ANL (K), one thing changed at a time")
    rows = []
    for lab, kw in (("pump law, Dittus-Boelter", {}),
                    ("ANL flow, Dittus-Boelter", dict(exact_flow=True)),
                    ("ANL flow, Sieder-Tate", dict(exact_flow=True, film="ST"))):
        rows.append([lab] + [lof_case(tau, y=lofs[tau][0], **kw)[1]["clad"]
                             - al[tau][1] for tau in (1.0, 25.0)])
    r2.table(["hot channel", "tau 1 s", "tau 25 s"], rows, ["", "+.1f", "+.1f"])
    rows = []
    for rd in (1.35, 1.5):
        rows.append([f"{rd} $", keep[rd][1]["clad"] - anl[rd][0],
                     ria_case(rho_dollar=rd, film="ST")[1]["clad"] - anl[rd][0]])
    r2.table(["insertion", "Dittus-Boelter", "Sieder-Tate"], rows,
             ["", "+.1f", "+.1f"])
    r2.save(c.out("l_hot_lof"))
    y, h = lofs[1.0]
    tr = h["trace"][::10]
    write_csv("diagrams/data/ch37-lof-first.csv", ["t", "flow", "P", "clad"],
              [[a[0], float(np.interp(a[0], y["t"], y["W"])) / y["M"].W0,
                float(np.interp(a[0], y["t"], y["n"])), a[1]] for a in tr])

    # -------------------------------------------------- the account
    r3 = Report()
    r3.line("The puzzle: same quantity for both curves")
    Cf = c.c13.thermal().Cf
    r3.kv("heat capacity of the plates Cf", Cf / 1e3, ".2f", "kJ/K")
    r3.kv("plate time constant Cf/hA", Cf / c.c13.thermal().hA, ".4f", "s")
    i = int(res.P.argmax())
    P = res.P
    half = res.t[P > P.max() / 2]
    r3.line()
    r3.line("Curve 1: 1.50 $ insertion with the benchmark shutdown")
    r3.kv("peak power", P.max() / 1e6, ".1f", "MW")
    r3.kv("full width at half maximum", (half[-1] - half[0]) * 1e3, ".1f", "ms")
    r3.kv("energy to the peak", res.E[i] / 1e6, ".2f", "MJ")
    r3.kv("energy to 1.2 s", res.E[-1] / 1e6, ".2f", "MJ")
    fd = float(data.reg("hrr_safety13.moderator_direct_heating"))
    r3.kv("mean plate rise if none escaped", (1 - fd) * res.E[-1] / Cf, ".0f", "K")
    r3.kv("mean plate rise, model", float(res.Tf.max() - res.Tf[0]), ".0f", "K")
    r3.kv("hottest clad, hot channel", x["clad"], ".1f", "C")
    r3.kv("time the hot clad is above saturation", (tt[-1] - tt[0]) * 1e3, ".0f", "ms")
    r3.line()
    r3.line("Curve 2: core without water, 5 minutes after it is bare")
    w = c.load(22, "we_common")
    A, H0, a, Cd, _, _, z_top = c.load(37, "l_loca").pool()
    tb = c.own.drain_time(A, a, H0, z_top, Cd)
    ts = np.linspace(tb, tb + 300, 601)
    pw = w.ratio(ts) * w.P0
    E = float(np.trapezoid(pw, ts))
    r3.kv("time after shutdown", tb / 3600, ".3f", "h")
    r3.kv("decay power", pw[0] / 1e6, ".4f", "MW")
    r3.kv("power ratio curve 1 / curve 2", P.max() / pw[0], ".0f")
    r3.kv("energy in 5 minutes", E / 1e6, ".1f", "MJ")
    r3.kv("energy ratio curve 2 / curve 1", E / res.E[-1], ".1f")
    r3.kv("energy given to the plates, curve 1", (1 - fd) * res.E[-1] / 1e6, ".2f", "MJ")
    r3.kv("energy ratio, given to the plates", E / ((1 - fd) * res.E[-1]), ".1f")
    cum = np.concatenate(([0.0], np.cumsum(0.5 * (pw[1:] + pw[:-1]) * np.diff(ts))))
    r3.kv("curve 2 has released as much as curve 1 after",
          float(np.interp(res.E[-1], cum, ts - tb)), ".0f", "s")
    r3.kv("mean plate rise if none escaped", E / Cf, ".0f", "K")
    r3.save(c.out("l_race"))


if __name__ == "__main__":
    main()
