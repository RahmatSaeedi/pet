"""Chapter 19 worked examples WE 19-1 ... 19-8 (each checks the hand solution
written in the text and does the parts that are impractical by hand).

    python companion/ch19/examples.py
"""
from __future__ import annotations

import math

import numpy as np

from c19 import R, Report, model, plate, ch13, ch15, ch15_axial, k_oxide, delta_axial
from c19 import oxide_band, oxide_cases
from lessons_cd import base
from lessons_f import common as fcommon, hot_cases


# --------------------------------------------------------------- WE 19-1
def we1():
    p, q3, prod, h, Tb = base()
    r = Report()
    for name, f in (("mean plate", 1.0), ("spec hot spot", prod)):
        res = model.composite(q3 * f, p.a, p.c, p.km, p.kc, h, Tb)
        T = res["T"]
        r.line(f"{name}: q''' {q3 * f * 1e-6:.1f} W/cm3, q'' {res['qs'] * 1e-4:.2f} W/cm2")
        x = np.array([0.0, 0.5 * p.a, p.a, p.a + 0.5 * p.c, p.a + p.c])
        Tx = model.composite_profile(x, q3 * f, p.a, p.c, p.km, p.kc, h, Tb)
        r.table(["x mm", "T C"], [[xi * 1e3, ti] for xi, ti in zip(x, Tx)], [".4f", ".3f"])
        xc, Tf, _ = model.fv_half_plate(32, 32, q3 * f, p.a, p.c, p.km, p.kc, h, Tb)
        ex = model.composite_profile(xc, q3 * f, p.a, p.c, p.km, p.kc, h, Tb)
        r.kv("  FV (32 + 32 cells) max |error|", float(np.max(np.abs(Tf - ex))) * 1e3, ".4f", "mK")
        r.kv("  mean meat temperature", T["mean_meat"], ".3f", "C")
    # sensitivities of the hot-spot centre rise above the water
    r.line("hot spot: centre - water for +10 % of each input")
    base_rise = model.composite(q3 * prod, p.a, p.c, p.km, p.kc, h, Tb)["T"]["centre"] - Tb
    rows = []
    for name, kw in (("k_meat", dict(km=p.km * 1.1)), ("k_clad", dict(kc=p.kc * 1.1)),
                     ("h", dict(h=h * 1.1)), ("q'''", dict(q3=q3 * prod * 1.1)),
                     ("clad thickness", dict(c=p.c * 1.1))):
        args = dict(q3=q3 * prod, a=p.a, c=p.c, km=p.km, kc=p.kc, h=h, Tb=Tb)
        args.update(kw)
        rise = model.composite(**args)["T"]["centre"] - Tb
        rows.append([name, rise, rise - base_rise])
    r.table(["input +10 %", "rise K", "change K"], rows, ["", ".3f", "+.3f"])
    r.kv("base rise centre - water", base_rise, ".3f", "K")
    r.save("companion/ch19/expected/we1_profile.txt")


# --------------------------------------------------------------- WE 19-2
def we2():
    p, c13, Ht, qmean, Rtot = fcommon()
    dT = p.P / c13["Wcp"]
    Tin = R("hrr.inlet_temperature")
    h = c13["h"]
    r = Report()
    r.kv("mean-channel rise P / (W cp)", dT, ".3f", "K")
    r.kv("film resistance 1/h", 1e6 / h, ".3f", "1e-6 m2K/W")
    r.kv("total resistance R_tot", Rtot * 1e6, ".3f", "1e-6 m2K/W")
    for name, frl, Hx in hot_cases():
        fz = model.chopped_cosine_fz(p.H, Hx)
        q0 = qmean * frl * fz
        dTx = dT * frl
        r.line(f"{name}: F_RL {frl:.3f}, F_z {fz:.4f}, q0 {q0 * 1e-4:.2f} W/cm2")
        s = np.array([-0.30, -0.15, 0.0, 0.15, 0.30])
        Tb = model.coolant_T(s, Tin, dTx, p.H, Hx)
        Tw = model.axial_profile(s, Tin, dTx, q0, 1 / h, p.H, Hx)
        Tm = model.axial_profile(s, Tin, dTx, q0, Rtot, p.H, Hx)
        r.table(["s cm", "T_b", "T_w", "T_m"], [[a * 100, b, c, d] for a, b, c, d in
                                              zip(s, Tb, Tw, Tm)], [".0f", ".2f", ".2f", ".2f"])
        sw = model.s_max(dTx, q0, 1 / h, p.H, Hx)
        sm = model.s_max(dTx, q0, Rtot, p.H, Hx)
        r.line(f"  max wall {float(model.axial_profile(sw, Tin, dTx, q0, 1 / h, p.H, Hx)):.2f} C"
               f" at s {sw * 100:+.2f} cm; max meat "
               f"{float(model.axial_profile(sm, Tin, dTx, q0, Rtot, p.H, Hx)):.2f} C at s "
               f"{sm * 100:+.2f} cm")
    # numerical check of the closed form (mean plate)
    s = np.linspace(-p.H / 2, p.H / 2, 2001)
    f = np.cos(math.pi * s / Ht) * model.chopped_cosine_fz(p.H, Ht)
    z = (p.H / 2 - s)[::-1]
    Tb_num, Tw_num = model.axial_numeric(z, f[::-1], Tin, dT, qmean, 1 / h)
    Tw_cf = model.axial_profile(s, Tin, dT, qmean * model.chopped_cosine_fz(p.H, Ht), 1 / h,
                                p.H, Ht)
    r.kv("check: max |numeric - closed form|", float(np.max(np.abs(Tw_num[::-1] - Tw_cf))) * 1e3,
         ".4f", "mK")
    r.kv("saturation at 1.7 bar (Ch 13)", R("water13.t_sat_C"), ".2f", "C")
    r.save("companion/ch19/expected/we2_axial.txt")


# --------------------------------------------------------------- WE 19-3
def we3():
    p, c13, Ht, qmean, Rtot = fcommon()
    kox, sox = k_oxide()
    h = c13["h"]
    dT = p.P / c13["Wcp"]
    Tin = R("hrr.inlet_temperature")
    frl = ch15()["RL_anl"]
    fz = model.chopped_cosine_fz(p.H, Ht)
    q0 = qmean * frl * fz
    p_, q3, prod, h_, Tbmid = base()
    r = Report()
    r.kv("oxide conductivity", kox, ".3f", "W/(m K)")
    r.line("(1) spec hot spot section (Ch 15 product, mid-channel water)")
    rows = []
    for lab, t in oxide_cases():
        qs = q3 * prod * p.a
        d = qs * t * 1e-6 / kox
        rows.append([lab, t, d, d * kox / (kox + sox), d * kox / (kox - sox)])
    r.table(["band end", "oxide um", "dT K", "k_ox +1s", "k_ox -1s"], rows,
            ["", ".3f", ".2f", ".2f", ".2f"])
    r.line("(2) ANL-limiting plate along the channel: maxima with oxide")
    rows = []
    for lab, t in oxide_cases():
        Rox = t * 1e-6 / kox
        Rw = 1 / h                 # oxide is outside the metal: water-side face
        Rm = Rtot + Rox            # metal (clad/oxide interface) and meat see it
        sc = model.s_max(dT * frl, q0, Rw + p.c / p.kc + Rox, p.H, Ht)
        Tc = float(model.axial_profile(sc, Tin, dT * frl, q0, Rw + Rox + p.c / p.kc, p.H, Ht))
        sm = model.s_max(dT * frl, q0, Rm, p.H, Ht)
        Tm = float(model.axial_profile(sm, Tin, dT * frl, q0, Rm, p.H, Ht))
        so = model.s_max(dT * frl, q0, Rw + Rox, p.H, Ht)
        To = float(model.axial_profile(so, Tin, dT * frl, q0, Rw + Rox, p.H, Ht))
        rows.append([lab, To, Tc, sc * 100, Tm, sm * 100])
    r.table(["band end", "T metal/ox", "T clad in", "s cm", "T meat", "s cm"], rows,
            ["", ".2f", ".2f", "+.2f", ".2f", "+.2f"])
    r.line("T metal/ox = clad surface under the oxide; the water-side oxide")
    r.line("surface stays at T_b + q''/h (unchanged)")
    r.save("companion/ch19/expected/we3_oxide.txt")


# --------------------------------------------------------------- WE 19-4
def we4():
    p, c13, Ht, qmean, Rtot = fcommon()
    h = c13["h"]
    dT = p.P / c13["Wcp"]
    Tin = R("hrr.inlet_temperature")
    frl = ch15()["RL_anl"]
    fz = model.chopped_cosine_fz(p.H, Ht)
    r = Report()
    r.line("ANL-limiting plate, chopped cosine: maximum meat-centre temperature")
    rows = []
    base_T = None
    for ratio in R("ch19.burned_power_ratio"):
        for k in R("ch19.burnup_k_cases"):
            Rm = 1 / h + p.c / p.kc + p.a / (2 * k * 100)
            q0 = qmean * frl * fz * ratio
            sm = model.s_max(dT * frl, q0, Rm, p.H, Ht)
            Tm = float(model.axial_profile(sm, Tin, dT * frl, q0, Rm, p.H, Ht))
            if base_T is None:
                base_T = Tm
            rows.append([ratio, k, Tm, Tm - base_T, sm * 100])
    r.table(["power", "k_m W/cmK", "T_m max C", "vs fresh K", "s cm"], rows,
            [".2f", ".2f", ".2f", "+.2f", "+.2f"])
    # comparison with the published PARET trend (transient, Table 31)
    t31 = R("plate19.paret_k_sensitivity_leu")
    Rm = lambda k: 1 / h + p.c / p.kc + p.a / (2 * k * 100)
    q0 = qmean * frl * fz
    T05 = float(model.axial_profile(model.s_max(dT * frl, q0, Rm(0.5), p.H, Ht), Tin, dT * frl,
                                    q0, Rm(0.5), p.H, Ht))
    tp = R("hrr_safety13.anl_fast_leu_temps")["fuel_150_C"]
    r.kv("steady T_m max, k_m 0.50", T05, ".2f", "C")
    r.kv("ANL peak fuel T, $1.50/0.5 s (base)", tp, ".1f", "C")
    r.line("change of the peak fuel T when k_m rises from 0.50 W/cmK")
    r.line("(PARET K = Table 31 % x the ANL base; 'rel.' = over the rise above inlet)")
    rows = []
    for k, pub in zip(t31["k_W_per_cmK"], t31["dT_fuel_pct"]):
        Tk = float(model.axial_profile(model.s_max(dT * frl, q0, Rm(k), p.H, Ht), Tin, dT * frl,
                                       q0, Rm(k), p.H, Ht))
        dk = Tk - T05
        dp = pub / 100 * tp
        rows.append([k, dk, dk / (T05 - Tin), dp, dp / (tp - Tin)])
    r.table(["k_m W/cmK", "steady K", "steady rel.", "PARET K", "PARET rel."], rows,
            [".2f", "+.3f", "+.4f", "+.2f", "+.4f"])
    r.save("companion/ch19/expected/we4_kmeat.txt")


# --------------------------------------------------------------- WE 19-5
def we5():
    p, q3, prod, h, Tb = base()
    g = R("ch19.edge_geometry")
    b = g["margin_mm"] * 1e-3
    r = Report()
    one = model.composite(q3 * prod, p.a, p.c, p.km, p.kc, h, Tb)
    r.kv("1-D meat centre (spec hot spot)", one["T"]["centre"], ".3f", "C")
    rows = []
    for ny in (70, 140, 280):
        xc, yc, T, dxs, dys = model.fv_2d(q3 * prod, p.a, p.c, p.km, p.kc, h, Tb, p.w / 2, b,
                                          g["nx_meat"], g["nx_clad"], ny)
        je = int(np.searchsorted(yc, p.w / 2)) - 1
        Gw = 1.0 / (dxs[-1] / (2 * p.kc) + 1.0 / h)
        qsurf = Gw * (T[-1, :] - Tb)
        share = float(np.sum(qsurf[yc > p.w / 2] * dys[yc > p.w / 2]) / np.sum(qsurf * dys))
        rows.append([ny, T[0, 0], T[0, je], T[0, -1], share])
    r.table(["ny", "T centre", "T meat edge", "T plate edge", "margin share"], rows,
            ["d", ".3f", ".3f", ".3f", ".4f"])
    r.line("k_frame = k_clad; the side-plate groove is insulated")
    # what if the margin were cooled perfectly at the groove (fixed at T_b)?
    r.kv("fin tanh(mb) with b = 1.75 mm", math.tanh(model.fin_m(h, p.kc, 2 * (p.a + p.c)) * b),
         ".4f")
    r.save("companion/ch19/expected/we5_twod.txt")


# --------------------------------------------------------------- WE 19-6
def we6():
    p, c13, Ht, qmean, Rtot = fcommon()
    h = c13["h"]
    dT = p.P / c13["Wcp"]
    Tin = R("hrr.inlet_temperature")
    frl = ch15()["RL_model"]          # plate factor and axial shapes: one core, Ch 15
    z, cols = ch15_axial()
    zz = np.array(z) * 1e-2
    r = Report()
    rows = []
    for key in ("p100", "p67", "p50", "p33"):
        f = np.array(cols[key])
        Tb, Tw = model.axial_numeric(zz, f, Tin, dT * frl, qmean * frl, 1 / h, p.H)
        _, Tm = model.axial_numeric(zz, f, Tin, dT * frl, qmean * frl, Rtot, p.H)
        iw, im = int(np.argmax(Tw)), int(np.argmax(Tm))
        jz = int(np.argmax(f))
        rows.append([key[1:], f.max(), z[jz], Tb[jz], z[iw], Tw[iw], Tm[im],
                     float(np.mean(f[zz > 0.30])), (Tb[iw] - Tin) / (dT * frl)])
    r.table(["rods", "peak", "z peak", "T_b there", "z_w", "T_w max", "T_m max",
             "upper half", "upstream"], rows,
            ["", ".3f", ".1f", ".2f", ".1f", ".2f", ".2f", ".3f", ".3f"])
    r.line("z cm above the bottom of the fuel; water enters at z = 60;")
    r.line("'upper half' = mean power of the upper (inlet) half of the plate")
    r.line("'upstream' = share of the plate power made above z_w; s = 30 - z")
    r.save("companion/ch19/expected/we6_rods.txt")


# --------------------------------------------------------------- WE 19-7
def we7():
    p, q3, prod, h, Tb = base()
    u = R("ch19.unc_inputs")
    kox, sox = k_oxide()
    qs = q3 * prod * p.a
    t = 2 * p.a
    band = oxide_band()["cycle"]
    tox, sigox = band[1] * 1e-6, 0.0   # upper end of the one-cycle band, a bound

    def rise(qs_, t_, km, kc, h_, tox_, kox_):
        return qs_ * (t_ / 4 / km + p.c / kc + tox_ / kox_ + 1 / h_)

    x0 = dict(qs_=qs, t_=t, km=p.km, kc=p.kc, h_=h, tox_=tox, kox_=kox)
    rel = dict(qs_=u["qpp_rel"], t_=u["t_meat_rel"], km=u["k_meat_rel"], kc=u["k_clad_rel"],
               h_=u["h_rel"], kox_=u["k_ox_rel"])
    y0 = rise(**x0)
    r = Report()
    r.kv("oxide: upper end of the 1-cycle band", band[1], ".2f", "um")
    r.kv("hot-spot rise, centre - water", y0, ".3f", "K")
    rows = []
    var = 0.0
    for name in ("qs_", "t_", "km", "kc", "h_", "kox_"):
        sig = rel[name] * x0[name]
        dx = 1e-6 * x0[name]
        xp = dict(x0)
        xp[name] = x0[name] + dx
        dydx = (rise(**xp) - y0) / dx
        c = (dydx * sig) ** 2
        var += c
        rows.append([name.rstrip("_"), sig / x0[name], dydx * sig])
    r.table(["input", "rel u", "c_i u_i K"], rows, ["", ".3f", ".3f"])
    r.kv("first-order sigma of the rise", math.sqrt(var), ".3f", "K")
    xl = dict(x0)
    xl["tox_"] = band[0] * 1e-6
    r.kv("rise at the lower end (Pawel)", rise(**xl), ".3f", "K")
    xm = dict(x0)
    xm["tox_"] = oxide_band()["mixed"][0] * 1e-6
    r.kv("rise with the mixed-ref. oxide, 1 cycle", rise(**xm), ".3f", "K")
    rng = np.random.default_rng(u["seed"])
    n = u["n_mc"]
    smp = dict(qs_=qs * (1 + u["qpp_rel"] * rng.standard_normal(n)),
               t_=t * (1 + u["t_meat_rel"] * rng.standard_normal(n)),
               km=p.km * (1 + u["k_meat_rel"] * rng.standard_normal(n)),
               kc=p.kc * (1 + u["k_clad_rel"] * rng.standard_normal(n)),
               h_=h * (1 + u["h_rel"] * rng.standard_normal(n)),
               tox_=np.full(n, tox),
               kox_=kox * (1 + u["k_ox_rel"] * rng.standard_normal(n)))
    y = rise(**smp)
    r.kv("Monte Carlo mean", float(np.mean(y)), ".3f", "K")
    r.kv("Monte Carlo sigma", float(np.std(y, ddof=1)), ".3f", "K")
    r.kv("Monte Carlo 95th percentile", float(np.percentile(y, 95)), ".3f", "K")
    r.kv("samples", n, "d")
    r.save("companion/ch19/expected/we7_unc.txt")


if __name__ == "__main__":
    we1()
    we2()
    we3()
    we4()
    we5()
    we6()
    we7()
