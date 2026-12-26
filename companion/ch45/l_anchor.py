"""Lessons i-anchor: loads on the anchors of a generic skid, two bearing models, interaction."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

G = c.G
S = c.R("skid")
A = c.R("anchors")
W = S["mass_kg"] * G / 1e3
B, Dp, hc, ax, ay = S["width_m"], S["depth_m"], S["h_cg_m"], S["anchor_x_m"], S["anchor_y_m"]
fa = np.load(c.CACHE + "/_fa.npy")
zpa2 = float(np.max(np.abs(fa[S["floor_index"] - 1]))) / G
r = Report()
r.kv("weight W = m g", W, ".3f", "kN")
r.kv("floor 2 peak acceleration (rigid skid)", zpa2, ".4f", "g")
r.kv("vertical = 0.5 x horizontal", S["vert_over_horiz"] * zpa2, ".4f", "g")
r.line()


def loads(ah, av=None, model="A"):
    av = S["vert_over_horiz"] * ah if av is None else av
    if model == "A":
        return m.anchor_loads(W, ah, av, hc, B, Dp, ax, ay)
    Wv = W * (1 - av)
    F = W * ah
    Mot = F * hc
    Tfar = max(0.0, (Mot / ax - Wv / 2.0) / 2.0)
    return dict(F=F, Wv=Wv, Mot=Mot, T=Tfar, V=F / 4.0, T_tot=2 * Tfar)


L = loads(zpa2)
r.line("model A: rigid plate bears on the concrete; rotation about its edge")
for k_, lab in (("F", "horizontal inertia force F"), ("Wv", "weight less upward vertical"), ("Mot", "overturning moment F h"),
                ("Mres", "restoring moment Wv B/2"), ("lever", "lever to the far anchor row"),
                ("T_tot", "total tension"), ("T", "tension per far anchor"), ("V", "shear per anchor")):
    r.kv(lab, L[k_], ".3f", "kN" if k_ not in ("Mot", "Mres", "lever") else ("m" if k_ == "lever" else "kN m"))
Lb = loads(zpa2, model="B")
r.line()
r.line("model B: anchors alone carry tension and compression")
r.kv("tension per far anchor", Lb["T"], ".3f", "kN")
r.kv("model B / model A", Lb["T"] / L["T"], ".4f")
# onset of uplift: Mot = Mres -> ah h = (1 - av) B/2 with av = 0.5 ah
ah_up = (B / 2.0) / (hc + S["vert_over_horiz"] * B / 2.0)
ah_sl = S["mu_friction"] / (1.0 + S["mu_friction"] * S["vert_over_horiz"])
r.kv("acceleration at onset of uplift", ah_up, ".4f", "g")
r.kv("acceleration at onset of sliding (no anchors)", ah_sl, ".4f", "g")
r.line()
r.line("sweep of the horizontal acceleration (rigid skid, model A)")
r.line("  a_h g    T kN   V kN   T/Tn   V/Vn   linear   ellipse")
sw = []
for ah in (0.2, 0.4, 0.6, 0.9, 1.2, 1.6, 2.0, 3.0):
    q = loads(ah)
    tn, vn = A["T_n_kN"], A["V_n_kN"]
    lin, ell = m.interaction_linear(q["T"], tn, q["V"], vn), m.interaction_ellipse(q["T"], tn, q["V"], vn)
    sw.append((ah, q["T"], q["V"], lin, ell))
    r.line(f"{ah:7.2f} {q['T']:7.3f} {q['V']:6.3f} {q['T']/tn:7.3f} {q['V']/vn:6.3f} {lin:8.3f} {ell:9.3f}")
r.line()
fisrs = float(np.max(np.abs(c.isrs(fa[1], c.R("ground_motion")["dt_s"], [8.0], 0.03)))) / G
q8 = loads(fisrs)
r.kv("flexible skid, 8 Hz: floor-2 spectrum at 8 Hz", fisrs, ".4f", "g")
r.kv("T per far anchor", q8["T"], ".3f", "kN")
r.kv("V per anchor", q8["V"], ".3f", "kN")
r.kv("linear interaction", m.interaction_linear(q8["T"], A["T_n_kN"], q8["V"], A["V_n_kN"]), ".4f")
r.kv("ellipse interaction", m.interaction_ellipse(q8["T"], A["T_n_kN"], q8["V"], A["V_n_kN"]), ".4f")
r.kv("T ratio flexible / rigid", q8["T"] / L["T"], ".4f")
FL = c.R("floor")
scl = [1 - FL["broaden_frac"], 1 - FL["broaden_frac"] / 2, 1.0, 1 + FL["broaden_frac"] / 2, 1 + FL["broaden_frac"]]
t_, a_, dt_ = c.motion()
fb = max(float(c.isrs(c.floor_acc(a_, dt_, sc)[S["floor_index"] - 1], dt_, [8.0], 0.03)[0]) for sc in scl) / G
qb = loads(fb)
r.line()
r.line("same skid, broadened floor spectrum (frequencies +-15 percent, envelope)")
r.kv("broadened floor-2 spectrum at 8 Hz", fb, ".4f", "g")
r.kv("T per far anchor", qb["T"], ".3f", "kN")
r.kv("V per anchor", qb["V"], ".3f", "kN")
r.kv("linear interaction", m.interaction_linear(qb["T"], A["T_n_kN"], qb["V"], A["V_n_kN"]), ".4f")
r.kv("ellipse interaction", m.interaction_ellipse(qb["T"], A["T_n_kN"], qb["V"], A["V_n_kN"]), ".4f")
r.line()
r.line("skid frequency sweep: floor-2 spectrum (3 percent), model A")
r.line("  f Hz   a_h g    a_v g   T kN   V kN   I_lin  valid (a_v < 1)")
for fs in (5.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0):
    ah_s = float(c.isrs(fa[S["floor_index"] - 1], c.R("ground_motion")["dt_s"], [fs], 0.03)[0]) / G
    qs = loads(ah_s)
    r.line(f"{fs:6.1f} {ah_s:7.4f} {S['vert_over_horiz']*ah_s:7.4f} {qs['T']:7.3f} {qs['V']:6.3f} "
           f"{m.interaction_linear(qs['T'], A['T_n_kN'], qs['V'], A['V_n_kN']):7.3f}  {'yes' if S['vert_over_horiz']*ah_s < 1 else 'NO'}")


def _root(fn, lo, hi):
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if fn(mid) > 1.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def _chk(kind):
    def fn(ah):
        q = loads(ah)
        f = m.interaction_linear if kind == "lin" else m.interaction_ellipse
        return f(q["T"], A["T_n_kN"], q["V"], A["V_n_kN"])
    return fn


a_lin = _root(_chk("lin"), 0.6, 2.0)
a_ell = _root(_chk("ell"), 0.6, 2.0)
r.line()
r.line("horizontal acceleration at which each rule reaches 1 (rigid skid, model A)")
r.kv("linear rule", a_lin, ".4f", "g")
r.kv("ellipse rule", a_ell, ".4f", "g")
r.kv("tension alone reaches 1", A["T_n_kN"] / (W / (2 * (B + ax) / 2) * (hc + B / 4)) + ah_up, ".4f", "g")
r.kv("shear alone reaches 1", A["V_n_kN"] * 4 / W, ".4f", "g")
r.line()
r.line("hierarchy of failure modes: steel first only if concrete is stronger")
Ts = A["T_n_kN"]
for Tc in (Ts * A["concrete_over_steel"], Ts, 0.7 * Ts):
    mode = "steel yields (ductile)" if Ts < Tc else ("both together" if Ts == Tc else "concrete breaks (brittle)")
    r.line(f" steel {Ts:4.1f} concrete {Tc:4.1f} kN, governs {min(Ts, Tc):4.1f}: {mode}")
r.save(c.out("l_anchor"))
c.publish(anc_W=W, anc_zpa2=zpa2, anc_T_A=L["T"], anc_V=L["V"], anc_T_B=Lb["T"], anc_B_over_A=Lb["T"] / L["T"], anc_ah_up=ah_up, anc_ah_sl=ah_sl,
          anc_lin_rigid=m.interaction_linear(L["T"], A["T_n_kN"], L["V"], A["V_n_kN"]), anc_ell_rigid=m.interaction_ellipse(L["T"], A["T_n_kN"], L["V"], A["V_n_kN"]),
          anc_isrs8=fisrs, anc_T_flex=q8["T"], anc_V_flex=q8["V"], anc_lin_flex=m.interaction_linear(q8["T"], A["T_n_kN"], q8["V"], A["V_n_kN"]),
          anc_Mot=L["Mot"], anc_Mres=L["Mres"], anc_Ttot=L["T_tot"], anc_T_ratio_flex=q8["T"] / L["T"])
