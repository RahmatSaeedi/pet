"""WE 45-4: anchorage of the generic skid; two layouts."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

G = c.G
S = c.R("skid")
A = c.R("anchors")
W = S["mass_kg"] * G / 1e3
fa = np.load(c.CACHE + "/_fa.npy")
ah = float(np.max(np.abs(fa[S["floor_index"] - 1]))) / G
# [start: solve]
r = Report()
r.line("layout        h_cg  anchors x  T kN   V kN   T/Tn   V/Vn   linear")
out = {}
cases = (("as given", S["h_cg_m"], S["anchor_x_m"]),
         ("CG lowered", 0.8, S["anchor_x_m"]),
         ("wider anchors", S["h_cg_m"], 1.5))
for nm, hc, ax in cases:
    q = m.anchor_loads(W, ah, S["vert_over_horiz"] * ah, hc,
                       S["width_m"], S["depth_m"], ax, S["anchor_y_m"])
    lin = m.interaction_linear(q["T"], A["T_n_kN"], q["V"], A["V_n_kN"])
    out[nm] = (q, lin)
    tr_ = q['T'] / A['T_n_kN']
    vr_ = q['V'] / A['V_n_kN']
    r.line(f"{nm:<13} {hc:5.2f} {ax:9.2f} {q['T']:6.3f} {q['V']:6.3f}"
           f" {tr_:6.3f} {vr_:6.3f} {lin:8.3f}")
r.line()
q0 = out["as given"][0]
r.kv("weight W", W, ".3f", "kN")
r.kv("acceleration used (floor 2 ZPA)", ah, ".4f", "g")
r.kv("sliding resistance mu (W - Fv) without anchors",
     S["mu_friction"] * q0["Wv"], ".3f", "kN")
r.kv("horizontal force F", q0["F"], ".3f", "kN")
r.kv("anchors needed in shear to carry F - friction",
     (q0["F"] - S["mu_friction"] * q0["Wv"]) / A["V_n_kN"], ".3f")
r.kv("T lowered CG / as given", out["CG lowered"][0]["T"] / q0["T"], ".4f")
r.kv("T wider anchors / as given",
     out["wider anchors"][0]["T"] / q0["T"], ".4f")
# [end: solve]
r.save(c.out("we4"))
c.publish(we4_T=q0["T"], we4_V=q0["V"], we4_lin=out["as given"][1], we4_T_low=out["CG lowered"][0]["T"], we4_T_wide=out["wider anchors"][0]["T"],
          we4_friction=S["mu_friction"] * q0["Wv"], we4_F=q0["F"], we4_ratio_low=out["CG lowered"][0]["T"] / q0["T"])
