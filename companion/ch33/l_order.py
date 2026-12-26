"""Lesson f4: layer order in a mixed neutron-gamma shield (teaching model).

Fast group: removal exponentials (they commute, so order cannot matter).
Slow group: removal-diffusion across the layers (finite differences).
Capture photons: H capture 2.2246 MeV; B-10 branch 0.937 x 0.4776 MeV
(tag b, as in we7_capture); lead capture photons are NOT modelled.
Slow-group constants of both layers: slow_constants.py."""
import math

import numpy as np

import common as C
import model_order as O
import slow_constants as SC
from common import m
from homayoun import data

RHO_PE, RHO_PB = 0.94, 11.35
PE_FRAC = {"H": 2.016 / 14.027, "C": 12.011 / 14.027 * 1.0}
# read from the data, not from l_neutron.py: other chapters have a program of that name
BR_B = float(m.xs_data()["removal33"]["b10_branch"]["value"])
E_H, E_B = 2.2246, 0.4776
T_PE, T_PB = 20.0, 5.0               # cm (tag c)
PB_SCAN = [2.5, 5.0, 10.0]


def layer_pe(boron=0.0):
    """Polyethylene (optionally with natural boron by weight) as a layer."""
    s_b10 = data.nuclear()["neutron_xs"]["nuclides"]["B-10"]["sigma_a"]["value"]
    w = {"H": PE_FRAC["H"] * (1 - boron), "C": PE_FRAC["C"] * (1 - boron)}
    if boron:
        w["B"] = boron
    c = SC.constants({k: w[k] for k in ("H", "C")}, RHO_PE)
    ab = C.reg("b10_abundance_teaching")["fraction"]
    aw_b = C.reg("boron_atomic_weight_teaching")["amu"]
    n_b10 = RHO_PE * boron * ab * m.NA / aw_b
    sa_h, sa_b = c["sig_a_H"], SC.WESTCOTT * n_b10 * s_b10 * 1e-24
    return {"name": "pe" if not boron else "bpe",
            "sig_r": m.sigma_removal(w, RHO_PE),
            "D": c["D"], "sig_a": sa_h + sa_b,
            "sa_h": sa_h, "sa_b": sa_b, "w": w}


def layer_pb(t):
    c = SC.constants({"Pb": 1.0}, RHO_PB)
    return {"name": "pb", "t": t, "sig_r": RHO_PB * m.SIGMA_R_RHO["Pb"],
            "D": c["D"], "sig_a": c["sig_a"], "sa_h": 0.0, "sa_b": 0.0}


def media():
    pe = m.Medium("pe", {"H": PE_FRAC["H"], "C": PE_FRAC["C"]}, RHO_PE)
    pb = m.Medium("lead", {"Pb": 1.0}, RHO_PB, e_min=0.10)
    return {"pe": pe, "bpe": pe, "pb": pb}


def run(order, pe, t_pe=T_PE, t_pb=T_PB, front="vacuum"):
    """order: 'pe-pb' (polyethylene first) or 'pb-pe'."""
    a = dict(pe, t=t_pe)
    b = layer_pb(t_pb)
    layers = [a, b] if order == "pe-pb" else [b, a]
    sol = O.slow_flux(layers, front=front)
    med = media()
    yields = []
    for L in layers:
        y = []
        if L["name"] != "pb":
            y.append((E_H, L["sa_h"]))
            if L["sa_b"] > 0:
                y.append((E_B, BR_B * L["sa_b"]))
        yields.append(y)
    mu_of = lambda E, i: float(med[layers[i]["name"]].mu(E))
    k_of = lambda E: float(m.air_kerma_response(E))
    esc = O.escape(layers, sol, yields, mu_of, k_of)
    fast_t = math.exp(-sum(L["sig_r"] * L["t"] for L in layers))
    cap = {}
    for i, L in enumerate(layers):
        sel = sol["lay"] == i
        cap[L["name"]] = float(np.sum(sol["slow"][sel] * sol["h"][sel])
                               * L["sig_a"])
    return {"fast": fast_t, "esc": esc, "j_back": sol["j_back"], "cap": cap,
            "layers": layers, "sol": sol}


# [start: solve]
def local_capture(order, pe, t_pe=T_PE, t_pb=T_PB):
    """Hand model: every removed neutron is captured where it is removed
    (diffusion length << thickness), one 2.2246 MeV photon per capture in
    polyethylene, none in lead; photons survive the normal path exp(-tau).
    Closed form for the polyethylene layer, see the lesson."""
    med = media()
    mu_p = float(med["pe"].mu(E_H))
    mu_b = float(med["pb"].mu(E_H))
    sr, srb = pe["sig_r"], RHO_PB * m.SIGMA_R_RHO["Pb"]
    f_in = 1.0 if order == "pe-pb" else math.exp(-srb * t_pb)
    emit = f_in * (1.0 - math.exp(-sr * t_pe))
    surv = (sr * math.exp(-mu_p * t_pe) * (1.0 - math.exp(-(sr - mu_p) * t_pe))
            / (sr - mu_p))
    pb_cut = math.exp(-mu_b * t_pb) if order == "pe-pb" else 1.0
    return {"emit": emit, "escape": f_in * surv * pb_cut, "mu_p": mu_p,
            "mu_b": mu_b, "surv": surv, "f_in": f_in, "pb_cut": pb_cut}
# [end: solve]


def fd_check():
    """Finite differences against the closed form of lesson f2 (thick slab)."""
    sr, D, sa = 0.10965, 0.300, 0.01347
    sol = O.slow_flux([{"t": 400.0, "sig_r": sr, "D": D, "sig_a": sa}], dx=0.1)
    rows = []
    for x in (10.0, 30.0, 60.0, 100.0):
        _, ex = m.removal_diffusion_plane(x, sr, D, sa)
        k = int(round(x / 0.1)) - 1
        rows.append((x, float(sol["slow"][k]), float(ex)))
    return rows


def scan(boron):
    pe = layer_pe(boron)
    rows = []
    for tb in PB_SCAN:
        a, b = run("pe-pb", pe, t_pb=tb), run("pb-pe", pe, t_pb=tb)
        ar = run("pe-pb", pe, t_pb=tb, front="reflect")
        br = run("pb-pe", pe, t_pb=tb, front="reflect")
        rows.append((tb, a["fast"], b["fast"], a["esc"]["kerma_e1"],
                     b["esc"]["kerma_e1"],
                     b["esc"]["kerma_e1"] / a["esc"]["kerma_e1"],
                     br["esc"]["kerma_e1"] / ar["esc"]["kerma_e1"],
                     a["j_back"], b["j_back"]))
    return rows


def main():
    r = C.Report()
    med = media()
    pe, bpe = layer_pe(), layer_pe(0.05)
    pbl = layer_pb(T_PB)
    r.line("Layer constants (removal, slow diffusion, slow absorption)")
    rows = [["pe", pe["sig_r"], pe["D"], pe["sig_a"]],
            ["borated pe", bpe["sig_r"], bpe["D"], bpe["sig_a"]],
            ["lead", pbl["sig_r"], pbl["D"], pbl["sig_a"]]]
    r.table(["layer", "Sigma_R 1/cm", "D cm", "Sigma_a2 1/cm"], rows,
            ["s", ".5f", ".4f", ".5f"])
    r.line()
    r.line("Photon attenuation mu (1/cm) of the layers")
    rows = [[E, float(med["pe"].mu(E)), float(med["pb"].mu(E))]
            for E in (E_B, E_H)]
    r.table(["E MeV", "pe", "lead"], rows, [".4f", ".5f", ".5f"])
    r.line()
    r.line(f"Fast neutrons, {T_PE:g} cm pe + {T_PB:g} cm lead (both orders)")
    f_pe = math.exp(-pe["sig_r"] * T_PE)
    f_pb = math.exp(-pbl["sig_r"] * T_PB)
    r.line(f"  exp(-Sigma_R t): pe {f_pe:.4f}  lead {f_pb:.4f}  "
           f"product {f_pe * f_pb:.5f}")
    r.line()
    r.line("Hand model: local capture, normal photon path (plain pe)")
    rows = []
    for o in ("pe-pb", "pb-pe"):
        h = local_capture(o, pe)
        rows.append([o, h["emit"], h["escape"]])
    r.table(["order", "photons emitted", "photons reach back"], rows,
            ["s", ".4f", ".5f"])
    r.line(f"  ratio lead-first / pe-first: {rows[1][2] / rows[0][2]:.2f}")
    h = local_capture("pe-pb", pe)
    r.line(f"  survival inside pe {h['surv']:.4f}, lead cut {h['pb_cut']:.4f},"
           f" f_in(lead first) {local_capture('pb-pe', pe)['f_in']:.4f}")
    r.line()
    r.line("Removal-diffusion, finite differences (per unit fast flux)")
    rows = []
    for nm, p in (("pe", pe), ("borated", bpe)):
        for o in ("pe-pb", "pb-pe"):
            q = run(o, p)
            e = q["esc"]
            cap_pe = sum(v for k, v in q["cap"].items() if k != "pb")
            rows.append([nm, o, e["emit"], e["normal"], e["e1"],
                         e["kerma_e1"], q["j_back"], cap_pe, q["cap"]["pb"]])
    r.table(["layer", "order", "phot", "normal", "E1", "kerma",
             "J back", "cap pe", "cap Pb"], rows,
            ["s", "s", ".3f", ".2e", ".2e", ".2e", ".2e", ".3f", ".4f"])
    r.line()
    r.line("Scan of the lead thickness (20 cm pe), kerma index of photons")
    for nm, bo in (("pe", 0.0), ("borated", 0.05)):
        r.line(f"  {nm}")
        r.table(["tPb", "fast", "idx A", "idx B", "B/A", "B/A mir",
                 "Jb A", "Jb B"],
                [[x[0], x[1], x[3], x[4], x[5], x[6], x[7], x[8]]
                 for x in scan(bo)],
                [".1f", ".3e", ".2e", ".2e", ".1f", ".1f", ".2e", ".2e"])
    r.line()
    r.line("Finite differences vs closed form, thick hydrogenous concrete")
    r.table(["x cm", "FD", "closed form"], [list(x) for x in fd_check()],
            [".0f", ".4f", ".4f"])
    r.save("companion/ch33/expected/l_order.txt")


if __name__ == "__main__":
    main()
