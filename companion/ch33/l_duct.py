"""Lesson g-duct / WE 33-4: albedo of a concrete wall by the book's Monte Carlo,
then the bent duct: one reflection from each of the four lit surfaces that the
detector sees, transport in the whole duct, and a check of the transport by the
integral over exactly one collision."""
import json
import math
import os

import common as C
import model_duct as D
import wall_runs as W
from common import m
from model_adv import wall_albedo
from homayoun.report import ROOT

PHOT = 2.0 * 0.9673


# [start: solve]
def albedo(E=0.511, n_hist=400000):
    return wall_albedo(m.make_medium("concrete"), E, n_hist=n_hist, n_cos=10, seed=7)


def duct():
    s, d = C.reg("duct"), W.load()["duct"]
    L1, L2, h = s["leg1_m"] * 100.0, s["leg2_m"] * 100.0, float(s["section_cm"])
    r2 = L1 ** 2 + L2 ** 2
    k = float(m.air_kerma_response(s["energy_MeV"])) * m.GY_PER_MEV_CM2_G * 3600.0
    open_air = s["source_GBq"] * 1e9 * PHOT / (4 * math.pi * r2) * k * 1e6      # uGy/h
    a_end, a_face, a_floor = (d[q]["alpha"] for q in ("end wall", "facing wall", "floor"))
    # by hand: patch h^2 seen from the source at L1 and from the detector at L2
    hand_end = r2 / L1 ** 2 * a_end * h * h / L2 ** 2
    cos0 = (h / 2) / L1
    hand_face = r2 / L1 ** 2 * cos0 * a_face * h * h / L2 ** 2
    # floor and ceiling of the corner, both together: grazing in and grazing out
    hand_floor = 2 * r2 / L1 ** 2 * cos0 * a_floor * h * h / L2 ** 2
    one = D.one_collision(m.make_medium("concrete"), s["energy_MeV"], L1, L2, h)
    tr = d["transport"]
    return {"open_uGyh": open_air, "a_floor": a_floor, "hand_floor": hand_floor,
            "hand": hand_end + hand_face + hand_floor, "floor": 2 * D.patch_ratio(a_floor, L1, L2, h, "floor"),
            "one": one, "first_places": {q: tr["first_" + q] for q in D.PLACES}, "se_first": tr["se_first"], "n": N_RUN * tr["runs"], "a_end": a_end, "a_face": a_face, "cos0": cos0, "cos_out": (h / 2) / L2,
            "hand_end": hand_end, "hand_face": hand_face,
            "end": D.patch_ratio(a_end, L1, L2, h, "end"), "face": D.patch_ratio(a_face, L1, L2, h, "facing"),
            "tot_end": d["end wall"]["total"], "tot_face": d["facing wall"]["total"],
            "mc": d["transport"]["ratio"], "se_mc": d["transport"]["se_ratio"],
            "places": {q: d["transport"][q] for q in D.PLACES},
            "first": d["transport"]["first"]}
# [end: solve]


N_RUN = 1500000                      # histories of one cached transport run (wall_runs.py)
NAMES = {"end": "end wall", "facing": "facing wall", "floor": "floor and ceiling",
         "corner": "inner corner", "leg1": "around leg 1", "leg2": "around leg 2"}


def main():
    r = C.Report()
    al = albedo()
    r.line("Dose albedo of a semi-infinite concrete wall, normal 511 keV beam")
    r.table(["cos exit", "alpha /sr"], [[c, a] for c, a in zip(al["cos_mid"], al["alpha_per_sr"])],
            [".2f", ".5f"])
    r.line(f"  total reflected response {al['R_response']:.4f}, photons {al['R_number']:.4f}")
    v = duct()
    r.line()
    r.line("Duct 30 cm, legs 3 m and 4 m, 1 GBq of F-18; ratio to the open air at 5 m")
    r.line(f"open air at 5 m: {v['open_uGyh']:.4g} uGy/h")
    r.line(f"end wall:    in square on, out at cos {v['cos_out']:.4f}: alpha {v['a_end']:.5f} /sr")
    r.line(f"facing wall: in at cos {v['cos0']:.4f}, out square on:   alpha {v['a_face']:.5f} /sr")
    r.line(f"floor:       in at cos {v['cos0']:.4f}, out at cos {v['cos_out']:.4f}, turned 90 deg:")
    r.line(f"             alpha {v['a_floor']:.5f} /sr")
    r.line(f"whole returned response: square on {v['tot_end']:.4f}, grazing {v['tot_face']:.4f}")
    tot = v["end"] + v["face"] + v["floor"]
    r.table(["way", "ratio", "uGy/h"],
            [["end wall, by hand", v["hand_end"], v["hand_end"] * v["open_uGyh"]],
             ["facing wall, by hand", v["hand_face"], v["hand_face"] * v["open_uGyh"]],
             ["floor and ceiling, by hand", v["hand_floor"], v["hand_floor"] * v["open_uGyh"]],
             ["four surfaces, by hand", v["hand"], v["hand"] * v["open_uGyh"]],
             ["end wall, integral", v["end"], v["end"] * v["open_uGyh"]],
             ["facing wall, integral", v["face"], v["face"] * v["open_uGyh"]],
             ["floor and ceiling, integral", v["floor"], v["floor"] * v["open_uGyh"]],
             ["four surfaces, integral", tot, tot * v["open_uGyh"]],
             ["transport, everything", v["mc"], v["mc"] * v["open_uGyh"]]], ["s", ".3e", ".3e"])
    r.line(f"transport / four surfaces: {v['mc'] / v['hand']:.2f} (by hand), {v['mc'] / tot:.2f} (integral); "
           f"rel se {v['se_mc'] / v['mc']:.1%}")
    r.line()
    r.line("Check: exactly one collision, by integral and in the transport run")
    one = v["one"]
    r.table(["place of the collision", "integral", "transport", "all colls, share"],
            [[NAMES[q], one[q], v["first_places"][q], v["places"][q] / v["mc"]] for q in D.PLACES]
            + [["sum", sum(one.values()), v["first"], 1.0]], ["s", ".3e", ".3e", ".1%"])
    r.line(f"rel se of the transport sum {v['se_first'] / v['first']:.1%}")
    r.save("companion/ch33/expected/l_duct.txt")
    out = {"n_hist": 400000, "energy_MeV": 0.511,
           "cos_mid": [float(x) for x in al["cos_mid"]],
           "alpha_per_sr": [float(x) for x in al["alpha_per_sr"]],
           "R_response": float(al["R_response"]),
           "R_number": float(al["R_number"])}
    with open(os.path.join(ROOT, "companion", "ch33", "expected",
                           "albedo.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
