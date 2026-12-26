"""Section 13-u: power shift if a teaching target leaves the trap at power.

Two Chapter 11 results are read BY NAME from its printed outputs, so a change
there propagates on the next run:
  * the tellurium ABSORPTION worth, row "Te" of WE 11-3
    (companion/ch11/expected/we3_targets.txt: columns target, mass g,
    s2 cm2, drho fast, drho thermal, drho, pcm, cents);
  * the NET capsule worth (absorption + water displacement), the line
    "net sample worth (truth)" of the compensation example
    (companion/ch11/expected/we10_compensation.txt).
Removing the whole capsule (water refills the space) changes rho by -net;
removing only the tellurium (an empty capsule stays) by -absorption.
The power coefficient is the two-node teaching model of this chapter.
Final-state theorem: dP = -rho/alpha_P.
"""
from __future__ import annotations

import os

from common import HERE, P_NOM, feedback, model, thermal
from homayoun.report import Report

CH11 = os.path.join(os.path.dirname(HERE), "ch11", "expected")


def target_worth(name: str = "Te") -> tuple[float, float]:
    """(drho absolute, cents) of the named target from Ch 11's WE 11-3."""
    path = os.path.join(CH11, "we3_targets.txt")
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.split()
            if parts and parts[0] == name and len(parts) >= 8:
                return float(parts[5]), float(parts[7])
    raise KeyError(f"target {name} not found in {path}")


def ch11_line(label: str, fname: str = "we10_compensation.txt") -> float:
    """First number after the dotted label in a Ch 11 report (as printed)."""
    path = os.path.join(CH11, fname)
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(label + " ."):
                return float(line[len(label):].lstrip(" .").split()[0])
    raise KeyError(f"{label!r} not found in {path}")


# [start: solve]
def solve(name: str = "Te"):
    rho_abs, cents = target_worth(name)          # absorption only, < 0
    net = ch11_line("net sample worth (truth)") * 1e-5   # capsule, < 0
    aP = model.power_defect(P_NOM, thermal(), feedback()) / (P_NOM / 1e6)
    dP_capsule = net / aP                        # MW, whole capsule out
    dP_abs = rho_abs / aP                        # MW, tellurium only out
    return name, rho_abs, cents, net, aP, dP_capsule, dP_abs
# [end: solve]


def main():
    name, rho_abs, cents, net, aP, dP_c, dP_a = solve()
    rep = Report()
    rep.line("Removing a Chapter 11 teaching target at 10 MW (two-node model)")
    rep.kv(f"absorption worth ({name}, WE 11-3)", rho_abs * 1e5, ".2f", "pcm")
    rep.kv("  in cents (Ch 11 output)", cents, ".3f", "cents")
    rep.kv("net capsule worth (Ch 11)", net * 1e5, ".2f", "pcm")
    rep.kv("power coefficient", aP * 1e5, ".3f", "pcm/MW")
    rep.kv("shift, whole capsule out", dP_c, ".3f", "MW")
    rep.kv("shift, tellurium only out", dP_a, ".3f", "MW")
    rep.save("companion/ch13/expected/l_target.txt")


if __name__ == "__main__":
    main()
