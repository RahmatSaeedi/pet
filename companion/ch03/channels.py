"""Lessons of section h (reaction channels): what each channel does to
(Z, N), its Q-value on campus examples, the Coulomb barrier that the
outgoing charged particle must cross, and the energy of one binary
fission split computed from masses (concept only).

Output: expected/channels.txt
"""
from __future__ import annotations

import common
from common import data, model, Report, R

R0 = data.reg("nuclear_models.r0_charge_fm")
EXAMPLES = [
    ("(n,g)", R("Cu-63", "n", ["g"], "Cu-64")),
    ("(n,g)", R("Mo-98", "n", ["g"], "Mo-99")),
    ("(n,g)", R("Lu-176", "n", ["g"], "Lu-177")),
    ("(n,g)", R("Yb-176", "n", ["g"], "Yb-177")),
    ("(n,g)", R("Te-130", "n", ["g"], "Te-131")),
    ("(n,p)", R("Zn-64", "n", ["p"], "Cu-64")),
    ("(n,p)", R("Ni-58", "n", ["p"], "Co-58")),
    ("(n,a)", R("Li-6", "n", ["a"], "H-3")),
    ("(p,n)", R("O-18", "p", ["n"], "F-18")),
    ("(p,2n)", R("Zn-68", "p", ["n", "n"], "Ga-67")),
    ("(p,a)", R("N-14", "p", ["a"], "C-11")),
    ("(p,a)", R("O-16", "p", ["a"], "N-13")),
    ("(d,n)", R("N-14", "d", ["n"], "O-15")),
    ("(d,2n)", R("Y-89", "d", ["n", "n"], "Zr-89")),
]


# [start: solve]
def shift(rx: model.Reaction) -> tuple[int, int]:
    """(dZ, dN) from target to product."""
    zt, at = model.za(rx.target)
    zp, ap = model.za(rx.product)
    return zp - zt, (ap - zp) - (at - zt)


def exit_barrier(rx: model.Reaction) -> float:
    """Coulomb barrier (CM, MeV) seen by the first charged ejectile
    leaving the product nucleus; 0 for neutrons and gammas."""
    for e in rx.ejectiles:
        if e in ("p", "d", "t", "h", "a"):
            z1, a1 = model.za(e)
            z2, a2 = model.za(rx.product)
            return model.coulomb_barrier(z1, a1, z2, a2, R0)
    return 0.0


def fission_q(split: list[str]) -> float:
    """Q of n + U-235 -> split (fragments and neutrons), MeV."""
    return model.q_value(["U-235", "n"], split)
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Reaction channels on campus examples")
    r.line("(dZ, dN): change from target to product; exit barrier: CM")
    r.line(f"Coulomb barrier of the charged ejectile, r0 = {R0} fm")
    r.line()
    rows = []
    for ch, rx in EXAMPLES:
        dz, dn = shift(rx)
        z, a = model.za(rx.product)
        rows.append([ch, rx.label(), f"{dz:+d},{dn:+d}", rx.q(),
                     model.reaction_threshold(rx), exit_barrier(rx),
                     model.beta_side(z, a) if a > 4 else "-"])
    r.table(["type", "reaction", "dZ,dN", "Q MeV", "T_th", "exit V_C",
             "product side"], rows,
            ["s", "s", "s", "+.3f", ".3f", ".2f", "s"])
    r.line()
    r.line("(n,g) Q equals the neutron separation energy of the product")
    for ch, rx in EXAMPLES[:5]:
        sn = model.separation_energy("n", rx.target)
        r.kv(f"S_n({rx.product})", sn, ".4f", "MeV")
    r.line()
    split = ["Rb-93", "Cs-141", "n", "n"]
    q = fission_q(split)
    r.line("One binary split of n + U-235 (masses only; no yields):")
    r.kv("n + U-235 -> Rb-93 + Cs-141 + 2n, Q", q, ".2f", "MeV")
    r.kv("Q per nucleon of the system", q / 236, ".3f", "MeV")
    for frag in ("Rb-93", "Cs-141"):
        z, a = model.za(frag)
        r.kv(f"side of {frag}", model.beta_side(z, a))
    r.save("companion/ch03/expected/channels.txt")


if __name__ == "__main__":
    main()
