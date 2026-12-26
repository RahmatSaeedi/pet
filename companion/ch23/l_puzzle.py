"""Lesson sec-ch23-g-chain: the two capsules of the chapter's opening. Both
temperature chains with rounded inputs, as the reader builds them by hand,
beside the program's chains; and the part of the difference that comes from
the gas in the pores of the pellet instead of the gas in the gap.

    python companion/ch23/l_puzzle.py
"""
import contextlib
import io
import math

from common import Report, save, write_csv
import capsule
from l_source import sources


def mixed(src: dict) -> dict:
    """Argon in the gap, helium in the pores of the pellet."""
    c = capsule.chain("TeO2", src=src, gas="Ar")
    t_c = capsule.centre_from_kirchhoff(lambda t: capsule.oxide_kappa("TeO2", t, "He"), c["t_s"], c["f_c"] * c["q1"])
    return {"t_s": c["t_s"], "t_c": t_c}


def main() -> None:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    rep = Report()
    he, ar = (capsule.chain("TeO2", src=src, gas=g) for g in ("He", "Ar"))
    rep.line("The two capsules of the opening (program)")
    rows = []
    for c in (he, ar):
        rows.append([c["gas"], c["t_wo"], c["t_wi"], c["t_s"], c["t_c"], c["gap"]["h"],
                     c["gap"]["k_g"], c["gap"]["g"] * 1e6, c["k_t_avg"]])
    rep.table(["gas", "wall out", "wall in", "surface", "centre", "h_gap", "k_g", "g um", "kappa mean"], rows,
              ["", ".1f", ".1f", ".1f", ".1f", ".0f", ".4f", ".2f", ".3f"])
    rep.kv("centre: Ar - He", ar["t_c"] - he["t_c"], ".1f", "K")
    m = mixed(src)
    rep.kv("surface: Ar - He", ar["t_s"] - he["t_s"], ".1f", "K")
    rep.kv("Ar in the gap, He in the pores: centre", m["t_c"], ".1f", "C")
    rep.kv("part of the pores", ar["t_c"] - m["t_c"], ".1f", "K")
    rep.line()
    rep.line("By hand, rounded inputs")
    q1, q1w, r, ro = round(he["q1"], -1), round(he["q1_w"], -1), he["r_t"], he["r_o"]
    rep.kv("q' target, wall", f"{q1:.0f}, {q1w:.0f}", "", "W/m")
    rep.kv("source shape factor f_c", he["f_c"], ".2f")
    for c in (he, ar):
        film = (q1 + q1w) / (2 * math.pi * ro * round(c["h"], -2))
        gap = q1 / (2 * math.pi * r * round(c["gap"]["h"], -1))
        pel = round(c["f_c"], 2) * q1 / (4 * math.pi * round(c["k_t_avg"], 2))
        rep.line(f"{c['gas']}: film {film:.1f}, gap {gap:.1f}, pellet {pel:.1f}, centre "
                 f"{40 + film + 0.2 + gap + pel:.0f} C")
    rep.line()
    rep.line("The argon chain, every input at its own temperature")
    rep.kv("Ar gap: wall side, target side, mean", f"{ar['t_wi']:.1f}, {ar['t_s']:.1f}, "
           f"{0.5 * (ar['t_wi'] + ar['t_s']):.1f}", "", "C")
    rep.kv("Ar gap: k_g, jump distance g", f"{ar['gap']['k_g']:.4f} W/(m K), {ar['gap']['g'] * 1e6:.2f} um")
    rep.kv("Ar gap: h_gas + h_rad", f"{ar['gap']['h_gas']:.0f} + {ar['gap']['h_rad']:.2f}",
           "", "W/(m2 K)")
    rep.kv("Ar radiation share of the gap", ar["gap"]["h_rad"] / ar["gap"]["h"], ".4f")
    rep.kv("He radiation share of the gap", he["gap"]["h_rad"] / he["gap"]["h"], ".5f")
    k20 = capsule.oxide_kappa("TeO2", 20.0, "Ar")
    rep.kv("pressed TeO2, Ar in the pores, at 20 C", k20, ".3f", "W/(m K)")
    ks, kc = capsule.oxide_kappa("TeO2", ar["t_s"], "Ar"), capsule.oxide_kappa("TeO2", ar["t_c"], "Ar")
    rep.kv("same at T_s and at T_c of the Ar capsule", f"{ks:.3f}, {kc:.3f}", "", "W/(m K)")
    rep.kv("mean of the two ends", 0.5 * (ks + kc), ".3f", "W/(m K)")
    rep.kv("mean kappa of the chain (Kirchhoff)", ar["k_t_avg"], ".3f", "W/(m K)")
    ks, kc = capsule.oxide_kappa("TeO2", he["t_s"]), capsule.oxide_kappa("TeO2", he["t_c"])
    rep.kv("He capsule: kappa at T_s, T_c, mean of ends", f"{ks:.3f}, {kc:.3f}, {0.5 * (ks + kc):.3f}", "", "W/(m K)")
    import l_screening
    parts = {}
    for g in ("He", "Ar"):
        s = l_screening.sensitivities("TeO2", src, g)
        parts[g] = {i: s["S"][i]["t_c"] * s["u"][i] for i in s["S"] if i != "tb"}
        rep.kv(f"{g}: S_i u_i for q, hgap, h, kappa",
               ", ".join(f"{parts[g][i]:.1f}" for i in ("q", "hgap", "h", "kappa")), "", "K")
        rep.kv(f"{g}: u_T centre", s["uT"]["t_c"], ".1f", "K")
    rep.line("Difference Ar - He: heating, powder and water shared (correlated),")
    rep.line("the two gap conductances independent")
    d = {i: parts["Ar"][i] - parts["He"][i] for i in ("q", "h", "kappa")}
    rep.kv("shared parts of the difference: q, h, kappa", ", ".join(f"{d[i]:.1f}" for i in ("q", "h", "kappa")),
           "", "K")
    u_d = math.sqrt(sum(v * v for v in d.values()) + parts["He"]["hgap"] ** 2 + parts["Ar"]["hgap"] ** 2)
    rep.kv("u of the difference (1 sd)", u_d, ".1f", "K")
    save(rep, "l_puzzle")
    rows = []
    for i, k in enumerate(("t_b", "t_wo", "t_wi", "t_s", "t_c")):
        rows.append([i, he[k], ar[k]])
    write_csv("chain", ["i", "He", "Ar"], rows)


if __name__ == "__main__":
    main()
