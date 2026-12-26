"""WE 33-3: fast neutrons through 100 cm of concrete, hydrogen content varied."""
import common as C
import l_neutron as N


# [start: solve]
def solve():
    return N.removal_scan()
# [end: solve]


def main():
    r = C.Report()
    h, sw = N.water_check()
    r.line(f"hydrogen from water: {h:.4f} cm2/g (water check {sw:.4f} /cm)")
    r.table(["H wt", "Sigma_R /cm", "fast transmission", "TVL cm"],
            [list(x) for x in solve()], [".4f", ".5f", ".3e", ".1f"])
    sig0, t0, ratio, err = N.dry_and_error()
    r.line()
    r.line("Dry limit (H = 0, other elements rescaled to 1, as every row):")
    r.line(f"  Sigma_R {sig0:.6f} /cm, transmission {t0:.4e}, "
           f"{ratio:.1f} x the 2.2 wt % row")
    r.line("(Sigma_R/rho)_H changed by 10 % at 2.2 wt % (base: the 2.2 row):")
    for lab, tt, d in err:
        r.line(f"  {lab}: transmission {tt:.3e} ({d:+.1%})")
    s_o, t_o, f_o = N.ordinary()
    r.line(f"Portland concrete of PNNL-15870 (H 1.0 %): {s_o:.4f} /cm, transmission")
    r.line(f"  {t_o:.2e}, {f_o:.1f} x the concrete with 2.21 % hydrogen")
    w, rho_d, s_d, f_d = N.drying()
    r.line("One wall that dries from 2.21 to 0.5 % hydrogen (mass and density fall):")
    r.line(f"  water lost {w:.2f} g/cm3, density {rho_d:.2f}, Sigma_R {s_d:.4f} /cm, flux {f_d:.0f} x")
    rows, (w_o, w_a), _ = N.anl_comparison()
    r.line()
    r.line("Second compilation (ANL-6000, Chapter 24 tag b), cm2/g:")
    r.table(["element", "ANL-6000", "this chapter", "ANL/this-1"],
            [list(x) for x in rows], ["s", ".5f", ".5f", "+.1%"])
    r.line(f"  water Sigma_R /cm: this chapter {w_o:.5f}, ANL-6000 {w_a:.5f}")
    r.line(f"  ANL/this-1 = {w_a / w_o - 1:+.1%}")
    r.save("companion/ch33/expected/we3_removal.txt")


if __name__ == "__main__":
    main()
