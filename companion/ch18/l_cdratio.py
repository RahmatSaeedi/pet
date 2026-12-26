"""Lesson sec-ch18-e-cdratio: the Cd ratio in practice. Westcott constants
(W', s0), the Westcott form of the Cd ratio and its inverse (eq-ch18-cd-westcott,
eq-ch18-index), the link index <-> Hogdahl f (eq-ch18-idx-f), the two thermal
fluxes phi_th (Hogdahl) and phi_W (Westcott) from one gold pair, the F_Cd
sensitivity and the magnification R/(R-1) at the four teaching positions.

    python companion/ch18/l_cdratio.py
"""
import math

from common import E0, ECD, Report, g_w, i0, model, position, save, sigma0, t18
import foil_record

MON = ["Au-197", "Co-59", "Mn-55", "In-115"]


def main() -> None:
    rep = Report()
    w = model.westcott_w(E0, ECD)
    c_tail = 2 * math.sqrt(E0 / ECD)
    rep.line(f"E0 = {E0} eV, E_Cd = {ECD} eV (convention of the data tables)")
    rep.kv("2 sqrt(E0/E_Cd)", c_tail, ".5f")
    rep.kv("W' = (4/sqrt(pi)) sqrt(E0/E_Cd)", w, ".5f")
    rows = []
    for m in MON:
        s0v = model.s0_value(i0(m), sigma0(m), E0, ECD)
        rows.append([m, sigma0(m), i0(m), i0(m) / sigma0(m), g_w(m), s0v])
    rep.table(["monitor", "sigma0 b", "I0 b", "Q0", "g", "s0"], rows,
              ["s", ".2f", ".1f", ".3f", ".3f", ".3f"])
    rep.line()

    rec = foil_record.build()
    rcd_au = rec.bare.counts / rec.cd.counts      # same foils, same factors
    cdp = t18("cd_pair")
    rcd = {"Au-197": rcd_au, "Co-59": cdp["rcd_co"]}
    phi_th, f_true = position("in-core")
    idx_true = (math.sqrt(math.pi) / 2) / (f_true + c_tail)
    rep.line("In-core position: R_Cd of the gold pair (record) and of cobalt")
    out = []
    for m, r in rcd.items():
        s0v = model.s0_value(i0(m), sigma0(m), E0, ECD)
        f_h = (r - 1) * i0(m) / sigma0(m)
        idx = model.index_from_rcd(r, g_w(m), s0v, w)
        out.append([m, r, f_h, idx, r / (r - 1)])
    rep.table(["monitor", "R_Cd", "f Hogdahl", "index W", "R/(R-1)"], out,
              ["s", ".5f", ".3f", ".5f", ".3f"])
    rep.kv("index expected from f = 5.4 (eq-ch18-idx-f)", idx_true, ".5f")
    for m, row in zip(rcd, out):
        rep.kv(f"{m[:2]}: eq-ch18-idx-f with its own f", (math.sqrt(math.pi) / 2)
               / (row[2] + c_tail), ".5f")
        rep.kv(f"{m[:2]}: index / that value (= g)", row[3] / ((math.sqrt(math.pi) / 2)
               / (row[2] + c_tail)), ".5f")
    rep.line()

    # two thermal fluxes from the bare gold rate
    rb = model.rate_from_counts(rec.bare.counts, rec.bare.n_t, rec.lam, rec.t_irr,
                                rec.t_d, rec.t_c, rec.eps, rec.i_g, rec.t_live)
    s0a = model.s0_value(i0("Au-197"), sigma0("Au-197"), E0, ECD)
    idx_au = out[0][3]
    phi_epi = rb / (rcd_au * i0("Au-197") * 1e-24)
    phi_h = (rb - rb / rcd_au) / (sigma0("Au-197") * 1e-24)
    phi_w = rb / (sigma0("Au-197") * 1e-24 * (g_w("Au-197") + idx_au * s0a))
    rep.line("Two thermal fluxes from the same gold pair")
    rep.kv("bare rate r_bare", rb, ".5e", "1/s")
    rep.kv("phi_epi = r_bare/(R_Cd I0)", phi_epi, ".4e", "1/(cm2 s)")
    rep.kv("phi_th (Hogdahl, sub-Cd n v0)", phi_h, ".4e", "1/(cm2 s)")
    rep.kv("phi_W (Westcott, all n v0)", phi_w, ".4e", "1/(cm2 s)")
    idx1 = model.index_from_rcd(rcd_au, 1.0, s0a, w)
    phi_w1 = rb / (sigma0("Au-197") * 1e-24 * (1.0 + idx1 * s0a))
    rep.kv("phi_W with g set to 1", phi_w1, ".4e", "1/(cm2 s)")
    rep.kv("phi_W - phi_th", phi_w - phi_h, ".4e", "1/(cm2 s)")
    rep.kv("2 sqrt(E0/E_Cd) phi_epi", c_tail * phi_epi, ".4e", "1/(cm2 s)")
    rep.line()

    rep.line("Sensitivity to the Cd transmission factor F_Cd (Hogdahl f)")
    srows = []
    for fcd in (1.00, 0.99, 0.98, 0.96):
        fa = (fcd * rcd_au - 1) * i0("Au-197") / sigma0("Au-197")
        fc = (fcd * cdp["rcd_co"] - 1) * i0("Co-59") / sigma0("Co-59")
        srows.append([fcd, fa, fc])
    rep.table(["F_Cd", "f from Au", "f from Co"], srows, [".2f", ".3f", ".3f"])
    rep.line()

    rep.line("Hogdahl R_Cd and magnification R/(R-1) at the teaching positions")
    prow = []
    for pos in ("flux trap", "in-core", "graphite reflector", "pneumatic"):
        _, f = position(pos)
        r_au = 1 + f * sigma0("Au-197") / i0("Au-197")
        r_co = 1 + f * sigma0("Co-59") / i0("Co-59")
        prow.append([pos, f, r_au, r_au / (r_au - 1), r_co, r_co / (r_co - 1)])
    rep.table(["position", "f", "R Au", "mag Au", "R Co", "mag Co"], prow,
              ["s", ".1f", ".3f", ".3f", ".2f", ".3f"])
    save(rep, "l_cdratio")


if __name__ == "__main__":
    main()
