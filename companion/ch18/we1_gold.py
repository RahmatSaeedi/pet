"""WE 18-1: thermal and epithermal flux at the in-core teaching position from
a bare and a Cd-covered Al-Au alloy foil (synthetic record A-349; eq-ch18-rate,
eq-ch06-foils). Point values and counting uncertainties; the full budget is
WE 18-10.

    python companion/ch18/we1_gold.py
"""
import math

from common import Report, i0, model, save, sigma0
import foil_record


def main() -> None:
    rep = Report()
    rec = foil_record.build()
    rep.line("Common factors of the two foils")
    fs, fd, fc = model.factors(rec.lam, rec.t_irr, rec.t_d, rec.t_c)
    rep.kv("target nuclei N_t (each foil)", rec.bare.n_t, ".5e")
    rep.kv("F_s, F_d, F_c", f"{fs:.5e}, {fd:.6f}, {fc:.6f}")
    den = rec.eps * rec.i_g * rec.bare.n_t * fs * fd * fc * rec.t_live
    rep.kv("denominator eps I_g N_t F_s F_d F_c t_l", den, ".5e", "s")
    rep.line()
    rows = []
    rates = {}
    for foil in (rec.bare, rec.cd):
        r = model.rate_from_counts(foil.counts, foil.n_t, rec.lam, rec.t_irr, rec.t_d,
                                   rec.t_c, rec.eps, rec.i_g, rec.t_live)
        rates[foil.name] = r
        rows.append([foil.name, foil.counts, r, 100 / math.sqrt(foil.counts), foil.r_true])
    rep.table(["foil", "counts C", "r 1/s", "u_cnt %", "r true 1/s"], rows,
              ["s", "d", ".5e", ".4f", ".5e"])
    rep.line()
    rb, rc = rates["bare"], rates["Cd"]
    s0, ri = sigma0("Au-197") * 1e-24, i0("Au-197") * 1e-24
    rcd = rb / rc
    phi_epi = rc / ri
    phi_th = (rb - rc) / s0
    u_rcd = math.sqrt(1 / rec.bare.counts + 1 / rec.cd.counts)
    u_th = math.sqrt(rec.bare.counts * rb ** 2 / rec.bare.counts ** 2
                     + rc ** 2 / rec.cd.counts) / (rb - rc)
    rep.line("Hogdahl convention, F_Cd = 1, thin foils (G = 1)")
    rep.kv("Cd ratio R_Cd", rcd, ".5f")
    rep.kv("thermal fraction of the bare rate 1 - 1/R_Cd", 1 - 1 / rcd, ".4f")
    rep.kv("phi_epi = r_Cd / I0", phi_epi, ".4e", "1/(cm2 s)")
    rep.kv("phi_th = (r_bare - r_Cd) / sigma0", phi_th, ".4e", "1/(cm2 s)")
    rep.kv("f = phi_th / phi_epi", phi_th / phi_epi, ".3f")
    rep.kv("wrong: r_bare / sigma0", rb / s0, ".4e", "1/(cm2 s)")
    rep.line()
    rep.line("Counting (Poisson) part of the uncertainty only")
    rep.kv("u_rel R_Cd", u_rcd * 100, ".3f", "%")
    rep.kv("u_rel phi_epi", 100 / math.sqrt(rec.cd.counts), ".3f", "%")
    rep.kv("u_rel phi_th", u_th * 100, ".3f", "%")
    rep.line()
    rep.kv("true phi_th, phi_epi of the record", f"{rec.phi_th:.4e}, {rec.phi_epi:.4e}")
    rep.kv("ratio measured/true phi_th", phi_th / rec.phi_th, ".4f")
    rep.kv("ratio measured/true phi_epi", phi_epi / rec.phi_epi, ".4f")
    save(rep, "we1_gold")


if __name__ == "__main__":
    main()
