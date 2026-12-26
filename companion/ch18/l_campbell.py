"""Lesson sec-ch18-c-campbell: Campbell's theorem (mean and variance of a
random pulse train), a Monte Carlo check, and the gamma suppression of the
mean-square-voltage mode (eq-ch18-campbell-mean, eq-ch18-campbell-var,
eq-ch18-msv).

    python companion/ch18/l_campbell.py
"""
import math

from common import NA, Report, mass_u, model, save, sigma_f235, t18


def main() -> None:
    rep = Report()
    fc = t18("fission_chamber")
    cg = t18("chamber_gamma")
    q_n = fc["pulse_charge_fC_fission"] * 1e-15
    q_g = fc["pulse_charge_fC_gamma"] * 1e-15
    tp = fc["pulse_width_s"]
    n = cg["campbell_mc_rate_cps"]
    mean, var = model.campbell_moments(n, q_n, tp)
    rep.line("Campbell's theorem, rectangular pulses (q = %.0f fC, width %.0e s)"
             % (q_n * 1e15, tp))
    rep.kv("rate n", n, ".3e", "1/s")
    rep.kv("pulses overlapping on average n t_p", n * tp, ".3f")
    rep.kv("mean current n q", mean, ".4e", "A")
    rep.kv("variance n q^2 / t_p", var, ".4e", "A^2")
    rep.kv("relative r.m.s. 1/sqrt(n t_p)", math.sqrt(var) / mean, ".4f")
    m_mc, v_mc = model.campbell_mc(n, q_n, tp, cg["campbell_mc_time_s"],
                                   cg["campbell_mc_dt_s"], cg["campbell_mc_seed"])
    rep.line("Monte Carlo check (Poisson arrivals on a %.0e s grid, %.2f s)"
             % (cg["campbell_mc_dt_s"], cg["campbell_mc_time_s"]))
    rep.kv("mean current (MC)", m_mc, ".4e", "A")
    rep.kv("variance (MC)", v_mc, ".4e", "A^2")
    rep.kv("MC/theory mean", m_mc / mean, ".4f")
    rep.kv("MC/theory variance", v_mc / var, ".4f")
    # standard error of one run, from independent repeats of the same run
    n_rep = 40
    runs = [model.campbell_mc(n, q_n, tp, cg["campbell_mc_time_s"],
                              cg["campbell_mc_dt_s"], cg["campbell_mc_seed"] + 1 + i)
            for i in range(n_rep)]
    for j, (name, ref) in enumerate((("mean", mean), ("variance", var))):
        x = [r[j] / ref for r in runs]
        m = sum(x) / n_rep
        sd = math.sqrt(sum((v - m) ** 2 for v in x) / (n_rep - 1))
        rep.kv(f"{name}: one run, standard error", sd, ".4f")
        rep.kv(f"{name}: {n_rep} runs, MC/theory", m, ".4f")
        rep.kv(f"{name}: {n_rep} runs, standard error", sd / math.sqrt(n_rep), ".4f")
    rep.kv("events in one run", n * cg["campbell_mc_time_s"], ".0f")
    rep.line()
    # gamma suppression: full power ex-core and in-core
    ic = t18("ion_chamber")
    s = model.fc_sensitivity(fc["u235_mass_mg"] * 1e-3, mass_u("U-235"),
                             sigma_f235(), fc["eps_coating"], NA)
    rep.line("Neutron/gamma share: current mode vs mean-square mode")
    rows = []
    for name, phi, gy in (("ex-core full power", fc["phi_excore_full_power"],
                           ic["gamma_Gyh_full_power"]),
                          ("in-core position", fc["phi_incore"], cg["gamma_Gyh_incore"])):
        nn = s * phi
        ng = cg["gamma_events_per_s_per_Gyh"] * gy
        r_cur = (nn * q_n) / (ng * q_g)
        r_msv = (nn * q_n ** 2) / (ng * q_g ** 2)
        rows.append([name, nn, ng, r_cur, r_msv])
    rep.table(["where", "n_n 1/s", "n_g 1/s", "I_n/I_g", "V_n/V_g"], rows,
              ["s", ".3e", ".3e", ".4g", ".4g"])
    rep.kv("gain of MSV over current q_n/q_g", q_n / q_g, ".0f")
    save(rep, "l_campbell")


if __name__ == "__main__":
    main()
