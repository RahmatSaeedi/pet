"""WE 18-9 (A): an in-core fission chamber - why pulse counting is out of
reach, mean current, coating burnup over time, and the neutron/gamma share
in current and mean-square (Campbell) mode as the coating burns.

    python companion/ch18/we9_chamber.py
"""
import math

from common import NA, Report, data, mass_u, model, save, sigma_a, sigma_f235, t18


def main() -> None:
    rep = Report()
    fc, cg, ps = t18("fission_chamber"), t18("chamber_gamma"), t18("power_span")
    m_g = fc["u235_mass_mg"] * 1e-3
    s = model.fc_sensitivity(m_g, mass_u("U-235"), sigma_f235(), fc["eps_coating"], NA)
    phi = fc["phi_incore"]
    n = s * phi
    q_n, q_g = fc["pulse_charge_fC_fission"] * 1e-15, fc["pulse_charge_fC_gamma"] * 1e-15
    tau = fc["dead_time_s"]
    rep.line("In-core fission chamber, 1 mg U-235, phi = %.0e nv" % phi)
    rep.kv("sensitivity s", s, ".4e", "cps per nv")
    rep.kv("pulse rate n = s phi", n, ".4e", "1/s")
    rep.kv("n tau (tau = %.0e s)" % tau, n * tau, ".4e")
    x = ps["max_loss_fraction"] / (1 - ps["max_loss_fraction"])
    rep.kv("rate allowed by the loss criterion", x / tau, ".4e", "1/s")
    rep.kv("U-235 mass for that rate", fc["u235_mass_mg"] * (x / tau) / n * 1e6,
           ".3f", "ng")
    rep.kv("mean current n q", n * q_n, ".4e", "A")
    rep.line()
    sa = sigma_a("U-235")
    ng = cg["gamma_events_per_s_per_Gyh"] * cg["gamma_Gyh_incore"]
    r_cur0 = n * q_n / (ng * q_g)
    r_msv0 = n * q_n ** 2 / (ng * q_g ** 2)
    rep.line("Coating burnup and the neutron/gamma share (gamma constant)")
    rows = []
    for days in data.reg("ch18.c_group_cases")["chamber_days"]:
        left = model.coating_remaining(sa, phi, days * 86400.0)
        rows.append([days, left, n * left * q_n, r_cur0 * left, r_msv0 * left])
    rep.table(["days", "N/N0", "I_n A", "I_n/I_g", "V_n/V_g"], rows,
              [".0f", ".5f", ".4e", ".4g", ".4g"])
    t_half = math.log(2) / (sa * 1e-24 * phi) / 86400.0
    rep.kv("coating half-life at this flux", t_half, ".2f", "d")
    save(rep, "we9_chamber")


if __name__ == "__main__":
    main()
