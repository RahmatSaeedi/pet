"""Lesson sec-ch18-c-current: mean current of a pulse train, the boron-lined
ion chamber, the gamma current after shutdown and gamma compensation
(eq-ch18-current, eq-ch18-cic).

    python companion/ch18/l_current.py
"""
from common import E_C, NA, Report, data, mass_u, model, save, sigma_f235, t18


def main() -> None:
    rep = Report()
    fc = t18("fission_chamber")
    s_fc = model.fc_sensitivity(fc["u235_mass_mg"] * 1e-3, mass_u("U-235"),
                                sigma_f235(), fc["eps_coating"], NA)
    phi = fc["phi_excore_full_power"]
    n = s_fc * phi
    q = fc["pulse_charge_fC_fission"] * 1e-15
    rep.line("Mean current <I> = n q of the fission chamber at full power")
    rep.kv("pulse rate n", n, ".4e", "1/s")
    rep.kv("charge per pulse q", q, ".3e", "C")
    rep.kv("mean current", model.mean_current(n, q), ".4e", "A")
    rep.line()
    ic = t18("ion_chamber")
    w_ar = float(data.nuclear()["detector_gas"]["W_alpha_eV"]["Ar"]["value"])
    q_alpha = 1472.3e3 / w_ar * E_C          # alpha of the main B-10 branch
    rep.line("Boron-lined ion chamber (teaching sensitivity)")
    rep.kv("s_n", ic["s_neutron_A_per_nv"], ".2e", "A per nv")
    rep.kv("charge of a 1.47 MeV alpha in Ar", q_alpha, ".4e", "C")
    rep.kv("implied captures per nv (s_n/q)", ic["s_neutron_A_per_nv"] / q_alpha, ".3f")
    rep.line()
    ps = t18("power_span")
    cases = data.reg("ch18.c_group_cases")
    g_full = ic["gamma_Gyh_full_power"] * ic["s_gamma_A_per_Gyh"]
    g_after = g_full * ic["gamma_fraction_after_shutdown"]
    rep.kv("gamma current at full power", g_full, ".3e", "A")
    rep.kv("gamma current after shutdown", g_after, ".3e", "A")
    rep.kv("power fraction where I_n = I_g", g_after
           / (ic["s_neutron_A_per_nv"] * ps["phi_full_power"]), ".3e")
    rep.line("After shutdown: neutron current I_n, uncompensated reading and")
    rep.line("the reading of a compensated chamber with a compensation error")
    rep.line("(columns: apparent/true power for errors +0.02 and +0.05)")
    rows = []
    for p in cases["power_fractions"]:
        i_n = ic["s_neutron_A_per_nv"] * ps["phi_full_power"] * p
        unc = i_n + g_after
        r2 = (i_n + 0.02 * g_after) / i_n
        r5 = (i_n + 0.05 * g_after) / i_n
        rows.append([p, i_n, unc / i_n, r2, r5])
    rep.table(["P/P0", "I_n A", "uncomp", "err 0.02", "err 0.05"], rows,
              [".0e", ".3e", ".4f", ".4f", ".4f"])
    rep.line()
    # residual for a given compensation error, using model.cic_net
    rep.line("Compensated output I_n + I_g1 - kappa I_g2 at P/P0 = 1e-7")
    rows = []
    i_n = ic["s_neutron_A_per_nv"] * ps["phi_full_power"] * 1e-7
    for err in ic["compensation_errors"]:
        kappa = 1.0 - err
        rows.append([err, model.cic_net(i_n, g_after, g_after, kappa),
                     model.cic_net(i_n, g_after, g_after, kappa) / i_n])
    rep.table(["error", "I_net A", "I_net/I_n"], rows, ["+.2f", ".4e", ".4f"])
    save(rep, "l_current")


if __name__ == "__main__":
    main()
