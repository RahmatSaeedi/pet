"""Lesson sec-ch18-c-ranges: how many decades of flux a research reactor
spans, and where a BF3 pulse counter and a boron-lined ion chamber stop
(eq-ch18-decades). WE 18-8 (we8_ranges.py) adds the other modes.

    python companion/ch18/l_ranges.py
"""
import math

from common import K_B_J, Report, model, save, sigma_a, t18


def bf3_sensitivity() -> tuple[float, float]:
    """cps per nv of the teaching BF3 tube, side-on parallel beam:
    beam-averaged intrinsic efficiency times the projected area d L."""
    g = t18("gas_tubes")
    n_mol = model.gas_density(g["bf3_pressure_kPa"] * 1e3, g["temperature_K"], K_B_J)
    n_b10 = n_mol * g["b10_fraction"]
    eps = model.tube_efficiency_beam(n_b10, sigma_a("B-10"), g["diameter_cm"])
    return eps * g["diameter_cm"] * g["active_length_cm"], eps


def pulse_window(s: float, tau: float, ps: dict) -> tuple[float, float]:
    """Flux range of a pulse counter: from min_rate_cps to the rate where the
    non-paralyzable loss n tau/(1 + n tau) reaches max_loss_fraction."""
    x = ps["max_loss_fraction"] / (1.0 - ps["max_loss_fraction"])   # n tau
    return ps["min_rate_cps"] / s, x / tau / s


def main() -> None:
    rep = Report()
    ps = t18("power_span")
    lo, hi = ps["phi_source_level"], ps["phi_full_power"]
    rep.line("Flux at the ex-core detector place (teaching values)")
    rep.kv("source level", lo, ".3g", "nv")
    rep.kv("full power", hi, ".3g", "nv")
    rep.kv("decades log10(hi/lo)", math.log10(hi / lo), ".3f")
    rep.line()
    s, eps = bf3_sensitivity()
    tau = ps["bf3_dead_time_s"]
    f1, f2 = pulse_window(s, tau, ps)
    rep.line("BF3 pulse counter")
    rep.kv("beam-averaged efficiency", eps, ".4f")
    rep.kv("sensitivity s = eps d L", s, ".3f", "cps per nv")
    rep.kv("count rate at source level", s * lo, ".1f", "cps")
    rep.kv("n tau at the loss limit", ps["max_loss_fraction"]
           / (1 - ps["max_loss_fraction"]), ".4f")
    rep.kv("highest rate n", ps["max_loss_fraction"]
           / (1 - ps["max_loss_fraction"]) / tau, ".4e", "cps")
    rep.kv("flux range low", f1, ".4g", "nv")
    rep.kv("flux range high", f2, ".4g", "nv")
    rep.kv("decades covered", math.log10(f2 / f1), ".3f")
    rep.line()
    ic = t18("ion_chamber")
    g_after = ic["gamma_Gyh_full_power"] * ic["s_gamma_A_per_Gyh"] \
        * ic["gamma_fraction_after_shutdown"]
    lim = ps["max_loss_fraction"]
    rows = []
    leak = ps["current_floor_A"]
    for name, unwanted in (("uncompensated", g_after + leak),
                           ("compensated, error 0.02", 0.02 * g_after + leak),
                           ("leakage only", leak)):
        i_min = unwanted / lim            # neutron current that keeps the rule
        f_low = i_min / ic["s_neutron_A_per_nv"]
        rows.append([name, unwanted, i_min, f_low, math.log10(hi / f_low)])
    rep.line("Boron-lined ion chamber: lowest flux where the unwanted current")
    rep.line("(gamma residue + cable leakage) is at most %.0f %% of the neutron"
             % (100 * lim))
    rep.line("current")
    rep.table(["chamber", "unwanted A", "I_n min A", "phi_min nv", "decades"],
              rows, ["s", ".2e", ".2e", ".4g", ".3f"])
    rep.kv("current at full power", ic["s_neutron_A_per_nv"] * hi, ".3e", "A")
    save(rep, "l_ranges")


if __name__ == "__main__":
    main()
