"""WE 18-8 (A): detectors over the power span - flux window of each mode,
overlaps, and the source-level count rate during a subcritical approach.

    python companion/ch18/we8_ranges.py
"""
import math

from common import NA, Report, csv, data, mass_u, model, save, sigma_f235, t18
from l_ranges import bf3_sensitivity, pulse_window


def campbell_limits() -> tuple[float, float]:
    """The two lower limits of the Campbell mode, flux in nv:
    (1) the gamma variance after shutdown is at most max_loss_fraction of
        the neutron variance, n_g q_g^2 <= lim n_n q_n^2;
    (2) the pulses overlap, n_n t_p >= campbell_min_overlap: below that,
        counting pulses is simpler and better."""
    ps, fc, ic = t18("power_span"), t18("fission_chamber"), t18("ion_chamber")
    cg, lim = t18("chamber_gamma"), ps["max_loss_fraction"]
    s_fc = model.fc_sensitivity(fc["u235_mass_mg"] * 1e-3, mass_u("U-235"),
                                sigma_f235(), fc["eps_coating"], NA)
    gy = ic["gamma_Gyh_full_power"] * ic["gamma_fraction_after_shutdown"]
    q_g, q_n = fc["pulse_charge_fC_gamma"], fc["pulse_charge_fC_fission"]
    v_g = cg["gamma_events_per_s_per_Gyh"] * gy * q_g ** 2
    gamma = v_g / lim / (s_fc * q_n ** 2)
    overlap = ps["campbell_min_overlap"] / fc["pulse_width_s"] / s_fc
    return gamma, overlap


# [start: windows]
def windows() -> list[tuple[str, float, float]]:
    """(mode, lowest flux, highest flux) in nv for the teaching detectors."""
    ps, fc, ic = t18("power_span"), t18("fission_chamber"), t18("ion_chamber")
    cg, lim = t18("chamber_gamma"), t18("power_span")["max_loss_fraction"]
    s_bf3, _ = bf3_sensitivity()
    s_fc = model.fc_sensitivity(fc["u235_mass_mg"] * 1e-3, mass_u("U-235"),
                                sigma_f235(), fc["eps_coating"], NA)
    out = [("BF3 pulse", *pulse_window(s_bf3, ps["bf3_dead_time_s"], ps)),
           ("fission ch. pulse", *pulse_window(s_fc, fc["dead_time_s"], ps))]
    # Campbell: the larger of its two lower limits (campbell_limits)
    out.append(("fission ch. Campbell", max(campbell_limits()),
                ps["phi_full_power"]))
    i_g = ic["gamma_Gyh_full_power"] * ic["s_gamma_A_per_Gyh"] \
        * ic["gamma_fraction_after_shutdown"]
    leak = ps["current_floor_A"]          # cable leakage is unwanted too
    out.append(("compensated ion ch.",
                (0.02 * i_g + leak) / lim / ic["s_neutron_A_per_nv"],
                ps["phi_full_power"]))
    out.append(("uncompensated ion ch.",
                (i_g + leak) / lim / ic["s_neutron_A_per_nv"],
                ps["phi_full_power"]))
    return out
# [end: windows]


def main() -> None:
    rep = Report()
    ps = t18("power_span")
    w = windows()
    rep.line("Flux window of each mode (teaching detectors and criteria)")
    rep.table(["mode", "phi_low nv", "phi_high nv", "decades"],
              [[m, a, b, math.log10(b / a)] for m, a, b in w],
              ["s", ".4g", ".4g", ".3f"])
    rep.line()
    rep.line("Overlap of neighbouring modes, decades (negative = gap)")
    pairs = [(0, 1), (1, 2), (0, 3), (1, 3)]
    rep.table(["lower mode", "upper mode", "overlap"],
              [[w[i][0], w[j][0], math.log10(w[i][2] / w[j][1])] for i, j in pairs],
              ["s", "s", ".3f"])
    rep.line()
    fc, ic, cg = t18("fission_chamber"), t18("ion_chamber"), t18("chamber_gamma")
    g_lim, o_lim = campbell_limits()
    s_fc = model.fc_sensitivity(fc["u235_mass_mg"] * 1e-3, mass_u("U-235"),
                                sigma_f235(), fc["eps_coating"], NA)
    rep.line("The two lower limits of the Campbell mode")
    rep.kv("gamma events/s after shutdown", cg["gamma_events_per_s_per_Gyh"]
           * ic["gamma_Gyh_full_power"] * ic["gamma_fraction_after_shutdown"], ".3e")
    rep.kv("charge ratio q_n/q_g", fc["pulse_charge_fC_fission"]
           / fc["pulse_charge_fC_gamma"], ".0f")
    rep.kv("fission chamber sensitivity", s_fc, ".4e", "cps per nv")
    rep.kv("gamma limit: neutron rate", g_lim * s_fc, ".4g", "1/s")
    rep.kv("gamma limit: flux", g_lim, ".4g", "nv")
    rep.kv("gamma limit: n t_p", g_lim * s_fc * fc["pulse_width_s"], ".3e")
    rep.kv("overlap limit: n t_p", ps["campbell_min_overlap"], ".2f")
    rep.kv("overlap limit: neutron rate", o_lim * s_fc, ".4g", "1/s")
    rep.kv("overlap limit: flux", o_lim, ".4g", "nv")
    rep.line()
    lo = ps["phi_source_level"]
    rep.kv("span source level -> full power", math.log10(ps["phi_full_power"] / lo),
           ".3f", "decades")
    rep.kv("BF3 window ends below full power by",
           math.log10(ps["phi_full_power"] / w[0][2]), ".3f", "decades")
    rep.line()
    # subcritical approach: flux scales with the source multiplication 1/(1-k)
    cases = data.reg("ch18.c_group_cases")
    k0 = cases["source_k"]
    s_bf3, _ = bf3_sensitivity()
    rows = []
    for k in cases["approach_k"]:
        phi = lo * (1 - k0) / (1 - k)
        rows.append([k, 1 / (1 - k), phi, s_bf3 * phi, (1 - k) / (1 - k0)])
    rep.line("Source level during a subcritical approach (flux at k0 = %.2f is"
             % k0)
    rep.line("the source level; flux scales as M_s = 1/(1-k))")
    rep.table(["k", "M_s", "phi nv", "BF3 cps", "1/M"], rows,
              [".3f", ".1f", ".4g", ".4g", ".4f"])
    csv("ranges", ["mode", "mid", "half"],
        [[float(i), 0.5 * math.log10(a * b), 0.5 * math.log10(b / a)]
         for i, (m, a, b) in enumerate(w)])
    csv("ranges-span", ["x", "y"],
        [[math.log10(lo), -0.6], [math.log10(lo), 4.6],
         [math.log10(ps["phi_full_power"]), -0.6],
         [math.log10(ps["phi_full_power"]), 4.6]])
    save(rep, "we8_ranges")


if __name__ == "__main__":
    main()
