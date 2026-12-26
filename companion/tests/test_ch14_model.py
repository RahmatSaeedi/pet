"""Chapter 14 model tests (hand-checked values; pure functions only)."""
import math

import numpy as np

from homayoun.chapters import load

m = load(14, "model")


def test_fissions_per_mwd():
    assert abs(m.fissions_per_mwd(3.1e10) - 2.6784e21) / 2.6784e21 < 1e-4


def test_xenon_equilibrium_closed_form():
    xe = m.Poison(gp=0.06, gx=0.003, lp=2.9e-5, lx=2.1e-5, sx=1.8e-18)
    phi = 4.5e13
    i, x = xe.equilibrium(1.0, phi)
    assert abs(i - 0.06 / 2.9e-5) < 1e-6 * i
    assert abs(x - 0.063 / (2.1e-5 + 1.8e-18 * phi)) < 1e-9 * x
    # step from equilibrium stays at equilibrium
    ii, xx = xe.step(i, x, 1.0, phi, [0.0, 3600.0, 86400.0])
    assert np.allclose(xx, x, rtol=1e-12)


def test_peak_closed_form_matches_numeric():
    lam_i, lam_x = 2.926e-5, 2.1066e-5
    g_i, g_x = 0.0628, 0.00257
    r = 3.8
    sx = 1.79e-18
    phi = r * lam_x / sx
    xe = m.Poison(gp=g_i, gx=g_x, lp=lam_i, lx=lam_x, sx=sx)
    i0, x0 = xe.equilibrium(1.0, phi)
    tp = m.xe_peak_time(i0, x0, lam_i, lam_x)
    tc, ratio = m.xe_peak_ratio_closed(r, lam_i, lam_x, g_i, g_x)
    assert abs(tp - tc) < 1e-6 * tp
    assert abs(float(m.xe_after_shutdown(i0, x0, lam_i, lam_x, tp)) / x0 - ratio) < 1e-9


def test_no_peak_at_low_flux():
    # far below phi_X the xenon only falls after a shutdown
    tc, ratio = m.xe_peak_ratio_closed(0.01, 2.926e-5, 2.1066e-5, 0.0628, 0.003)
    assert tc == 0.0 and ratio == 1.0


def test_samarium_after_shutdown():
    assert m.sm_after_shutdown(0.5, 1.0) == 1.5


def test_lrm_batches():
    assert m.lrm_cycle_burnup(30.0, 1) == 30.0
    assert abs(m.lrm_discharge(30.0, 3) - 45.0) < 1e-12
    # equal weights reduce to 2 B1/(N+1)
    assert abs(m.lrm_cycle_weighted(30.0, [1, 1, 1]) - 15.0) < 1e-12


def test_constant_power_linear_and_amplification():
    n = m.remaining_constant_power(1e-8, [0.0, 5e6])
    assert abs(n[1] - 0.95) < 1e-12
    assert abs(m.flux_amplification(0.8) - 1.25) < 1e-12


def test_activity_fraction_gap():
    lam = math.log(2) / 10.0
    full = m.activity_fraction(lam, [(10.0, True)])
    assert abs(full - 0.5) < 1e-12
    gap = m.activity_fraction(lam, [(5.0, True), (10.0, False), (5.0, True)])
    assert gap < full


def test_black_slab_time():
    # n d / (phi/2): 6e19 atoms/cm2 at 3e13 -> 4e6 s
    assert abs(m.ba_black_slab_time(6e19, 1.0, 3e13) - 4e6) < 1e-6


def test_kinf_two_group_eir_fresh():
    row = [1.448, 0.3069, 6.935e-3, 1.241e-1, 6.448e-3, 2.287e-1, 2.374e-2]
    assert abs(m.kinf_two_group(row) - 1.63644) < 1e-4
    assert m.kinf_two_group(row, 0.005) < m.kinf_two_group(row)


def test_cost_per_mwd_undiscounted():
    # no discounting: (price + back end) / energy
    assert abs(m.cost_per_mwd(60000, 40000, 100.0, 1.0, 0.0, 1.0) - 1000.0) < 1e-9


def test_interruption_losses_closed_form_vs_segments():
    lam = math.log(2) / 6.644
    for ts in (1.0, 7.0, 13.0):
        cf = m.loss_planned_day(lam, 14.0, ts, 1.0)
        assert abs(cf - m.loss_by_segments(lam, 14.0, ts, 1.0, False)) < 1e-12
        cd = m.loss_delayed_end(lam, 14.0, ts, 1.0)
        assert abs(cd - m.loss_by_segments(lam, 14.0, ts, 1.0, True)) < 1e-12
        assert cd < cf        # resuming to the full time always loses less
    # stop at the very end: the lost slice is the last day itself
    assert abs(m.loss_planned_day(lam, 14.0, 13.0, 1.0)
               - (1 - math.exp(-lam))) < 1e-12
    # a stop that outlasts the irradiation is cut at T
    lam_mo = math.log(2) / (65.924 / 24)
    assert abs(m.loss_planned_day(lam_mo, 6.0, 4.0, 5.0)
               - m.loss_by_segments(lam_mo, 6.0, 4.0, 5.0, False)) < 1e-12


def test_core_worth_and_dead_time():
    """Worth in the core = 1.5 x share; the opening puzzle's numbers."""
    cw = load(14, "l_coreworth")
    bol, eol = cw.state("bol"), cw.state("eol")
    assert abs(bol["share"] * 1e5 - 2131.2) < 1.0
    assert abs(bol["worth"] / bol["share"] - 1.5) < 1e-12
    # two-group core solution of Chapter 10 gives the factor itself
    assert abs(cw.core_case("bu5", bol["share"])["ratio"] - 1.5) < 0.01
    lo, hi = cw.window(eol, 239e-5)
    assert abs(lo - 0.26) < 0.02 and abs(hi - 25.77) < 0.05
    # more excess, shorter window
    lo2, hi2 = cw.window(eol, 1000e-5)
    assert lo2 > lo and hi2 < hi
    # an excess above the peak of the extra xenon: never blocked
    assert cw.window(bol, 3200e-5) == (0.0, 0.0)


def test_weekend_rows_change_sign():
    rows = load(14, "l_coreworth").weekend()["rows"]
    rho = [r[5] for r in rows]
    assert rho[0] > 0 > rho[1] and rho[2] > rho[0]


def test_handover_schema_and_fission_split():
    import json
    import os
    from homayoun.report import ROOT
    path = os.path.join(ROOT, "companion", "ch14", "expected", "handover.json")
    with open(path, encoding="utf-8") as f:
        keys = json.load(f)
    for name, v in keys.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, name
        assert v["tag"] in ("a", "b", "c", "m"), name
        assert v["note"] and v["source"] and v["retrieved"], name
    split = [v["value"] for k, v in keys.items()
             if k.startswith("fission_share.core_eol.")]
    assert len(split) == 4 and abs(sum(split) - 1.0) < 5e-4


def test_euler_step_error_orders():
    """Halving the step halves the plain error and quarters the corrected one."""
    import csv
    import os
    from homayoun.report import ROOT
    path = os.path.join(ROOT, "diagrams", "data", "ch14-euler.csv")
    with open(path, encoding="utf-8") as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    rows.sort(key=lambda r: r["dt"])
    for a, b in zip(rows, rows[1:]):
        assert 1.8 < b["plain"] / a["plain"] < 2.2
        assert 3.3 < b["corr"] / a["corr"] < 4.4


def test_run_in_reaches_the_equilibrium_cycle():
    """A three-batch core from fresh fuel tends to 2/(N+1) and 2N/(N+1) of B1."""
    l_steps = load(14, "l_steps")
    rows = l_steps.run_in(30.6, cycles=60)
    assert rows[0][1] == 30.6
    assert abs(rows[1][1] - 30.6 / 3) < 1e-12      # second cycle by hand
    assert abs(rows[-1][1] - 2 / 4 * 30.6) < 1e-6
    assert abs(rows[-1][2] - 6 / 4 * 30.6) < 1e-6


def _expected(name):
    import os
    from homayoun.report import ROOT
    path = os.path.join(ROOT, "companion", "ch14", "expected", name)
    with open(path, encoding="utf-8") as f:
        return f.read()


def test_added_xenon_is_worth_more_in_three_dimensions():
    """The added xenon sits where the power was; spread evenly it is not
    worth more (the stored run of l_xe3d.py, which run_all.py does not repeat)."""
    import re
    text = _expected("l_xe3d.txt")
    for label in ("peak BOL", "peak EOL"):
        one, fine, coarse, corr, uni = (float(v) for v in re.search(
            label + r"\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", text).groups())
        assert 1.16 < fine / one < 1.19
        assert 1.19 < corr / one < 1.23
        assert abs(uni / one - 1.0) < 0.02
        assert abs(coarse - fine) < 12.0          # mesh, in pcm
    ends = re.findall(r"^(?:EOL|BOL) +(\d+) +([\d.]+) +([\d.]+) +([\d.]+) +([\d.]+)$",
                      text, flags=re.M)
    assert len(ends) == 4
    for _, one, fine, coarse, _corr in ends:
        assert 1.5 < float(fine) - float(one) < 3.5
        assert abs(float(fine) - float(coarse)) <= 0.11


def test_monte_carlo_of_the_added_xenon():
    """The register row agrees with itself, with the stored diffusion run, and
    speaks against the corrected graphite constant."""
    q = load(14, "l_xemc").compare()
    mc = q["mc"]
    assert abs(mc["position_pcm"] / mc["even_pcm"] - mc["ratio"]) < 0.001
    assert mc["position_pcm"] - mc["even_pcm"] == mc["difference_pcm"]
    assert abs(q["df"]["position_pcm"] / q["df"]["even_pcm"] - q["df"]["ratio"]) < 0.001
    assert abs(q["p"]["fine"] - q["df"]["full_pcm"]) < 25.0    # two programs
    assert abs(q["far_published"]) < 2.0 < q["far_corrected"]
    assert 1.15 < q["over_one"] < q["full_over_one"] < q["fine_over_one"] < 1.19


def test_handover_gives_both_values_of_the_added_xenon():
    import json
    keys = json.loads(_expected("handover.json"))
    for c in ("bol", "eol"):
        one = keys["xenon.peak.extra_worth_in_core_" + c]
        fine = keys["xenon.peak.extra_worth_3d_" + c]
        assert one["value"] < 0.0 and fine["value"] < 0.0
        assert 1.15 < fine["value"] / one["value"] < 1.25
        assert fine["tag"] == "m"


def test_published_worth_of_the_same_core():
    """CEA, k with and without xenon: 3255 and 3307 pcm; the book 3197 and 3230."""
    cw = load(14, "l_coreworth")
    for state, k0, k1, pcm in (("bol", 1.07580, 1.03940, 3255),
                               ("eol", 1.05468, 1.01913, 3307)):
        cea = (1.0 / k1 - 1.0 / k0) * 1e5
        assert abs(cea - pcm) < 1.0
        assert abs(cw.state(state)["worth"] * 1e5 / cea - 1.0) < 0.03


def test_half_power_step_comes_back_after_twenty_hours():
    import re
    text = _expected("l_steps.txt")
    back = float(re.search(r"back to the old value at \.+ ([\d.]+) h", text).group(1))
    assert abs(back - 19.8) < 0.1


def test_seven_centres_spread_of_the_same_core():
    """TECDOC-233 Table 2-16: swing 1507 to 1946 pcm, B1 29.6 to 40.7 %; with
    the largest k at the end of the cycle the added xenon is always covered."""
    rows = load(14, "l_core").centres()
    swing, b1 = [x[5] for x in rows], [x[6] for x in rows]
    assert len(rows) == 7
    assert abs(min(swing) - 1507.0) < 1.0 and abs(max(swing) - 1946.0) < 1.0
    assert abs(min(b1) - 29.6) < 0.06 and abs(max(b1) - 40.7) < 0.06
    cw = load(14, "l_coreworth")
    assert abs(cw.window(cw.state("eol"), 0.0)[1] - 27.1) < 0.1
    assert cw.window(cw.state("eol"), 1.0 - 1.0 / 1.0412) == (0.0, 0.0)
