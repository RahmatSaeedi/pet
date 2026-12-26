"""Chapter 31 model tests (hand-checked closed forms and the hand-over schema)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(31, "model")


def test_sdc_small_argument_limits():
    f = m.sdc(1e-6, 1.0, 0.0, 1.0)
    assert abs(f["S"] - 1e-6) < 1e-11
    assert f["D"] == 1.0
    assert abs(f["C"] - 1.0) < 1e-6


def test_sdc_saturation():
    f = m.sdc(1.0, 50.0, 2.0, 1e-9)
    assert abs(f["S"] - 1.0) < 1e-12
    assert abs(f["D"] - math.exp(-2.0)) < 1e-15


def test_k0_ratio_of_data_is_one_for_gold():
    assert abs(m.k0_au(196.97, 1.0, 0.9562, 98.65, 196.97, 1.0, 0.9562, 98.65) - 1.0) < 1e-15


def test_conc_k0_limit_large_f():
    # f -> infinity: the epithermal factor tends to 1
    w = m.conc_k0(2.0, 1.0, 0.5, 1e12, 15.7, 2.0)
    assert abs(w - 4.0) < 1e-9


def test_resistivity_inverse():
    n = 4.6233e13
    mu, e = 1350.0, 1.602176634e-19
    rho = m.resistivity(n, mu, e)
    assert abs(rho * e * n * mu - 1.0) < 1e-12


def test_si31_fraction_limits():
    lam = 1e-5
    assert abs(m.si31_fraction_at_eob(lam, 1.0) - 1.0) < 1e-5
    big = m.si31_fraction_at_eob(lam, 1e9)
    assert abs(big - 1.0 / (lam * 1e9)) < 1e-9


def test_wait_for_residual_is_consistent():
    lam, ti, eps = 7.3e-5, 4000.0, 1e-3
    tw = m.wait_for_residual(lam, ti, eps)
    left = m.si31_fraction_at_eob(lam, ti) * math.exp(-lam * tw)
    assert abs(left - eps) / eps < 1e-9


def test_p_fraction_at_end_of_irradiation():
    lam, ti = 7.3e-5, 4000.0
    assert abs(m.p_fraction_at(lam, ti, ti) - (1 - m.si31_fraction_at_eob(lam, ti))) < 1e-12


def test_bessel_i0_and_axis_ratio():
    assert abs(m.bessel_i0(0.0) - 1.0) < 1e-15
    assert abs(m.bessel_i0(1.0) - 1.2660658777520082) < 1e-12
    assert abs(m.ingot_axis_over_surface(10.0, 10.0) - 1.0 / 1.2660658777520082) < 1e-12


def test_image_flux_scaling():
    assert abs(m.inlet_to_image(100.0) - 1.0 / (16 * 1e4)) < 1e-15
    assert abs(m.inlet_to_image(100.0) / m.inlet_to_image(200.0) - 4.0) < 1e-12


def test_unsharpness_and_transmission():
    assert abs(m.unsharpness(2.0, 200.0) - 0.01) < 1e-15
    assert abs(m.transmission(1.0, 1.0) - math.exp(-1.0)) < 1e-15


def test_handover_schema_six_fields():
    path = os.path.join(ROOT, "companion", "ch31", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        h = json.load(fh)
    assert len(h) >= 25
    for key, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, key
        for fld in ("note", "source", "retrieved"):
            assert isinstance(v[fld], str) and v[fld].strip(), (key, fld)
        assert v["tag"] in ("a", "b", "c", "m"), key


def test_no_computed_value_in_key_names():
    path = os.path.join(ROOT, "companion", "ch31", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        h = json.load(fh)
    for key in h:
        assert "A-6" not in key and "U-3" not in key


hx = load(31, "l_h_extra")


def test_slab_g_limits():
    # thin plate: no shielding; thick plate: G -> 1/(2 tau)
    assert abs(hx.slab_g(1e-6) - 1.0) < 1e-4
    assert abs(hx.slab_g(50.0) * 100.0 - 1.0) < 1e-6


def test_epi_share_and_cover_price():
    q0, f = 2.0, 8.0
    assert abs(hx.epi_share(q0, f) - 0.2) < 1e-12


def test_scattering_closure_not_below_absorption_only():
    # scattering returns neutrons, so the loss is smaller
    g_abs = hx.slab_g(0.2174 * 0.5)
    g_sc = hx.slab_g_scat(0.5, 0.2174, 0.9867)
    assert g_sc > g_abs


def test_edge_profile_symmetry():
    assert abs(hx.esf(0.0) - 0.5) < 1e-12
    assert abs(hx.esf(0.3) + hx.esf(-0.3) - 1.0) < 1e-12


lp = load(31, "l_g_lp")
pz = load(31, "puzzle")


def test_teaching_lp_by_hand():
    # corners of 4x + 2y <= 48, x + 2y <= 24 solved on paper
    val, rows, b = lp.problem()
    got = {(round(x, 9), round(y, 9)) for x, y in lp.corners(rows, b)}
    assert got == {(0.0, 0.0), (12.0, 0.0), (0.0, 12.0), (8.0, 8.0)}
    best = max(val[0] * x + val[1] * y for x, y in got)
    assert best == 72.0
    # hand solution of 4u + w = 5, 2u + 2w = 4 is u = w = 1
    for b2 in ([49.0, 24.0], [48.0, 25.0]):
        v = max(val[0] * x + val[1] * y for x, y in lp.corners(rows, b2))
        assert abs(v - 73.0) < 1e-9


def test_teaching_lp_price_steps():
    val, rows, b = lp.problem()

    def v(p):
        return max(val[0] * x + val[1] * y for x, y in lp.corners(rows, [p, b[1]]))
    assert abs(v(10.0) - 20.0) < 1e-9       # only the place is short
    assert abs(v(72.0) - 96.0) < 1e-9       # both are used up
    assert abs(v(200.0) - 120.0) < 1e-9     # only the people are short


def test_puzzle_neutron_and_photon():
    co = pz.coefficients()
    met, wat = pz.through(*co["neutron"], 6.0, 0.3)
    assert abs(met - math.exp(-0.1036 * 6)) < 1e-3
    assert abs(wat - math.exp(-3.466 * 0.3)) < 1e-3
    _, wat_g = pz.through(*co["photon 0.5 MeV"], 6.0, 0.3)
    assert (1 - wat) / (1 - wat_g) > 20


dp = load(31, "l_d_doping")
al = load(31, "l_g_alloc")
wk = load(31, "we_k0")
w4 = load(31, "we4_alloc")
cm = load(31, "common")


def close(a, b, rel):
    assert abs(a - b) <= rel * abs(b), (a, b)


def test_doping_numbers_of_the_text():
    # paper: P = 1/(e mu rho); fluence = P/(N30 s0 (1 + Q0/f)); K = fluence x rho
    s = dp.silicon()
    n = 1 / (1.602176634e-19 * 1350.0 * 100.0)
    n30 = 2.3290 * 6.02214076e23 / 28.0855 * 0.030735
    close(s["n30"], n30, 2e-3)
    fl = n / (n30 * 0.107e-24 * (1 + 1.11 / 60))
    close(fl, 2.763e17, 2e-3)
    close(fl / 6.0e13 / 3600, 1.279, 2e-3)
    close(n / (n30 * 0.107e-24) * 100, 2.814e19, 2e-3)
    assert s["q0"] == 1.11 and abs(s["q0_atlas"] - 5.888) < 1e-3


def test_q0_of_silicon_from_one_resonance():
    # paper: 2 pi^2 lambdabar^2 k / E for k = 1 eV at 1 keV on a heavy nucleus:
    # lambdabar^2 = (hbar^2 / 2 m) / E = 2.0721e5 b eV / 1000 eV
    tail, res = dp.q0_from_resonances([1.0], [1000.0], 1.0, 1e9)
    close(tail, 2 * math.sqrt(0.0253 / 0.5), 1e-12)
    close(res, 2 * math.pi ** 2 * 2.0721e5 / 1000.0 / 1000.0, 1e-3)


def test_mean_flux_over_ingot():
    x = math.pi * 40 / (2 * 76)
    path = os.path.join(ROOT, "companion", "ch31", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        h = json.load(fh)
    h = h.get("values", h)
    close(h["ntd.mean_over_centre.length_40_cm"]["value"], math.sin(x) / x, 1e-9)
    assert h["ntd.Q0.Si-30"]["value"] == 1.11


def test_gold_foil_reads_a_wrong_f():
    whole, r_cd, f_read = hx.gold_foil(60.0)
    assert abs((1 - whole) * 100 - 16.1) < 0.05
    assert abs(r_cd - 10.88) < 0.005 and abs(f_read - 155.2) < 0.1


def test_cadmium_ratio_of_the_incore_example():
    # f back from R_Cd = 1.3787: 0.3787 x 15.712 = 5.950; then w by hand
    f = 0.3787 * 15.712
    w = 0.4814013 / 1.31711 * (f + 15.712) / (f + 1.990)
    close(f, 5.950, 1e-3)
    close(w, 0.9972, 5e-4)
    pos = wk.inp6.position("in-core")
    r = wk.cadmium_ratio("Au-197", pos, wk.inp6.reg("hrr.inlet_temperature") + 273.15)
    close(r, 1.3787, 1e-4)


def test_recoils_by_hand():
    mc2_si31 = 30.975363 * 931.494e6
    close(6587.4e3 ** 2 / (2 * mc2_si31), 752.0, 1e-3)
    close(3.0e6 ** 2 / (2 * mc2_si31), 156.0, 2e-3)
    # beta end point 1491.5 keV: p^2 c^2 = T (T + 2 m c^2)
    t = 1491.5e3
    close(t * (t + 2 * 510999.0) / (2 * mc2_si31), 65.0, 2e-3)
    close(0.8 * 752.0 / (2 * 36.0), 8.36, 1e-3)


def test_slit_and_blur():
    # sin x / x = 0.1 at x = 2.8523
    close(math.pi / 2.8523, 1.101, 1e-3)
    assert abs(math.sin(2.8523) / 2.8523 - 0.1) < 1e-4
    for tot, ld in ((0.15, 179), (0.12, 302), (0.11, 436)):
        assert round(20.0 / math.sqrt(tot ** 2 - 0.01)) == ld


def test_edge_function_values_of_the_aperture_figure():
    # circular segment: area share left of x = -R/2 is 1/3 - sqrt(3)/(4 pi)
    seg = 1 / 3 - math.sqrt(3) / (4 * math.pi)
    close(seg, 0.1955, 1e-3)
    assert abs(hx.esf(-0.5) - seg) < 1e-9 and abs(hx.esf(0.5) - 1 + seg) < 1e-9


def test_particles_per_pixel():
    # N = 9 (1 + T_w) / (T_al (1 - T_w)^2)
    def n(mu_al, mu_w):
        t = math.exp(-mu_w * 0.3)
        return 9 * (1 + t) / (math.exp(-mu_al * 6.0) * (1 - t) ** 2)
    co = pz.coefficients()
    assert round(n(*co["neutron"])) == 54
    close(n(*co["photon 0.5 MeV"]), 85198, 1e-3)


def test_same_iron_standard():
    close(50 * (100 + 14.3) / (50 + 14.3), 88.9, 1e-3)
    close(200 * (100 + 14.3) / (200 + 14.3), 106.7, 1e-3)


def test_cobalt_by_the_k0_equation():
    k0 = cm.k0("Co-60")
    w = 4.31e-6 / k0 * (60 + 15.712) / (60 + 1.990) * 2.5
    close(w, 9.99e-6, 1e-3)


def test_zinc_datum():
    # the measured k0 asks for 0.790 / 1.0870 = 0.7267 b
    close(0.790 / 1.0870, 0.7267, 1e-3)
    lib = cm.data.nuclear()["k0_library"]["Zn-65"]["k0"]
    close(cm.k0("Zn-65") / lib, 1.0870, 2e-4)


def alloc_case(**change):
    a = {**cm.reg("allocation"), **change}
    return al.build(a, dp.silicon(), cm.position("graphite_row"))


def test_allocation_by_hand():
    y, val, cap, p_av, _, _ = alloc_case()
    turn = cm.reg("allocation")["ntd_turn_h"]
    close(1.2791 * 100 / 30 + turn, y["t_ntd_h"], 1e-4)
    close(y["ingots"], 40.14 * 24 / y["t_ntd_h"], 1e-3)
    kg, naa = val["NTD"], val["NAA"]
    close(kg, 3019.9, 1e-4)
    close(cap["NTD"], 150000 / (365.25 * 0.8515 / 40.14) / kg, 2e-3)
    xb = 7 - cap["NTD"] - cap["NAA"]
    close(xb, 0.2150, 1e-3)
    v = cap["NTD"] * kg + cap["NAA"] * naa + xb * 2800
    close(v, 22024.2, 1e-5)
    # strong duality: 7 x 2800 + caps x reduced values
    close(7 * 2800 + cap["NTD"] * (kg - 2800) + cap["NAA"] * (naa - 2800), v, 1e-9)
    # rounding 0.215 down is not the best plan
    best = {nb: vv for nb, _, _, vv in w4.best_integer(val, cap, p_av, 2)}
    assert max(best, key=best.get) == 1
    for nb, want in ((0, 21422.1), (1, 21851.6), (2, 21631.6)):
        close(best[nb], want, 1e-5)
    # lost by silicon: (1 - 0.215) and one whole position
    close((1 - xb) * kg, 2370.6, 1e-4)


def test_demand_that_changes_the_number_of_tubes():
    # the k-th tube pays while silicon lacks less than 2800/3019.9 of a position
    y, val, cap, p_av, _, _ = alloc_case()
    per_t = cap["NTD"] / 150.0
    lack = 2800 / val["NTD"]
    first = (7 - 0 - cap["NAA"] - 1 + lack) / per_t
    second = (7 - 1 - cap["NAA"] - 1 + lack) / per_t
    assert abs(first - 153.3) < 0.1 and abs(second - 129.9) < 0.1
    for t, want in ((second - 0.5, 2), (second + 0.5, 1), (first - 0.5, 1), (first + 0.5, 0)):
        _, v2, c2, _, _, _ = alloc_case(ntd_demand_t_per_year=t)
        best = max(w4.best_integer(v2, c2, p_av, 2), key=lambda r: r[3])
        assert best[0] == want


def test_your_step_programme():
    # 3x + y <= 30, x + 2y <= 20, V = 5x + 4y: corner (8, 6), value 64
    rows = [[3.0, 1.0], [1.0, 2.0]]
    pts = lp.corners(rows, [30.0, 20.0])
    best = max(pts, key=lambda q: 5 * q[0] + 4 * q[1])
    assert abs(best[0] - 8) < 1e-9 and abs(best[1] - 6) < 1e-9
    assert abs(5 * best[0] + 4 * best[1] - 64) < 1e-9
