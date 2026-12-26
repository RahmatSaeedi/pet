"""Chapter 46 model tests: hand-checked closed forms, limits and the hand-over schema."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(46, "model")
c = load(46, "common")


def _handover():
    path = os.path.join(ROOT, "companion", "ch46", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def test_hydrostatic_closed_forms():
    g = m.g_n()
    h, t = 7.0, 1.5
    assert abs(m.p_hydro(h) - 1000.0 * g * h) < 1e-9
    assert abs(m.force_per_width(h) - 0.5 * 1000.0 * g * h ** 2) < 1e-6
    assert abs(m.moment_per_width(h) - 1000.0 * g * h ** 3 / 6.0) < 1e-6
    assert abs(m.cantilever_stress(h, t) - 1000.0 * g * h ** 3 / t ** 2) < 1e-6


def test_mass_split_adds_to_one():
    L, h = 5.0, 7.0
    mi = m.mass_impulsive_ratio_series(L, h)
    rest = sum(m.mass_mode_ratio(n, L, h) for n in range(1, 4001))
    assert abs(mi + rest - 1.0) < 1e-6


def test_first_mode_closed_form():
    L, h = 5.0, 7.0
    ref = 16.0 / math.pi ** 3 * (L / h) * math.tanh(math.pi * h / (2 * L))
    assert abs(m.mass_mode_ratio(1, L, h) - ref) < 1e-12


def test_dispersion_and_limits():
    L, h = 5.0, 7.0
    g = m.g_n()
    k = math.pi / (2 * L)
    assert abs(m.omega_mode(1, L, h) ** 2 - g * k * math.tanh(k * h)) < 1e-12
    deep = 2 * math.pi / math.sqrt(g * k)
    assert abs(deep - m.period_mode(1, L, 50.0)) < 1e-6
    shallow = 4 * L / math.sqrt(g * 0.05)
    assert abs(m.period_mode(1, L, 0.05) / shallow - 1.0) < 1e-2


def test_surface_rise_independent_of_depth():
    assert abs(m.eta_wall_max(5.0, 1.0) - 8.0 * 5.0 / math.pi ** 2) < 1e-12


def test_fd_impulsive_converges_to_series():
    L, h = 5.0, 7.0
    ex = m.mass_impulsive_ratio_series(L, h)
    f = [m.fd_impulsive_mass_ratio(L, h, nx, nz) for nx, nz in ((20, 28), (40, 56), (80, 112))]
    assert abs(f[2] - ex) < abs(f[0] - ex)
    assert abs(f[2] - ex) < 3e-4


def test_linear_profile_free_plate_is_stress_free():
    import numpy as np
    t = 1.5
    x = np.linspace(0, t, 301)
    T = 38.0 + (20.0 - 38.0) * x / t
    s = m.thermal_stress_free(x, T, 14e9, 0.2, 1e-5)
    scale = 14e9 / 0.8 * 1e-5 * 9.0      # the clamped stress, for comparison
    assert np.max(np.abs(s)) < 1e-4 * scale


def test_clamped_stress_matches_closed_form():
    import numpy as np
    t = 1.5
    x = np.linspace(0, t, 601)
    T = 38.0 + (20.0 - 38.0) * x / t
    s = m.thermal_stress_bending_restrained(x, T, 14e9, 0.2, 1e-5)
    ref = 14e9 / 0.8 * 1e-5 * 9.0
    assert abs(abs(s[0]) - ref) / ref < 1e-9 and s[0] < 0 < s[-1]


def test_conduction_energy_balance_and_limits():
    import numpy as np
    t, k, mu, q0 = 1.5, 1.7, 14.9116, 1047.65
    x = np.linspace(0, t, 6001)
    T = m.T_profile(x, t, 38.0, 20.0, q0, k, mu)
    assert abs(T[0] - 38.0) < 1e-9 and abs(T[-1] - 20.0) < 1e-9
    dx = x[1] - x[0]
    # second-order one-sided slopes at the two faces
    s0 = (-3 * T[0] + 4 * T[1] - T[2]) / (2 * dx)
    s1 = (3 * T[-1] - 4 * T[-2] + T[-3]) / (2 * dx)
    out_water = k * s0          # heat leaving through x = 0 (towards the water)
    out_air = -k * s1           # heat leaving through x = t (towards the air)
    absorbed = q0 / mu * (1 - math.exp(-mu * t))
    assert abs(out_water + out_air - absorbed) / absorbed < 1e-5


def test_adiabatic_rise_and_slab_limits():
    dT = m.adiabatic_rise(350.0, 350.0, 2300.0, 880.0)
    assert abs(dT - 350e3 * 350.0 / (2300.0 * 880.0)) < 1e-9
    a = m.diffusivity(1.7, 2300.0, 880.0) * 86400.0
    pk, tp = m.peak_midplane(40.0, a, dT, 1.5)
    assert abs(pk - dT * (1 - math.exp(-tp / 1.5))) / dT < 2e-3
    p1, _ = m.peak_midplane(1.0, a, dT, 1.5)
    p3, _ = m.peak_midplane(3.0, a, dT, 1.5)
    assert 0 < p1 < p3 < dT


def test_slab_fd_converges_to_series():
    a = m.diffusivity(1.7, 2300.0, 880.0) * 86400.0
    dT = m.adiabatic_rise(350.0, 350.0, 2300.0, 880.0)
    import numpy as np
    pk, _ = m.peak_midplane(2.0, a, dT, 1.5)
    errs = []
    for nx in (10, 20, 40):
        _, mid = m.slab_fd(2.0, a, dT, 1.5, 12.0, nx)
        errs.append(abs(float(np.max(mid)) - pk))
    assert errs[2] < errs[1] < errs[0]


def test_crack_width_and_cubic_law():
    lt = m.transfer_length(16e-3, 2.5e6, 0.02, 2.5e6)
    assert abs(lt - 0.2) < 1e-12
    s2 = m.first_crack_steel_stress(2.5e6, 0.02, 200.0 / 28.0)
    assert abs(lt * s2 / 200e9 - 1.4285714e-4) < 1e-9
    q1 = m.crack_flow_per_length(0.1e-3, 68647.0, 9e-4, 1.5)
    q2 = m.crack_flow_per_length(0.2e-3, 68647.0, 9e-4, 1.5)
    q3 = m.crack_flow_per_length(0.3e-3, 68647.0, 9e-4, 1.5)
    assert abs(q2 / q1 - 8.0) < 1e-12 and abs(q3 / q1 - 27.0) < 1e-12


def test_hdc_density_is_volume_additive():
    med, rho = m.hdc_medium(0.5)
    rf = m._rho_iron()
    rc = c.MECH["rho_kg_m3"] / 1000.0
    assert abs(1.0 / rho - (0.5 / rc + 0.5 / rf)) < 1e-9


def test_chapter33_reads_resolve_and_carry_the_basis_in_the_name():
    assert all(k.endswith("mu_per_cm_no_coherent") or ".at_" in k for k in c.READS_CH33)
    for k in c.READS_CH33:
        assert k in c.H33


def test_handover_six_fields_and_corrected_thermal_key():
    v = _handover()
    assert len(v) >= 30
    for k, e in v.items():
        assert set(e) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert e["tag"] in ("a", "b", "c", "m"), k
        assert e["note"] and e["source"] and e["retrieved"], k
    assert "mass_concrete.lift_1p0m.fixed_face_peak_rise" in v
    assert "mass_concrete.lift_3p0m.fixed_face_peak_rise" in v
    dT = c.TEMPS["water_C"] - c.TEMPS["ambient_C"]
    ref = c.E_PA * c.MECH["creep_factor"] / (1 - c.NU) * c.ALPHA * dT / 2 / 1e6
    assert abs(v["wall.thermal_gradient.clamped_surface_stress"]["value"] - ref) < 1e-12


def test_explicit_scheme_stability_and_richardson_order():
    import numpy as np
    a = m.diffusivity(1.7, 2300.0, 880.0) * 86400.0
    dT = m.adiabatic_rise(350.0, 350.0, 2300.0, 880.0)
    pk = [float(np.max(m.slab_fd(2.0, a, dT, 1.5, 12.0, nx)[1])) for nx in (10, 20, 40)]
    r = (pk[0] - pk[1]) / (pk[1] - pk[2])
    assert 3.8 < r < 4.3                       # second order: r close to 4
    # one amplification factor of the zig-zag mode: |1 - 4 Fo| <= 1 only for Fo <= 1/2
    # run the scheme itself at Fo = 0.4 (stable) and Fo = 0.6 (unstable)
    good = float(np.max(np.abs(m.slab_fd(2.0, a, dT, 1.5, 12.0, 20, fo=0.4)[1])))
    bad = float(np.max(np.abs(m.slab_fd(2.0, a, dT, 1.5, 12.0, 20, fo=0.6)[1])))
    assert good < 2 * dT          # bounded by the adiabatic rise
    assert bad > 1e3 * dT         # zig-zag mode amplified by |1 - 4 Fo| = 1.4 per step


def test_shock_surface_stress_tends_to_E_prime_alpha_dT():
    import numpy as np
    t = 1.5
    a = m.diffusivity(1.7, 2300.0, 880.0) * 86400.0
    tau1 = t ** 2 / (math.pi ** 2 * a)
    x = np.linspace(0.0, t, 3001)
    dT = 18.0
    th = dT * (1.0 - x / t)
    tau = 1e-4
    for n in range(1, 800):
        th = th - 2 * dT / (n * math.pi) * np.sin(n * math.pi * x / t) * math.exp(-n * n * tau / tau1)
    s = m.thermal_stress_free(x, th, 14e9, 0.2, 1e-5)
    limit = 14e9 / 0.8 * 1e-5 * dT
    assert abs(abs(s[0]) - limit) / limit < 0.05
    assert s[0] < 0 < float(np.max(s))        # compression at the heated face, tension inside


def test_vault_wall_runs_to_the_end_and_strain_grows_with_thickness():
    vw = load(46, "l_vaultwall")
    dT = m.adiabatic_rise(350, 350, c.RHO_C, c.CP)
    peaks = []
    for L in (0.3, 1.0, 2.0):
        t, P, mean = vw.solve(L, c.K_C, c.RHO_C * c.CP, dT, 1.5)
        assert mean[-1] < 0.01 * mean.max()          # the event is over
        assert P.max() < dT                          # adiabatic ceiling
        peaks.append(mean.max())
    assert peaks[0] < peaks[1] < peaks[2]


def test_dose_scale_is_1e8_gray():
    assert c.DOSE_SCALE == 1.0e8


def test_buckling_compares_stress_with_stress():
    E, nu, eps, t = 193e9, 0.29, 126e-6, 4e-3
    b = m.buckling_spacing(t, eps, nu)
    held = E * eps / (1 - nu)                                        # held in two directions
    critical = math.pi ** 2 * E / (3 * (1 - nu ** 2)) * (t / b) ** 2    # two clamped edges
    assert abs(critical / held - 1) < 1e-12
    assert abs(m.buckling_strain(t, b, nu) - eps) < 1e-15
    assert abs(b - 0.569) < 1e-3
    assert abs(m.buckling_spacing(3e-3, eps, nu) - 0.427) < 1e-3


def test_thin_wall_fully_held_stays_below_the_vault_wall():
    vw = load(46, "l_vaultwall")
    thin, thick = vw.report(0.3, R=1.0), vw.report(vw.T_WALL)
    assert thin["strain"] < thick["strain"]                 # at the end of cooling
    assert abs(thin["held14"] / thick["held14"] - 1) < 0.1   # day 14 does not separate them


def test_film_time_constant_limits():
    a = m.diffusivity(1.7, 2300.0, 880.0) * 86400.0
    fixed = 2.0 ** 2 / (math.pi ** 2 * a)
    assert abs(m.film_time_constant(2.0, 1.7, a, 1e7) / fixed - 1) < 1e-3
    lumped = 2300.0 * 880.0 * 0.02 / (2 * 1.0) / 86400.0      # thin wall, weak film: rho cp L / (2 h)
    assert abs(m.film_time_constant(0.02, 1.7, a, 1.0) / lumped - 1) < 1e-2


def test_housner_shallow_limit():
    L, h = 5.0, 0.05
    ex = m.mass_impulsive_ratio_series(L, h, 60000) * L / h
    assert abs(ex - 0.5427) < 2e-3
    assert abs(m.housner_quoted(L, h)[0] * L / h - 1 / math.sqrt(3)) < 1e-6
