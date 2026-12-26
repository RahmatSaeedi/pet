"""Lessons e3, e4, f4, i3, i4: load combination, thermal shock, warm-up of the
gamma-heated wall, the explicit scheme and its error, and the film number.
Output: expected/l_extra.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m

T_WALL = c.POOL["wall_thickness_m"]
H_W = c.POOL["depth_m"]
TW, TA = c.TEMPS["water_C"], c.TEMPS["ambient_C"]
E_EFF = c.E_PA * c.MECH["creep_factor"]
A_DAY = m.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400.0
TAU1 = T_WALL ** 2 / (math.pi ** 2 * A_DAY)


def shock_profile(x, t_d, dT=TW - TA, nmax=400):
    """Wall at TA, water face stepped to TA+dT at t=0, far face held at TA."""
    th = dT * (1.0 - x / T_WALL)
    for n in range(1, nmax + 1):
        th = th - (2.0 * dT / (n * math.pi)) * np.sin(n * math.pi * x / T_WALL) \
            * math.exp(-n * n * t_d / TAU1)
    return TA + th


_BN = {}


def warmup_coeffs(q0, mu_m, nmax=400):
    """Sine coefficients b_n of T0 - T_ss, cached (they do not depend on time)."""
    key = (round(q0, 9), round(mu_m, 9), nmax)
    if key not in _BN:
        xs = np.linspace(0.0, T_WALL, 6001)
        d0 = TA - m.T_profile(xs, T_WALL, TW, TA, q0, c.K_C, mu_m)
        _BN[key] = np.array([2.0 / T_WALL * np.trapezoid(
            d0 * np.sin(n * math.pi * xs / T_WALL), xs) for n in range(1, nmax + 1)])
    return _BN[key]


def warmup_profile(x, t_d, q0, mu_m, nmax=400):
    """Wall at TA, faces held at TW (x=0) and TA (x=t), heating q0 exp(-mu x)
    switched on together with the water temperature at t=0."""
    T = m.T_profile(x, T_WALL, TW, TA, q0, c.K_C, mu_m)
    bn = warmup_coeffs(q0, mu_m, nmax)
    for n in range(1, nmax + 1):
        T = T + bn[n - 1] * np.sin(n * math.pi * x / T_WALL) * math.exp(-n * n * t_d / TAU1)
    return T


def warmup_face_slopes(td, q0, mu_m, nmax=400):
    """dT/dx at x=0 and x=t of the warm-up solution (K/m), analytic in the series."""
    h = 1e-6
    s0 = (m.T_profile(np.array([h]), T_WALL, TW, TA, q0, c.K_C, mu_m)[0] - TW) / h
    s1 = (TA - m.T_profile(np.array([T_WALL - h]), T_WALL, TW, TA, q0, c.K_C, mu_m)[0]) / h
    bn = warmup_coeffs(q0, mu_m, nmax)
    for n in range(1, nmax + 1):
        f = bn[n - 1] * (n * math.pi / T_WALL) * math.exp(-n * n * td / TAU1)
        s0 += f
        s1 += f * math.cos(n * math.pi)
    return s0, s1


def fd_peak(H, nx, fo=0.4):
    ts, mids = m.slab_fd(H, A_DAY, m.adiabatic_rise(
        c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"], c.RHO_C, c.CP),
        c.HYD["tau_hydration_d"], 12.0, nx)
    return float(np.max(mids)), len(ts) - 1


def run():
    rep = Report()
    rep.line("Lessons e3, e4, f4, i3, i4: extra computed material")
    Ep = E_EFF / (1.0 - c.NU)
    rep.kv("E'_eff = E_eff/(1-nu) (GPa)", Ep / 1e9, ".3f")
    rep.kv("tau_1 (d)", TAU1, ".4f")
    rep.line("")
    rep.line("e3: load combination on the two faces of the 7 m wall base")
    sh = m.cantilever_stress(H_W, T_WALL)
    dT = TW - TA
    st_c = Ep * c.ALPHA * dT / 2.0
    rep.kv("hydrostatic, water face (+) (MPa)", sh / 1e6, ".4f")
    rep.kv("thermal clamped bound, warm water (MPa)", st_c / 1e6, ".4f")
    for name, sgn, f in (("warm water, creep factor 0.5", 1.0, 1.0),
                         ("cold water (reversed gradient), creep 0.5", -1.0, 1.0),
                         ("warm water, no creep", 1.0, 2.0),
                         ("cold water, no creep", -1.0, 2.0)):
        th = sgn * st_c * f
        wf = sh - th
        of = -sh + th
        rep.line(f"  {name}")
        rep.line(f"    water face {wf / 1e6:7.4f} MPa ({wf / c.FCT:6.3f} f_ct)"
                 f"; outer {of / 1e6:7.4f} ({of / c.FCT:6.3f})")
    r_cr = sh / st_c
    rep.kv("thermal / hydrostatic bending ratio", st_c / sh, ".4f")
    rep.kv("dT at which the two bendings cancel exactly (K)", 2.0 * sh / (Ep * c.ALPHA), ".3f")
    rep.kv("dT (reversed) at which tension on water face reaches f_ct (K)",
           2.0 * (c.FCT - sh) / (Ep * c.ALPHA), ".3f")
    rep.line("  along the height (cantilever, M(z) = rho g (h-z)^3/6), warm water:")
    rep.kv("free top edge: vertical stress is zero; horizontal, uniaxial (MPa)",
           E_EFF * c.ALPHA * dT / 2.0 / 1e6, ".3f")
    rep.line("   z/h   hydro water face  outer-face sum of the two pure cases  /f_ct")
    for zf in (0.0, 0.25, 0.5):
        shz = sh * (1.0 - zf) ** 3
        tot = -shz + st_c
        rep.line(f"   {zf:4.2f}   {shz / 1e6:12.4f}   {tot / 1e6:14.4f}"
                 f"  {tot / c.FCT:7.4f}")
    rep.line("")
    rep.line("e4: thermal shock, water face stepped by 18 K, far face fixed, free plate")
    x = np.linspace(0.0, T_WALL, 1501)
    rep.line("  t (d)  surface (MPa)  /f_ct  far face (MPa)  sqrt(a t) (m)")
    best = (0.0, 0.0)
    for td in (0.02, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0):
        T = shock_profile(x, td)
        s = m.thermal_stress_free(x, T, E_EFF, c.NU, c.ALPHA)
        rep.line(f"  {td:6.2f}  {s[0] / 1e6:9.4f}  {s[0] / c.FCT:8.4f}  "
                 f"{s[-1] / 1e6:9.4f}  {math.sqrt(A_DAY * td):9.4f}")
    for td in np.linspace(0.01, 20.0, 2000):
        T = shock_profile(x, float(td))
        s = m.thermal_stress_free(x, T, E_EFF, c.NU, c.ALPHA)
        if abs(s[-1]) > abs(best[1]):
            best = (float(td), float(s[-1]))
    rep.kv("largest far-face stress (MPa)", best[1] / 1e6, ".4f")
    rep.kv("at time (d)", best[0], ".3f")
    rep.kv("surface stress at t -> 0: E'_eff alpha dT (MPa)", Ep * c.ALPHA * dT / 1e6, ".4f")
    rep.kv("steady linear-gradient bound E'_eff alpha dT/2 (MPa)", st_c / 1e6, ".4f")
    Tinf = shock_profile(x, 200.0)
    rep.kv("steady linear profile reached: max |T - line| (K) at 200 d",
           float(np.max(np.abs(Tinf - (TW + (TA - TW) * x / T_WALL)))), ".2e")
    rep.line("  force balance of the shock stress (free plate): integral of sigma over x")
    def force_parts(td):
        T = shock_profile(x, td)
        s_ = m.thermal_stress_free(x, T, E_EFF, c.NU, c.ALPHA)
        pos_ = float(np.trapezoid(np.where(s_ > 0, s_, 0.0), x))
        neg_ = float(np.trapezoid(np.where(s_ < 0, s_, 0.0), x))
        flips = np.where(np.diff(np.sign(s_)) != 0)[0]
        return neg_, pos_, [float(x[i + 1]) for i in flips]
    for td in (0.1, 0.3, 0.5, 0.7, 1.0, 2.0, 3.0):
        neg, pos, zs = force_parts(td)
        rep.line(f"    t {td:4.1f} d: compression {neg / 1e3:9.3f}, "
                 f"tension {pos / 1e3:9.3f} kN/m")
        rep.line(f"      net {(pos + neg) / 1e3:9.5f} kN/m, zero crossings "
                 "at x (m): " + ", ".join(f"{z:6.4f}" for z in zs))
    best_f = (0.0, 0.0)
    for td in np.linspace(0.05, 3.0, 296):
        neg, pos, zs = force_parts(float(td))
        if abs(neg) > abs(best_f[1]):
            best_f = (float(td), neg)
    rep.kv("largest compressive force over a 0.01 d scan (kN/m)", best_f[1] / 1e3, ".3f")
    rep.kv("at time (d)", best_f[0], ".2f")
    rep.line("")
    rep.line("f4: warm-up of the gamma-heated wall (mid case, 1 MeV)")
    mu_cm = c.mu33("concrete", "1MeV")
    q0 = m.heating_rate(c.GAM["psi_mid_MeV_cm2_s"], m.muen_conc_cm())
    xx = np.linspace(0.0, T_WALL, 1501)
    Tss = m.T_profile(xx, T_WALL, TW, TA, q0, c.K_C, mu_cm * 100.0)
    rep.kv("q0 (W/m3)", q0, ".3f")
    rep.kv("steady maximum (C)", float(Tss.max()), ".4f")
    rep.kv("at depth (m)", float(xx[np.argmax(Tss)]), ".4f")
    rep.line("  t (d)   T at hot point (C)  gap (K)  fraction of rise")
    ihot = int(np.argmax(Tss))
    T0 = TA
    for td in (0.1, 0.5, 1.0, 2.0, 3.141, 5.0, 10.0, 20.0):
        T = warmup_profile(xx, td, q0, mu_cm * 100.0)
        rep.line(f"  {td:6.3f}  {T[ihot]:12.4f}  {Tss[ihot] - T[ihot]:9.4f}"
                 f"  {(T[ihot] - T0) / (Tss[ihot] - T0):9.4f}")
    rep.kv("e-folding of the last mode: tau_1 (d)", TAU1, ".4f")
    gap0 = Tss[ihot] - T0
    tt = None
    for td in np.linspace(0.05, 40.0, 800):
        if Tss[ihot] - warmup_profile(xx, float(td), q0, mu_cm * 100.0)[ihot] < 0.01 * gap0:
            tt = float(td)
            break
    rep.kv("gap at the hot point at t = 0 (K)", gap0, ".4f")
    rep.kv("first time the gap is below 1 percent of that (d)", tt, ".2f")
    rep.kv("same, in units of tau_1", tt / TAU1, ".3f")
    Tss0 = m.T_profile(xx, T_WALL, TW, TA, 0.0, c.K_C, mu_cm * 100.0)
    ex_ss = float(Tss[ihot] - Tss0[ihot])
    rep.kv("steady wall without heating at that depth (C)", float(Tss0[ihot]), ".4f")
    rep.kv("steady excess due to the gamma heating (K)", ex_ss, ".4f")
    rep.line("  t (d)   excess of the heated wall over the unheated one (K)   fraction")
    for td in (0.1, 0.5, 1.0, 2.0, 3.141, 5.0, 10.0, 20.0):
        e1 = (warmup_profile(xx, td, q0, mu_cm * 100.0)[ihot]
              - warmup_profile(xx, td, 0.0, mu_cm * 100.0)[ihot])
        rep.line(f"  {td:6.3f}   {e1:10.4f}                         {e1 / ex_ss:9.4f}")
    t95 = None
    for td in np.linspace(0.01, 40.0, 4000):
        e1 = (warmup_profile(xx, float(td), q0, mu_cm * 100.0)[ihot]
              - warmup_profile(xx, float(td), 0.0, mu_cm * 100.0)[ihot])
        if e1 >= 0.95 * ex_ss:
            t95 = float(td)
            break
    rep.kv("first time the excess reaches 95 percent of steady (d)", t95, ".3f")
    rep.kv("same, in units of tau_1", t95 / TAU1, ".3f")
    rep.line("")
    rep.line("  photon effect by depth: share of its final value after a step in power,")
    rep.line("  and day of 95 percent (what is left after a stop = 1 - share)")
    hrs = (1.0, 4.0, 6.0, 12.0, 24.0)
    ess = Tss - Tss0
    grid = np.concatenate([np.array(hrs) / 24.0, np.arange(0.05, 14.0, 0.05)])
    ex = np.array([warmup_profile(xx, float(q), q0, mu_cm * 100.0)
                   - warmup_profile(xx, float(q), 0.0, mu_cm * 100.0) for q in grid])
    rep.line("  depth (m) " + " ".join(f"{q:5.0f} h" for q in hrs) + "   95 % (d)")
    for dep in (0.0733, 0.10, 0.20, 0.50, 1.00):
        i = int(np.argmin(abs(xx - dep)))
        fr = ex[:, i] / ess[i]
        d95 = float(np.interp(0.95, fr[len(hrs):], grid[len(hrs):]))
        rep.line(f"  {dep:7.3f}   " + " ".join(f"{v:7.3f}" for v in fr[:len(hrs)]) + f"   {d95:6.2f}")
    fr = np.trapezoid(ex, xx, axis=1) / np.trapezoid(ess, xx)
    rep.line("  mean      " + " ".join(f"{v:7.3f}" for v in fr[:len(hrs)])
             + f"   {float(np.interp(0.95, fr[len(hrs):], grid[len(hrs):])):6.2f}")
    rep.line("")
    rep.line("  heat flow through the faces during the warm-up (W/m2, + = leaving the wall)")
    rep.line("  t (d)   water face   air face   absorbed q0(1-e^-mu t)/mu   stored rate")
    absorbed = q0 / (mu_cm * 100.0) * (1.0 - math.exp(-mu_cm * 100.0 * T_WALL))
    signchange = None
    prev = None
    for td in (0.001, 0.01, 0.1, 0.3, 0.5, 1.0, 2.0, 3.141, 5.0, 10.0, 20.0, 60.0):
        s0, s1 = warmup_face_slopes(td, q0, mu_cm * 100.0)
        qw = c.K_C * s0
        qa = -c.K_C * s1
        rep.line(f"  {td:7.3f}  {qw:9.3f}  {qa:9.3f}   {absorbed:9.3f}"
                 f"             {absorbed - qw - qa:9.3f}")
    for td in np.linspace(0.001, 3.0, 3000):
        s0, _ = warmup_face_slopes(float(td), q0, mu_cm * 100.0)
        if s0 > 0.0:
            signchange = float(td)
            break
    rep.kv("water face turns from absorbing to releasing heat at t (d)", signchange, ".3f")
    rep.line("")
    rep.line("i3: the explicit scheme for the 2 m slab, Fo = a dt/dx2 = 0.4")
    rows = []
    for nx in (10, 20, 40, 80):
        pk, nt = fd_peak(2.0, nx)
        dx = 2.0 / nx
        rows.append((nx, dx, nt, pk))
        rep.line(f"  nx {nx:3d} dx {dx:6.4f} m steps {nt:6d} "
                 f"dt {12.0 / nt:.5f} d peak {pk:9.5f} K")
    pk_series, _ = m.peak_midplane(2.0, A_DAY, m.adiabatic_rise(
        c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"], c.RHO_C, c.CP),
        c.HYD["tau_hydration_d"])
    rep.kv("series peak, 2 m (K)", pk_series, ".5f")
    for i in range(len(rows) - 2):
        d1 = rows[i][3] - rows[i + 1][3]
        d2 = rows[i + 1][3] - rows[i + 2][3]
        r = d1 / d2
        rep.line(f"  grids {rows[i][0]}/{rows[i + 1][0]}/{rows[i + 2][0]}:"
                 f" differences {d1:8.5f} {d2:8.5f}")
        rep.line(f"    r {r:6.3f}  log2 r {math.log2(r):6.3f}"
                 f"  error estimate {d2 / (r - 1):8.5f} K")
    d1 = rows[1][3] - rows[2][3]
    d2 = rows[2][3] - rows[3][3]
    r = d1 / d2
    ext = rows[3][3] - d2 / (r - 1)
    rep.kv("Richardson extrapolated peak from 20/40/80 (K)", ext, ".5f")
    rep.kv("series minus extrapolated (K)", pk_series - ext, ".5f")
    rep.line("  explicit scheme at nx = 20 for several Fo (largest |theta| in K)")
    dTinf = m.adiabatic_rise(c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"],
                             c.RHO_C, c.CP)
    for fo in (0.40, 0.49, 0.51, 0.60):
        nxx = 20
        dxx = 2.0 / nxx
        dtt = fo * dxx ** 2 / A_DAY
        th = np.zeros(nxx + 1)
        nt = int(math.ceil(12.0 / dtt))
        big = 0.0
        for it in range(nt):
            t0 = it * dtt
            src = dTinf / c.HYD["tau_hydration_d"] * math.exp(-t0 / c.HYD["tau_hydration_d"])
            lap = np.zeros_like(th)
            lap[1:-1] = (th[2:] - 2 * th[1:-1] + th[:-2]) / dxx ** 2
            th = th + dtt * (A_DAY * lap + src)
            th[0] = th[-1] = 0.0
            big = max(big, float(np.max(np.abs(th))))
        rep.line(f"    Fo {fo:4.2f}: steps {nt:5d}, largest |theta| {big:12.4e}")
    rep.line("  largest stable explicit step: dt_max = dx2/(2a) (d)")
    for nx in (10, 20, 40, 80):
        dx = 2.0 / nx
        rep.line(f"    nx {nx:3d}: dt_max {dx * dx / (2 * A_DAY):.5f} d, used {0.4 * dx * dx / A_DAY:.5f} d")
    rep.line("")
    rep.line("i4: film number for the 2 m slab, half thickness 1 m")
    for hf in (5.0, 10.0, 50.0, 1000.0):
        bi = hf * (2.0 / 2.0) / c.K_C
        rep.line(f"  hf {hf:7.1f} W/m2K: Bi = hf H/(2 k) = {bi:8.3f}")
    rcp = c.RHO_C * c.CP
    diffs = []
    face_vals = []
    for hf in (5.0, 10.0, 50.0):
        ts, mids, faces = m.slab_fd_robin(2.0, A_DAY, m.adiabatic_rise(
            c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"], c.RHO_C, c.CP),
            c.HYD["tau_hydration_d"], 12.0, hf, rcp, 40)
        i = int(np.argmax(mids))
        diffs.append(float(mids[i] - faces[i]))
        face_vals.append(float(faces[i]))
        rep.line(f"  hf {hf:5.1f}: core peak {mids[i]:8.4f} K at {ts[i]:5.2f} d,"
                 f" face {faces[i]:7.4f}")
        rep.line(f"    face/core {faces[i] / mids[i]:6.4f}, face flux hf*theta"
                 f" {hf * faces[i]:8.3f} W/m2, k/hf {c.K_C / hf:6.3f} m")
    rep.line("")
    rep.line("  surface-node stability of the film scheme (dt = 0.3 dx^2/a, hf = 50):")
    rep.line("  (interior Fo = 0.3 is fine; the face node has its own limit)")
    dTinf = m.adiabatic_rise(c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"],
                             c.RHO_C, c.CP)
    for nxx in (10, 20, 24, 26, 27, 28, 29, 30, 40):
        ts_, mids_, faces_ = m.slab_fd_robin(2.0, A_DAY, dTinf, c.HYD["tau_hydration_d"],
                                             12.0, 50.0, rcp, nxx)
        bic = 50.0 * (2.0 / nxx) / c.K_C
        rep.line(f"    nx {nxx:3d}: hf dx/k {bic:6.3f}, max |face| {float(np.max(np.abs(faces_))):10.3e} K")
    rep.line("")
    rep.line("  surface tension from the core-face difference dTd:")
    rep.line("    linear profile (lesson e2): E'_eff alpha dTd / 2")
    rep.line("    parabolic profile, symmetric free plate: E'_eff alpha (2/3) dTd")
    rep.kv("same, parabolic, hf 10, with E of day 3 in place of 28 GPa (MPa)",
           Ep * c.ALPHA * diffs[1] * 2 / 3 / 1e6 * c.YOUNG["E_GPa"][2] / c.MECH["E_GPa"], ".2f")
    for hf, dd, f0 in zip((5.0, 10.0, 50.0), diffs, (0.0, 0.0, 0.0)):
        s1 = Ep * c.ALPHA * dd / 2.0
        s2 = Ep * c.ALPHA * dd * 2.0 / 3.0
        rep.line(f"    hf {hf:4.1f} dTd {dd:7.3f} K: linear {s1 / 1e6:6.3f} MPa "
                 f"({s1 / c.FCT:5.3f} f_ct)")
        rep.line(f"                          parabolic {s2 / 1e6:6.3f} MPa "
                 f"({s2 / c.FCT:5.3f} f_ct)")
    rep.line("  face slope check: hf theta_face / k  against  2 dTd / L (L = H/2 = 1 m)")
    for hf, fc in zip((5.0, 10.0, 50.0), face_vals):
        dd = diffs[[5.0, 10.0, 50.0].index(hf)]
        rep.line(f"    hf {hf:4.1f}: {hf * fc / c.K_C:7.2f} K/m against "
                 f"{2.0 * dd:7.2f} K/m")
    rep.line("")
    rep.line("d4: higher sloshing modes, 10 m x 7 m pool, flat S_a = 0.1 g (assumed)")
    L_, h_ = c.POOL["half_length_m"] if "half_length_m" in c.POOL else 5.0, 7.0
    sa = 0.1
    g_ = m.g_n()
    cum = 0.0
    m1 = m.mass_mode_ratio(1, L_, h_)
    rep.line("  n  m_n/M  m_n/m_1  1/(2n-1)^3  T_n  T_n/T_1  eta_n  eta_n/eta_1")
    eta1 = None
    for n in range(1, 9):
        mn = m.mass_mode_ratio(n, L_, h_)
        Tn = m.period_mode(n, L_, h_)
        en = m.gamma_mode(n, L_, h_) * sa * g_ / m.omega_mode(n, L_, h_) ** 2
        closed = 8.0 * L_ / math.pi ** 2 / (2 * n - 1) ** 2 * sa
        if eta1 is None:
            eta1 = en
        cum += mn
        rep.line(f"  {n}  {mn:8.6f}  {mn / m1:8.5f}  {1.0 / (2 * n - 1) ** 3:10.6f}"
                 f"  {Tn:6.4f}  {Tn / m.period_mode(1, L_, h_):6.4f}  {en:7.5f}"
                 f"  {en / eta1:7.5f}")
        rep.line(f"     closed form 8L/(pi^2 (2n-1)^2) S_a/g = {closed:8.5f} m")
    tot = 1.0 - m.mass_impulsive_ratio_series(L_, h_)
    rep.kv("sum of all m_n/M (n=1..inf)", tot, ".6f")
    for N in (1, 2, 3, 4, 8):
        part = sum(m.mass_mode_ratio(n, L_, h_) for n in range(1, N + 1))
        rep.line(f"  first {N} modes carry {part:8.6f} of M; tail {tot - part:9.6f}; "
                 f"tail/total {(tot - part) / tot:7.4f}")
    cat = sum((-1.0) ** (n + 1) / (2 * n - 1) ** 2 for n in range(1, 200001))
    rep.kv("Catalan sum  sum (-1)^(n+1)/(2n-1)^2", cat, ".6f")
    rep.kv("signed sum of wall rises / first mode", cat / 1.0, ".6f")
    rep.kv("eta_1 (m)", eta1, ".5f")
    rep.kv("signed sum of wall rises (m)", eta1 * cat, ".5f")
    rep.kv("absolute-sum bound = L S_a/g (m)", L_ * sa, ".5f")
    rep.kv("absolute-sum / first mode (= pi^2/8)", math.pi ** 2 / 8.0, ".6f")
    vc = [m.mass_mode_ratio(n, L_, h_) * 280.0e3 * sa * g_ / 1e3 for n in range(1, 5)]
    rep.line("  convective shear per mode (kN): " + ", ".join(f"{v:.3f}" for v in vc))
    rep.kv("SRSS of modes 1-4 (kN)", math.sqrt(sum(v * v for v in vc)), ".4f")
    rep.kv("SRSS(1-4) / mode 1", math.sqrt(sum(v * v for v in vc)) / vc[0], ".6f")
    rep.kv("absolute sum of modes 1-4 / mode 1", sum(vc) / vc[0], ".6f")
    rep.save("companion/ch46/expected/l_extra.txt")


if __name__ == "__main__":
    run()
