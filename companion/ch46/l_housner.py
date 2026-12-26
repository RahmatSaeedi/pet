"""Lessons d1-d3: impulsive and convective loads of a rectangular pool
(exact potential-flow modal series, Housner's simplified closed forms as a
comparison, an independent finite-difference solution).  Output:
expected/l_housner.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m


def modal_table(L, h, nmax=4):
    rows = []
    for n in range(1, nmax + 1):
        rows.append([n, m.k_n(n, L), m.omega_mode(n, L, h), m.period_mode(n, L, h),
                     m.mass_mode_ratio(n, L, h), m.gamma_mode(n, L, h),
                     m.convective_height_wall(n, h, L)])
    return rows


def fd_study(L, h):
    """three grids, Richardson estimate of the finite-difference error"""
    grids = [(20, 28), (40, 56), (80, 112)]
    v = [m.fd_impulsive_mass_ratio(L, h, nx, nz) for nx, nz in grids]
    r = (v[0] - v[1]) / (v[1] - v[2])
    est = (v[1] - v[2]) / (r - 1.0)
    return grids, v, r, est


def run():
    L, h, b = c.POOL["half_length_m"], c.POOL["depth_m"], c.POOL["width_m"]
    g = m.g_n()
    rep = Report()
    rep.line("Lessons d1-d3: pool 2L = %.1f m long, h = %.1f m deep, b = %.1f m wide" % (2 * L, h, b))
    M1 = 2.0 * m.RHO_W * L * h          # kg per metre of width
    rep.kv("water mass per metre of width (t/m)", M1 / 1e3, ".3f")
    rep.kv("total water mass M (t)", M1 * b / 1e3, ".2f")
    rep.line("")
    rep.line("sloshing modes (n, k_n 1/m, omega rad/s, T s, m_n/M, Gamma_n, h_n m)")
    for n, k, w, T, mm, gam, hh in modal_table(L, h):
        rep.line(f"{n:2d} {k:8.4f} {w:8.4f} {T:8.4f} {mm:9.6f} {gam:8.4f} {hh:7.4f}")
    mi = m.mass_impulsive_ratio_series(L, h)
    rep.line("")
    rep.kv("M_i/M exact series", mi, ".6f")
    rep.kv("sum of m_n/M, n=1..20000", sum(m.mass_mode_ratio(n, L, h) for n in range(1, 20001)), ".6f")
    rep.kv("M_i/M + sum m_n/M", mi + sum(m.mass_mode_ratio(n, L, h) for n in range(1, 20001)), ".8f")
    rep.line("")
    grids, v, r, est = fd_study(L, h)
    rep.line("independent finite-difference route (Laplace for the impulsive pressure)")
    for (nx, nz), val in zip(grids, v):
        rep.line(f"  grid {nx:3d} x {nz:3d}: M_i/M = {val:.6f}")
    rep.kv("  convergence ratio r", r, ".3f")
    rep.kv("  Richardson error estimate, finest", est, ".2e")
    import math as _m
    rep.kv("  observed order log2 r", _m.log2(r), ".3f")
    rep.kv("  estimate if r = 4 were assumed, finest", abs(v[-2] - v[-1]) / 3.0, ".2e")
    rep.kv("  actual error of finest (series is exact)", abs(mi - v[-1]), ".2e")
    rep.kv("  exact series minus finest grid", mi - v[-1], ".2e")
    rep.line("")
    m0, m1q, w1q = m.housner_quoted(L, h)
    rep.line("approximate closed forms of Housner (1957) against the exact series")
    rep.kv("M0/M quoted", m0, ".5f")
    rep.kv("M0/M exact (M_i)", mi, ".5f")
    rep.kv("M0/M quoted vs exact (exact base, %)", (m0 - mi) / mi * 100, ".2f")
    rep.kv("M1/M quoted", m1q, ".5f")
    rep.kv("m_1/M exact", m.mass_mode_ratio(1, L, h), ".5f")
    rep.kv("M1/M quoted vs exact (exact base, %)", (m1q - m.mass_mode_ratio(1, L, h)) / m.mass_mode_ratio(1, L, h) * 100, ".2f")
    rep.kv("M0+M1 quoted (should be 1 if consistent)", m0 + m1q, ".5f")
    rep.kv("omega_1 quoted (rad/s)", w1q, ".5f")
    rep.kv("omega_1 exact (rad/s)", m.omega_mode(1, L, h), ".5f")
    rep.kv("omega quoted vs exact (exact base, %)", (w1q - m.omega_mode(1, L, h)) / m.omega_mode(1, L, h) * 100, ".3f")
    rep.line("")
    rep.line("aspect-ratio study: h/L, M_i/M exact, M0/M quoted, m1/M exact, M1/M quoted")
    for hl in (0.5, 1.0, 1.4, 2.0, 3.0):
        hh = hl * L
        a_ = m.mass_impulsive_ratio_series(L, hh)
        q0, q1, _ = m.housner_quoted(L, hh)
        rep.line(f"  {hl:4.1f}  {a_:8.5f}  {q0:8.5f}  {m.mass_mode_ratio(1, L, hh):8.5f}  {q1:8.5f}")
    rep.line("shallow limit h/L -> 0: force on one wall / (rho a h^2)")
    hh = 0.005 * L
    ex_ = m.mass_impulsive_ratio_series(L, hh, 200000) * L / hh
    ho_ = m.housner_quoted(L, hh)[0] * L / hh
    rep.line(f"  exact {ex_:.4f}  Housner {ho_:.4f} (1/sqrt3 = {1 / math.sqrt(3):.4f})  excess {100 * (ho_ / ex_ - 1):.1f} %")
    x_ = math.sqrt(3.0) * L / h
    rep.kv("pressure at the base, Housner form, 0.30 g (kPa)",
           1000.0 * 0.3 * g * h * math.sqrt(3.0) / 2.0 * math.tanh(x_) / 1e3, ".2f")
    rep.line("")
    sai = c.SEIS["sa_impulsive_g"] * g
    rep.line("impulsive wall pressure for a = %.2f g (kPa), hydrostatic for comparison" % c.SEIS["sa_impulsive_g"])
    rep.line("height above base z' (m)   p_imp   p_hydro")
    for zp in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0):
        rep.line(f"{zp:12.1f}  {m.p_imp_profile(zp, L, h, sai) / 1e3:8.3f}  {m.p_hydro(h - zp) / 1e3:8.3f}")
    Fi = m.impulsive_wall_force(L, h, sai)
    Mi_ = m.impulsive_wall_moment(L, h, sai)
    rep.kv("impulsive force, one wall (kN/m)", Fi / 1e3, ".3f")
    rep.kv("check: M_i a / 2 per metre (kN/m)", mi * M1 * sai / 2 / 1e3, ".3f")
    rep.kv("height of resultant, wall only (m)", Mi_ / Fi, ".4f")
    rep.kv("height / depth", Mi_ / Fi / h, ".4f")
    rep.line("")
    sac = c.SEIS["sa_convective_g"]
    eta = m.eta_wall_max(L, sac)
    rep.kv("first-mode surface rise at wall (m)", eta, ".4f")
    rep.kv("freeboard (m)", c.SEIS["freeboard_m"], ".2f")
    rep.kv("rise / freeboard", eta / c.SEIS["freeboard_m"], ".3f")
    Vi = mi * M1 * b * sai
    Vc = m.mass_mode_ratio(1, L, h) * M1 * b * sac * g
    rep.kv("impulsive base shear V_i (kN)", Vi / 1e3, ".2f")
    rep.kv("convective base shear V_c (kN)", Vc / 1e3, ".2f")
    rep.kv("sum V_i + V_c (kN)", (Vi + Vc) / 1e3, ".2f")
    rep.kv("SRSS (kN)", math.hypot(Vi, Vc) / 1e3, ".2f")
    rep.line("")
    rep.line("sensitivity to the convective spectral acceleration S_ac (in g)")
    rep.line("  S_ac    eta (m)  eta/free   V_c (kN)  SRSS (kN)  SRSS/V_i")
    for s in (0.05, 0.10, 0.15, 0.20):
        e2 = m.eta_wall_max(L, s)
        v2 = m.mass_mode_ratio(1, L, h) * M1 * b * s * g
        rep.line(f"  {s:4.2f}  {e2:8.4f}  {e2 / c.SEIS['freeboard_m']:8.3f}  {v2 / 1e3:9.2f}"
                 f"  {math.hypot(Vi, v2) / 1e3:9.2f}  {math.hypot(Vi, v2) / Vi:8.4f}")
    rep.line("")
    rep.line("period of the first mode against the half-length L (h = 7 m)")
    rep.line("  L (m)   T_1 (s)   m_1/M")
    for LL in (2.5, 5.0, 10.0):
        rep.line(f"  {LL:5.1f}  {m.period_mode(1, LL, h):8.4f}  {m.mass_mode_ratio(1, LL, h):8.5f}")
    rep.line("deep-water limit of the first-mode mass, 32 rho L^2 b / pi^3 (t)")
    mlim = 32.0 * 1000.0 * L ** 2 * b / math.pi ** 3 / 1e3
    rep.kv("m_1 limit (t)", mlim, ".2f")
    rep.kv("V_c at the limit (kN)", mlim * 1e3 * sac * g / 1e3, ".2f")
    rep.save("companion/ch46/expected/l_housner.txt")


if __name__ == "__main__":
    run()
