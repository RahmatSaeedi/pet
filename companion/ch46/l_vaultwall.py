"""Chapter 46: the vault wall of Chapter 34 while its own cement heats it, and after.

One-dimensional wall, hydration heat released with one exponential, both faces cooled by
air through a film coefficient. Every run goes on until the mean excess temperature is
below 0.5 % of its own peak, so no result depends on a run window.
"""
import csv
import math
import os

import numpy as np

import common as c
from common import ROOT, Report, m as M

T_WALL = c.T_VAULT
H_F = c.POUR["film_W_m2K"]
RESTRAINT, RELAX = c.RESTR["R"], c.RESTR["relaxation"]
AGE = np.array([0.0] + c.YOUNG["age_d"])
E_GPA = np.array([0.0] + c.YOUNG["E_GPa"])
FCT = np.array([0.0] + c.YOUNG["f_t_MPa"])
SEC_A = 365.25 * 86400.0


def strain_capacity(t):
    """tensile strain at cracking (1e-6) against age: straight line in ln t through 3 and 28 d."""
    a, b = c.RESTR["strain_capacity_3d"] * 1e6, c.RESTR["strain_capacity_28d"] * 1e6
    return float(np.interp(np.log(t), np.log([3.0, 28.0]), [a, b]))


def solve(L, k, rhocp, dT_inf, tau_h, h_f=H_F, n=60, stop=0.005, two_faces=True, dt=0.01, sink=0.0):
    """Heat balance of n slices (Crank-Nicolson, stable for every film); times in days, excess
    temperature in K. Runs until the mean excess is below `stop` of its own peak.
    two_faces False: the face at x = 0 is insulated (then L is the full depth of a block).
    sink: loss through the side faces, 1/d, times the local excess (blocks only)."""
    a = k / rhocp * 86400.0
    dx = L / n
    fo = a * dt / dx ** 2
    bi = h_f * dx / k
    A = np.zeros((n + 1, n + 1))
    for i in range(1, n):
        A[i, i - 1:i + 2] = 1, -2, 1
    A[n, n - 1:n + 1] = 2, -2 - 2 * bi
    A[0, 0:2] = (-2 - 2 * bi if two_faces else -2), 2
    I = np.eye(n + 1)
    A = A - sink * dt / fo * I
    left = np.linalg.inv(I - 0.5 * fo * A)
    B = left @ (I + 0.5 * fo * A)
    one = left @ np.ones(n + 1)
    w = np.ones(n + 1)
    w[0] = w[-1] = 0.5
    th, t, peak = np.zeros(n + 1), 0.0, 0.0
    ts, keep = [0.0], [th]
    while True:
        th = B @ th + dT_inf * (np.exp(-t / tau_h) - np.exp(-(t + dt) / tau_h)) * one
        t += dt
        ts.append(t)
        keep.append(th)
        m = float(w @ th) / n
        peak = max(peak, m)
        if t > 5 * tau_h and m < stop * peak:
            break
    P = np.array(keep)
    return np.array(ts), P, P @ w / n


def held_stress(t, mean, alpha, R=RESTRAINT, relax=RELAX):
    """Stress of a held wall (MPa): each step of the mean temperature with the modulus of that age."""
    E = np.interp(t, AGE, E_GPA) * 1e3
    d = np.diff(mean)
    Em = 0.5 * (E[1:] + E[:-1])
    return np.concatenate([[0.0], np.cumsum(-relax * R * alpha * Em * d)])


def report(L, n=60, h_f=H_F, tau_h=None, R=RESTRAINT):
    k, rho, cp = c.K_C, c.RHO_C, c.CP
    th = tau_h or c.HYD["tau_hydration_d"]
    dT = M.adiabatic_rise(c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"], rho, cp)
    t, P, mean = solve(L, k, rho * cp, dT, th, h_f=h_f, n=n)
    mid = P[:, n // 2]
    face = P[:, -1]
    diff = mid - face
    i, j, m = mid.argmax(), diff.argmax(), mean.argmax()
    s = held_stress(t, mean, c.ALPHA, R)
    f = np.interp(t, AGE, FCT)
    over = np.where((s > f) & (t > t[m]))[0]
    at = lambda x, y: float(np.interp(x, t, y))
    return dict(L=L, t=t, P=P, mid=mid, face=face, mean=mean, diff=diff, stress=s,
                peak=mid[i], t_peak=t[i], mean_peak=mean[m], t_mean=t[m], dmax=diff[j], t_dmax=t[j],
                held14=RELAX * R * c.ALPHA * (mean[m] - at(14, mean)) * 1e6, mean14=at(14, mean), mid14=at(14, mid), face14=at(14, face), t_end=t[-1],
                t_half=float(t[m + np.where(mean[m:] < 0.5 * mean[m])[0][0]]),
                t_tenth=float(t[m + np.where(mean[m:] < 0.1 * mean[m])[0][0]]),
                strain=RELAX * R * c.ALPHA * mean[m] * 1e6, s_end=s[-1], s14=at(14, s),
                t_crack=float(t[over[0]]) if len(over) else None, dT_inf=dT)


def block():
    """Tia et al. (2010) block, Mix 1: two numbers (heat, time constant) fitted to the PEAK only."""
    b = c.BLOCK
    U = 1.0 / (b["polystyrene_m"] / b["k_polystyrene"] + b["plywood_m"] / b["k_plywood"] + 1.0 / b["film_W_m2K"])
    D, rc = b["depth_m"], b["rhocp_J_m3K"]
    sink = 4.0 * U / D / rc * 86400.0
    n = 40

    def run(dT, th):
        t, P, _ = solve(D, b["k_W_mK"], rc, dT, th, h_f=b["film_W_m2K"], n=n, two_faces=False, sink=sink, dt=0.005)
        return t * 24.0, P[:, n // 2], P

    peak, tp = b["centre_C"][0] - b["ambient_C"], b["t_h"][0]
    best = None
    for th in np.arange(0.10, 0.45, 0.01):
        t, y, _ = run(1.0, th)                     # linear in the heat
        e = abs(t[y.argmax()] - tp)
        if best is None or e < best[0]:
            best = (e, th, peak / y.max())
    _, th, dT = best
    t, y, P = run(dT, th)
    w = np.ones(n + 1)
    w[0] = w[-1] = 0.5
    side = np.trapezoid(P @ w / n, t / 24.0) * sink          # K of the mean, lost through the sides
    made = dT * (1.0 - math.exp(-t[-1] / 24.0 / th))
    rows = [(h, b["ambient_C"] + float(np.interp(h, t, y)), T) for h, T in zip(b["t_h"], b["centre_C"])]
    return dict(U=U, sink=sink, tau=th, dT=dT, rows=rows, t=t, y=y + b["ambient_C"], t_peak=float(t[y.argmax()]),
                side_share=float(side / made))


def wcsv(name, head, rows):
    p = os.path.join(ROOT, "diagrams", "data", name)
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def run():
    rep = Report()
    KEYS = ("peak", "t_peak", "mean_peak", "t_mean", "dmax", "t_dmax", "mid14", "face14", "mean14", "t_half",
            "t_tenth", "t_end", "strain", "held14", "s14", "s_end")
    rep.line("Vault wall after the pour (thickness: Chapter 34)")
    rep.line("each run ends when the mean excess is below 0.5 % of its peak")
    Ls = sorted(c.POUR["compare_thickness_m"] + [T_WALL])
    R0 = {}
    for L in Ls:
        d = R0[L] = report(L)
        rep.line(f"L = {L:5.3f} m")
        for q in range(0, len(KEYS), 4):
            rep.line(" " + " ".join(f"{k:>9} {d[k]:8.3f}" for k in KEYS[q:q + 4]))
    d = R0[T_WALL]
    a = M.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400.0
    rep.kv("vault wall thickness (m)", T_WALL, ".4f")
    rep.kv("t^2/(pi^2 a) (d)", T_WALL ** 2 / math.pi ** 2 / a, ".3f")
    rep.kv("strain capacity at 14 d (1e-6)", strain_capacity(14.0), ".2f")
    rep.kv("R at which held strain at 14 d reaches capacity", RESTRAINT * strain_capacity(14.0) / d["held14"], ".3f")
    rep.kv("R at which final held strain reaches capacity at 28 d", RESTRAINT * strain_capacity(28.0) / d["strain"], ".3f")
    rep.line("one change at a time (vault wall)")
    for lab, kw in (("film 5", dict(h_f=5.0)), ("film 20", dict(h_f=20.0)), ("tau 1.0 d", dict(tau_h=1.0)),
                    ("tau 2.5 d", dict(tau_h=2.5)), ("grid 120", dict(n=120))):
        e = report(T_WALL, **kw)
        rep.line(f"  {lab:<10} peak {e['peak']:7.3f} mean {e['mean_peak']:7.3f} diff {e['dmax']:7.3f}")
        rep.line(f"  {'':<10} mean14 {e['mean14']:7.3f} strain {e['strain']:7.2f} held14 {e['held14']:7.2f}")
    rep.line("two cooling faces with film: exact slowest time constant (d)")
    tc = [M.film_time_constant(L, c.K_C, a, H_F) for L in (0.3, T_WALL)]
    rep.line(f"  0.30 m {tc[0]:.3f}   vault {tc[1]:.3f}   ratio {tc[1] / tc[0]:.1f}")
    ts_ = [(L + 2 * c.K_C / H_F) ** 2 / math.pi ** 2 / a for L in (0.3, T_WALL)]
    rep.line(f"  short cut (t+2k/h)^2/(pi^2 a): {ts_[0]:.3f}   {ts_[1]:.3f}")
    rep.line(f"  ratio of the times to a tenth of the mean peak: {d['t_tenth'] / R0[0.3]['t_tenth']:.2f}")
    rep.line("heat balance at the time of the mean peak (share of all the heat)")
    for L in (0.3, T_WALL):
        e = R0[L]
        made = 1 - math.exp(-e["t_mean"] / c.HYD["tau_hydration_d"])
        stored = e["mean_peak"] / e["dT_inf"]
        rep.line(f"  L {L:5.3f}: day {e['t_mean']:.2f} made {made:.3f} stored {stored:.3f} left {made - stored:.3f}")
    rep.line("cracking: three concretes, tensile strain at cracking (1e-6)")
    own = c.FCT / c.E_PA * 1e6
    flo = c.YOUNG["f_t_MPa"][-1] / c.YOUNG["E_GPa"][-1] * 1e3
    rep.line(f"  lesson concrete 2.5/28 000 .. {own:.1f}")
    rep.line(f"  article (day 3, 14, 28) ..... {strain_capacity(3.):.1f} {strain_capacity(14.):.1f} {strain_capacity(28.):.1f}")
    rep.line(f"  Florida 3.303/25.213, 28 d .. {flo:.1f}")
    need = own * 1e-6 / c.ALPHA / (RELAX * RESTRAINT)
    rep.kv("fall of the mean needed, lesson concrete, K1 R = 0.26 (K)", need, ".1f")
    for L in (0.3, T_WALL):
        e = R0[L]
        rep.line(f"  L {L:5.3f}: fall of the mean to day 14 {e['mean_peak'] - e['mean14']:.2f} K, to the end {e['mean_peak']:.2f} K")
    g = RELAX * RESTRAINT * c.ALPHA * 1e6 * (d["mean_peak"] - d["mean"])
    k = d["t"] >= d["t_mean"]
    rep.kv("vault wall passes the lesson value on day", float(np.interp(own, g[k], d["t"][k])), ".1f")
    rep.kv("R with which it would pass it on day 14", RESTRAINT * own / d["held14"], ".3f")
    e = report(0.3, R=1.0)
    rep.line(f"hard test, 0.30 m fully held (R = 1): final {e['strain']:.1f}, day 14 {e['held14']:.1f}")
    rep.line("stress route: final stress at R = 0.4 and R that would reach 3.303 MPa")
    for L in (T_WALL, 3.0):
        e = R0[L]
        rep.line(f"  L {L:5.3f}: {e['s_end']:.3f} MPa, R = 1 gives {e['s_end'] / RESTRAINT:.2f}, R needed {RESTRAINT * c.YOUNG['f_t_MPa'][-1] / e['s_end']:.2f}")
    rep.line(f"  day 14, vault / thin: strain {d['held14'] / R0[0.3]['held14']:.2f}, stress {d['s14'] / R0[0.3]['s14']:.2f}")
    e = report(2.40)
    rep.line("wall of 2.40 m (exercise 14)")
    rep.line(f"  mean_peak {e['mean_peak']:.2f} t_mean {e['t_mean']:.2f} dmax {e['dmax']:.2f} strain {e['strain']:.2f} held14 {e['held14']:.2f}")
    b = block()
    rep.line(f"measured block: side U {b['U']:.3f} W/(m2 K)")
    rep.line(f"  fitted heat {b['dT']:.2f} K, fitted tau {b['tau']:.2f} d, peak at {b['t_peak']:.1f} h")
    rep.line("  h   computed  measured   excess over 23 C: computed measured  diff K  diff %")
    Ta = c.BLOCK["ambient_C"]
    for h, x, y in b["rows"]:
        rep.line(f"{h:5.0f} {x:8.2f} {y:8.1f} {x - Ta:18.2f} {y - Ta:9.1f} {x - y:8.2f} {100 * (x - y) / (y - Ta):7.1f}")
    rep.kv("share of the heat that left through the four sides", b["side_share"], ".3f")
    rep.line("radiation, upper estimates (Chapter 34: 3.21e12 n/s, 2 m, 1000 h/a)")
    S, r, En = 3.21e12, 2.0, 2.8 + 8.0
    flux = S / (4 * math.pi * (r * 100) ** 2)
    rep.kv("energy flux if all energy lands (W/m2)", S * En * 1.602177e-13 / (4 * math.pi * r * r), ".3f")
    rep.kv("neutron flux at 2 m (1/cm2 s)", flux, ".3e")
    rep.kv("neutrons per cm2 in 40 a", flux * 1000 * 3600 * 40, ".3e")
    rep.kv("hydration heat of the wall, one side (W/m2, first day mean)",
           d["dT_inf"] * (1 - math.exp(-1 / 1.5)) * c.RHO_C * c.CP * T_WALL / 2 / 86400, ".1f")
    rep.save("companion/ch46/expected/l_vaultwall.txt")
    s = slice(0, None, 10)
    wcsv("ch46-vault.csv", ("d", "mid", "face", "mean"), zip(d["t"][s], d["mid"][s], d["face"][s], d["mean"][s]))
    wcsv("ch46-block.csv", ("h", "T"), zip(b["t"][::10], b["y"][::10]))
    Lg = [0.2, 0.3, 0.4, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, T_WALL, 2.25, 2.5, 2.75, 3.0]
    wcsv("ch46-held.csv", ("L", "strain", "h14"), [(L, e["strain"], e["held14"]) for L in Lg for e in [report(L)]])
    for L, nm in ((0.3, "a"), (1.0, "b"), (T_WALL, "c"), (3.0, "d")):
        e = report(L)
        g = RELAX * RESTRAINT * c.ALPHA * 1e6 * (e["mean_peak"] - e["mean"])
        k = e["t"] >= e["t_mean"]
        wcsv(f"ch46-answer-{nm}.csv", ("d", "s"), list(zip(e["t"][k][s], g[k][s])))


if __name__ == "__main__":
    run()
