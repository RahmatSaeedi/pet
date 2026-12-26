"""Lessons c and d: orbit, frequency, isochronism, focusing, extraction.
Output: expected/orbit.txt, resonance.txt, uniform.txt, focus.txt,
extract.txt"""
from __future__ import annotations

import math

import common  # noqa: F401
from common import data, model as m, Report, write_csv

B0 = data.reg("cyclotron28.b0_centre_T")          # T (A-540)
H = data.reg("cyclotron28.rf_harmonic")           # harmonic (A-541)
VGAP = data.reg("cyclotron28.gap_voltage_MV")     # MV per crossing (A-542)


# [start: freq]
def f_rf_mhz(b0: float, h: int) -> float:
    """RF frequency (MHz) for H-minus at central field b0, harmonic h."""
    return h * m.f_cyclotron(b0, 0.0, m.MHM) / 1e6
# [end: freq]


def orbit() -> None:
    r = Report()
    r.line("Proton orbit: radius and frequency (teaching field B0 = 1.2 T)")
    rows = []
    for t in (0.1, 1.0, 5.0, 10.0, 18.0):
        g = m.gamma(t)
        rows.append([t, g, m.beta(t), m.radius(t, B0),
                     m.f_cyclotron(B0, t) / 1e6,
                     (1 - 1 / g) * 100])
    r.table(["T MeV", "gamma", "beta", "r fixed B m", "f_c MHz",
             "f drop %"], rows, [".1f", ".5f", ".4f", ".4f", ".3f", ".3f"])
    r.line()
    r.kv("f_c of a proton at 1 T", m.f_cyclotron(1.0) / 1e6, ".4f", "MHz")
    r.kv("f_c of H-minus at B0", m.f_cyclotron(B0, 0, m.MHM) / 1e6, ".4f",
         "MHz")
    r.kv("RF frequency, harmonic 4", f_rf_mhz(B0, H), ".3f", "MHz")
    r.kv("R0 = c / omega0", m.R0(B0, m.MHM), ".4f", "m")
    r.line()
    # phase slip in a fixed field
    r.line("H-minus, fixed field: RF phase lost per turn (h = 4), 40 kV/gap")
    r.line("(each turn adds 2 x 40 keV whatever the phase; the slip of a")
    r.line(" turn is the exact 2 pi h (gamma - 1) at the turn's energy)")
    slip_rows, csv = [], [[0, 0.0, 0.0, 0.0]]
    tt, cum, n = 0.0, 0.0, 0
    cross = None
    coef = math.pi * H * 2 * VGAP / m.MHM          # rad per turn^2
    marks = {38: None, 39: None, 50: None, 100: None, 150: None, 225: None}
    while tt < 18.0 - 1e-9 and n < 400:
        cum += m.phase_slip(tt) if tt > 0 else 0.0
        tt += 2 * VGAP
        n += 1
        if cross is None and math.degrees(cum) >= 90.0:
            cross = (n, tt)
        if n in marks:
            slip_rows.append([n, tt, math.degrees(cum),
                              math.degrees(coef * n * n)])
        csv.append([n, tt, math.degrees(cum), math.degrees(coef * n * n)])
    r.table(["turn", "T MeV", "cum. slip deg", "pi h dT n^2/mc2 deg"],
            slip_rows, ["d", ".2f", ".1f", ".1f"])
    r.kv("the cumulative slip passes 90 deg in turn", cross[0], "d")
    r.kv("  energy at the start of that turn", cross[1] - 2 * VGAP, ".2f",
         "MeV")
    r.kv("  energy at the end of that turn", cross[1], ".2f", "MeV")
    r.kv("program sum = (pi h dT/mc2) n (n - 1), n = 50",
         math.degrees(coef) * 50 * 49, ".2f", "deg")
    r.kv("program sum = (pi h dT/mc2) n (n - 1), n = 225",
         math.degrees(coef) * 225 * 224, ".1f", "deg")
    r.kv("hand coefficient pi h dT/mc2", math.degrees(coef), ".5f",
         "deg per turn^2")
    r.kv("hand n at 90 deg: sqrt(mc2/(2 h dT))",
         math.sqrt(m.MHM / (2 * H * 2 * VGAP)), ".1f")
    r.kv("hand T_lim = sqrt(mc2 dT/(2h))",
         math.sqrt(m.MHM * 2 * VGAP / (2 * H)), ".3f", "MeV")
    # same loop, but the gain of a turn is 2 x 40 keV x cos(phase)
    tt, ph, k = 0.0, 0.0, 0
    while ph < math.pi / 2 and k < 400:
        tt += 2 * VGAP * math.cos(ph)
        ph += m.phase_slip(tt)
        k += 1
    r.kv("with gain x cos(phase): turn reaching 90 deg", k, "d")
    r.kv("  highest energy reached", tt, ".2f", "MeV")
    r.kv("turns to 18 MeV", m.turns(18.0, VGAP), ".0f")
    r.kv("slip per turn at 18 MeV", math.degrees(m.phase_slip(18.0, H, m.MHM)), ".2f",
         "deg")
    write_csv("diagrams/data/ch28-slip.csv",
              ["turn", "T", "cum_deg", "parab_deg"], csv)
    r.save("companion/ch28/expected/orbit.txt")


def resonance() -> None:
    """Counting turns and pushes in the isochronous machine (lesson c-rf
    and the chapter's last page)."""
    r = Report()
    r.line("Resonance: turns, pushes, time, path, tolerance, bunches")
    n = int(round(m.turns(18.0, VGAP)))
    f_rev = m.f_cyclotron(B0, 0.0, m.MHM)
    t_rev = 1.0 / f_rev
    r.kv("turns to 18 MeV, 2 crossings of 40 kV", n, "d")
    r.kv("gap crossings (pushes)", 2 * n, "d")
    r.kv("revolution time, H-minus", t_rev * 1e9, ".2f", "ns")
    r.kv("time to 18 MeV", n * t_rev * 1e6, ".2f", "us")
    path = sum(2 * math.pi * m.radius_at_t((k - 0.5) * 2 * VGAP, B0, m.MHM)
               for k in range(1, n + 1))
    r.kv("path length, sum of 2 pi r at mid-turn energy", path, ".0f", "m")
    r.kv("estimate 225 x 2 pi x (2/3) x 0.50 m",
         n * 2 * math.pi * 2 / 3 * 0.50, ".0f", "m")
    dr = (m.radius_at_t(18.0, B0, m.MHM)
          - m.radius_at_t(18.0 - 2 * VGAP, B0, m.MHM)) * 1e3
    r.kv("turn separation at 18 MeV", dr, ".2f", "mm")
    tol = 1.0 / (4 * H * n)
    r.kv("frequency tolerance 1/(4 h N)", tol, ".2e")
    r.kv("field tolerance at 1.2 T", tol * B0 * 1e3, ".2f", "mT")
    i = 50e-6
    q_b = i / (H * f_rev)
    r.kv("charge per bunch, 50 uA", q_b, ".3e", "C")
    r.kv("ions per bunch", q_b / m.E_CHARGE, ".3e")
    r.kv("ions in the machine (I x time / e)", i * n * t_rev / m.E_CHARGE,
         ".3e")
    v = m.beta(18.0) * m.C
    fm = m.E_CHARGE * v * B0
    r.kv("magnetic force, 18 MeV proton in 1.2 T", fm, ".3e", "N")
    r.kv("weight of a proton", 1.67262192e-27 * 9.80665, ".3e", "N")
    r.kv("ratio", fm / (1.67262192e-27 * 9.80665), ".2e")
    r.kv("power check: 450 x 50 uA x 40 kV", 2 * n * i * VGAP * 1e6, ".0f",
         "W")
    c30 = math.cos(math.radians(30.0))
    n30 = m.turns(18.0, VGAP * c30)
    r.kv("crossing at a phase of 30 deg: turns", n30, ".1f")
    r.kv("  frequency tolerance 1/(4 h N)", 1.0 / (4 * H * n30), ".2e")
    r.kv("electric field seen by the ion, gamma v B, 18 MeV",
         m.gamma(18.0, m.MHM) * m.beta(18.0, m.MHM) * m.C
         * m.b_isochronous(m.radius_at_t(18.0, B0, m.MHM), B0, m.MHM) / 1e6,
         ".1f", "MV/m")
    r.kv("RF cycles inside the 45 deg dee", H * m.DEE_TURN, ".2f")
    r.kv("RF cycles on the way round to it", H * (1 - m.DEE_TURN), ".2f")
    # crossing by crossing: isochronous field, and a uniform field in which
    # the gain is 40 keV x cos(phase); the ion spends 1/8 turn in the dee and
    # 7/8 turn outside it
    pushes, tf, ph, tmax_f = [[0, 0.0, 0.0]], 0.0, 0.0, 0.0
    for k in range(1, 2 * n + 1):
        tf = max(tf + VGAP * math.cos(ph), 0.0)
        part = m.DEE_TURN if k % 2 else 1.0 - m.DEE_TURN
        ph += m.phase_slip(tf) * part if tf > 0 else 0.0
        tmax_f = max(tmax_f, tf)
        pushes.append([k, k * VGAP, tf])
    write_csv("diagrams/data/ch28-pushes.csv", ["k", "T", "T_fixed"], pushes)
    r.kv("uniform field, gain x cos(phase): highest energy", tmax_f, ".2f",
         "MeV")
    r.kv("uniform field: energy after 450 crossings", tf, ".2f", "MeV")
    r.save("companion/ch28/expected/resonance.txt")


def uniform_limit() -> None:
    """Highest energy in a uniform field: RF at the slow-ion frequency and
    start on the crest, against the best RF detuning (deeper box, d-iso)."""
    r = Report()
    r.line("Highest energy in a uniform field, crossing by crossing, 40 kV")
    r.line("(H-minus, one 45 deg dee: 1/8 turn inside, 7/8 turn outside)")
    d = 2 * VGAP
    a = m.track_uniform(VGAP, H)
    r.kv("RF = h f0, start on the crest", a["T"], ".3f", "MeV")
    r.kv("  reached at crossing", a["k"], "d")
    r.kv("  formula sqrt(dT mc2/(pi h))", m.t_max_crest(d, H), ".3f", "MeV")
    r.line()
    for h, parts in ((H, (m.DEE_TURN, 1 - m.DEE_TURN)), (1, (0.5, 0.5))):
        best = None
        eps0 = math.sqrt(2 * d / (math.pi * h * m.MHM))
        for i in range(-20, 21):
            for j in range(0, 61):
                eps, ph = eps0 * (1 + 0.005 * i), math.radians(60 + 0.5 * j)
                q = m.track_uniform(VGAP, h, ph, eps, parts)
                if best is None or q["T"] > best[0]["T"]:
                    best = (q, ph, eps)
        q, ph, eps = best
        r.kv(f"h = {h}: best tuning, tracked", q["T"], ".2f", "MeV")
        r.kv("  first crossing late by", math.degrees(ph), ".0f", "deg")
        r.kv("  RF below h f0 by", eps * 100, ".2f", "%")
        r.kv("  reached at crossing", q["k"], "d")
        r.kv("  formula 2 sqrt(2 mc2 dT/(pi h))", m.t_max_tuned(d, h), ".2f",
             "MeV")
        r.kv("  voltage factor for 18 MeV, best tuning",
             (18.0 / m.t_max_tuned(d, h)) ** 2, ".1f")
        r.kv("  voltage factor for 18 MeV, RF = h f0, 90 deg rule",
             (18.0 / math.sqrt(m.MHM * d / (2 * h))) ** 2, ".1f")
    r.save("companion/ch28/expected/uniform.txt")


def focusing() -> None:
    r = Report()
    r.line("Isochronous field and vertical focusing (H-minus, B0 = 1.2 T)")
    rows = []
    for t in (1.0, 5.0, 10.0, 18.0):
        g = m.gamma(t, m.MHM)
        rr = m.radius_at_t(t, B0, m.MHM)
        rows.append([t, rr, m.b_isochronous(rr, B0, m.MHM), g,
                     -(g ** 2 - 1.0)])
    r.table(["T MeV", "r m", "B mean T", "gamma", "-(g2-1)=-n.."], rows,
            [".1f", ".4f", ".4f", ".5f", ".5f"])
    r.line()
    r.line("Thomas focusing: nu_z^2 = -(gamma^2-1) + F^2 (1 + 2 tan^2 eps)")
    g = m.gamma(18.0, m.MHM)
    rows = []
    for a in (0.15, 0.20, 0.30, 0.40):
        f2 = a * a                      # square-wave: F^2 = a^2
        rows.append([a, f2, m.nu_z2(g, a), m.nu_z2(g, a, 30.0)])
    r.table(["a", "F^2", "nuz^2 straight", "nuz^2 spiral 30"], rows,
            [".2f", ".4f", "+.4f", "+.4f"])
    r.line()
    r.kv("gamma at 18 MeV (H-minus)", g, ".5f")
    r.kv("minimum hill-valley amplitude a", math.sqrt(g * g - 1), ".4f")
    r.kv("nu_r = gamma", m.nu_r(g), ".4f")
    r.kv("nu_z, a = 0.30 straight", math.sqrt(m.nu_z2(g, 0.30)), ".4f")
    r.save("companion/ch28/expected/focus.txt")


def extract() -> None:
    r = Report()
    r.line("Extraction energy vs stripping radius (isochronous, B0 = 1.2 T)")
    rows, csv = [], []
    for rr in (0.30, 0.40, 0.45, 0.48, 0.50, 0.52):
        t = m.t_at_radius(rr, B0, m.MHM)
        be = rr / m.R0(B0, m.MHM)
        dt = (m.t_at_radius(rr + 0.001, B0, m.MHM) - t) * 1e3
        rows.append([rr, t, be, dt])
    r.table(["r m", "T MeV", "beta", "dT per mm keV"], rows,
            [".2f", ".3f", ".4f", ".0f"])
    r.line()
    for t in (16.0, 17.0, 18.0):
        r.kv(f"stripping radius for {t:.0f} MeV", m.radius_at_t(t, B0,
                                                             m.MHM), ".4f",
             "m")
    p18 = m.pc(18.0, m.MHM)
    r.kv("T = p^2/2m with the exact p", p18 ** 2 / (2 * m.MHM), ".3f",
         "MeV")
    r.line()
    # proton leaving after the foil: radius of curvature in the local field
    rr = m.radius_at_t(18.0, B0, m.MHM)
    bloc = m.b_isochronous(rr, B0, m.MHM)
    r.kv("local mean field at 18 MeV", bloc, ".4f", "T")
    r.kv("orbit radius = p/(qB) check", m.radius(18.0, bloc, m.MHM), ".4f",
         "m")
    r.line()
    # carbon foil: energy lost by an 18 MeV proton (teaching thickness)
    s = m.s_of("carbon", "bethe")
    for ug in (5.0, 20.0, 100.0):
        de = s(18.0) * ug * 1e-6
        r.kv(f"energy lost in {ug:.0f} ug/cm2 carbon", de * 1e3, ".3f", "keV")
    r.line()
    # stripping probability, illustrative sigma
    sig = data.reg("cyclotron28.strip_sigma_cm2")
    na = m.NA / 12.011
    for ug in (2.0, 5.0, 10.0):
        nt = na * ug * 1e-6
        r.kv(f"strip prob., {ug:.0f} ug/cm2, sigma 1e-17",
             1 - math.exp(-nt * sig), ".4f")
    for rr in (0.30, 0.35, 0.40, 0.45, 0.50, 0.52):
        csv.append([rr, m.t_at_radius(rr, B0, m.MHM)])
    write_csv("diagrams/data/ch28-extract.csv", ["r_m", "T_MeV"], csv)
    r.save("companion/ch28/expected/extract.txt")


if __name__ == "__main__":
    orbit()
    resonance()
    uniform_limit()
    focusing()
    extract()
