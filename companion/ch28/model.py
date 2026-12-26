"""Chapter 28 model: cyclotron physics (pure functions, SI + MeV units).

Particle: proton or H-minus ion. Energies in MeV, lengths in m or cm,
fields in tesla. Stopping power is the Bethe formula without shell,
Barkas or density corrections (taught in lesson f-bethe).
"""
from __future__ import annotations

import math

from homayoun import data

C = data.constant("c_m_per_s")        # m/s, exact
MP = data.constant("mp_c2_MeV")       # proton rest energy, MeV (CODATA 2018)
ME = data.constant("me_c2_MeV")       # electron rest energy, MeV
EA_HMINUS = data.constant("ea_hminus_eV") * 1e-6   # MeV
MHM = MP + 2 * ME - EA_HMINUS         # H-minus rest energy, MeV
K_BETHE = 0.307075                    # MeV cm2/mol, 4 pi N_A r_e^2 me c^2
NA = data.constant("NA_per_mol")
E_CHARGE = data.constant("e_C")          # C
OMEGA2 = 0.1569                       # MeV2 cm2/mol, Bohr straggling const

# Mean excitation energy I (eV) and Z/A (mol/g). Elements: NIST table of
# ICRU 37 values; water: 78 eV as in PSTAR v2.0.1 (ICRU 90).
_AW = data.nuclear()["atomic_weight"]


def _mat(z: int, a: float, i_key: str) -> dict:
    return {"Z_A": z / a, "I": data.reg("stopping28." + i_key), "A": a}


MATERIALS = {
    "water": {"Z_A": 10.0 / (2 * _AW["H"]["value"] + 15.999),
              "I": data.reg("stopping28.I_water_eV"),
              "A": 2 * _AW["H"]["value"] + 15.999},
    "copper": _mat(29, _AW["Cu"]["value"], "I_Cu_eV"),
    "nickel": _mat(28, _AW["Ni"]["value"], "I_Ni_eV"),
    "zinc": _mat(30, data.reg("stopping28.A_Zn"), "I_Zn_eV"),
    "yttrium": _mat(39, data.reg("stopping28.A_Y"), "I_Y_eV"),
    "carbon": _mat(6, _AW["C"]["value"], "I_C_eV"),
}

# Neighbours in Z that HAVE a PSTAR table, for the three metals that do not
# (PSTAR covers 26 elements; nickel, zinc and yttrium are not among them).
# Iron and molybdenum: Chapter 29's PSTAR table (D-922); germanium: this
# chapter's overlay; copper: Chapter 3's table.
_SP29 = data.nuclear()["stopping_power29"]
_SP28 = data.nuclear()["stopping_power28"]
_REF = {
    "iron": (26, _AW["Fe"]["value"], float(_SP29["elements"]["Fe"]["I_eV"]),
             _SP29["Fe"]["S_total"]),
    "germanium": (32, _AW["Ge"]["value"], float(_SP28["elements"]["Ge"]["I_eV"]),
                  _SP28["Ge"]["S_total"]),
    "molybdenum": (42, _AW["Mo"]["value"], float(_SP29["elements"]["Mo"]["I_eV"]),
                   _SP29["Mo"]["S_total"]),
}
for _k, (_z, _a, _i, _s) in _REF.items():
    MATERIALS[_k] = {"Z_A": _z / _a, "I": _i, "A": _a}
Z_OF = {"iron": 26, "nickel": 28, "copper": 29, "zinc": 30, "germanium": 32,
        "yttrium": 39, "molybdenum": 42}
NEIGHBOURS = {"nickel": ("iron", "copper"), "zinc": ("copper", "germanium"),
              "yttrium": ("germanium", "molybdenum")}


# ---------------------------------------------------------------- kinematics
def gamma(t: float, mc2: float = MP) -> float:
    return 1.0 + t / mc2


def beta(t: float, mc2: float = MP) -> float:
    g = gamma(t, mc2)
    return math.sqrt(1.0 - 1.0 / g ** 2)


def pc(t: float, mc2: float = MP) -> float:
    """Momentum times c (MeV): sqrt(T (T + 2 mc2))."""
    return math.sqrt(t * (t + 2 * mc2))


def radius(t: float, b: float, mc2: float = MP) -> float:
    """Orbit radius (m) in a field b (T): r = p/(qB) = pc[eV]/(c B)."""
    return pc(t, mc2) * 1e6 / (C * b)


def f_cyclotron(b: float, t: float = 0.0, mc2: float = MP) -> float:
    """Revolution frequency (Hz): f = c^2 B / (2 pi E_total[V])."""
    return C ** 2 * b / (2 * math.pi * (mc2 + t) * 1e6)


def b_isochronous(r: float, b0: float, mc2: float = MP) -> float:
    """Mean field (T) that keeps the revolution frequency constant:
    B(r) = gamma B0 with beta = r/R0, R0 = c/omega0."""
    r0 = R0(b0, mc2)
    return b0 / math.sqrt(1.0 - (r / r0) ** 2)


def R0(b0: float, mc2: float = MP) -> float:
    """c/omega0 (m): the radius at which beta would equal 1."""
    return C / (2 * math.pi * f_cyclotron(b0, 0.0, mc2))


def t_at_radius(r: float, b0: float, mc2: float = MP) -> float:
    """Kinetic energy (MeV) at orbit radius r (m) of an isochronous
    machine: beta = r/R0."""
    be = r / R0(b0, mc2)
    return mc2 * (1.0 / math.sqrt(1.0 - be ** 2) - 1.0)


def radius_at_t(t: float, b0: float, mc2: float = MP) -> float:
    return beta(t, mc2) * R0(b0, mc2)


def turns(t_final: float, v_gap: float, n_gaps: int = 2) -> float:
    """Revolutions to reach t_final (MeV) with v_gap (MV) per crossing."""
    return t_final / (n_gaps * v_gap)


def phase_slip(t: float, h: int = 4, mc2: float = None) -> float:
    """RF phase (rad) slipped per revolution at fixed B and fixed f_rf = h f0.

    Exact: the revolution time is gamma T0 while the RF period is T0/h,
    so the phase falls behind by 2 pi h (gamma - 1) per turn.  The mass is
    the H-minus rest energy (everything before the stripper is H-minus)
    unless another mass is passed explicitly.
    """
    if mc2 is None:
        mc2 = MHM
    return 2 * math.pi * h * (gamma(t, mc2) - 1.0)


# The teaching machine has ONE dee, 45 degrees wide (1/8 turn), at harmonic 4:
# the RF makes half a cycle while the ion is inside it and 3.5 cycles on the
# way round to it, so both edges push.  Two crossings a turn.
DEE_TURN = 1.0 / 8.0


def track_uniform(d_e: float, h: int = 4, phi0: float = 0.0,
                  detune: float = 0.0, parts: tuple = (DEE_TURN, 1 - DEE_TURN),
                  mc2: float = None, n_max: int = 5000) -> dict:
    """Uniform field, crossing by crossing.  d_e: MeV per crossing at the
    crest; phi0: RF phase (rad) of the first crossing, positive = late;
    detune: (h f0 - f_rf)/(h f0).  Stops when the phase leaves -90..+90
    degrees.  Returns the highest energy and the crossing it is reached at."""
    if mc2 is None:
        mc2 = MHM
    t, ph, best, k_best = 0.0, phi0, 0.0, 0
    for k in range(1, n_max + 1):
        t += d_e * math.cos(ph)
        if t <= 0.0:
            break
        if t > best:
            best, k_best = t, k
        ph += 2 * math.pi * h * parts[(k - 1) % 2] * (
            (1.0 - detune) * gamma(t, mc2) - 1.0)
        if abs(ph) > math.pi / 2 and k > 4:
            break
    return {"T": best, "k": k_best, "phase": ph}


def t_max_crest(d_turn: float, h: int = 4, mc2: float = None) -> float:
    """Uniform field, RF at the slow-ion frequency, start on the crest:
    T_max = sqrt(dT mc2 / (pi h)), dT = gain of a turn at the crest."""
    return math.sqrt(d_turn * (mc2 or MHM) / (math.pi * h))


def t_max_tuned(d_turn: float, h: int = 4, mc2: float = None) -> float:
    """Uniform field, best RF detuning: 2 sqrt(2 mc2 dT / (pi h))."""
    return 2 * math.sqrt(2 * d_turn * (mc2 or MHM) / (math.pi * h))


# ------------------------------------------------------------------ focusing
def nu_r(gam: float) -> float:
    """Radial betatron tune of an isochronous field: gamma."""
    return gam


def nu_z2(gam: float, flutter: float, spiral_deg: float = 0.0) -> float:
    """Vertical tune squared (Thomas): -(gamma^2-1) + F^2 (1+2 tan^2 eps)."""
    te = math.tan(math.radians(spiral_deg))
    return -(gam ** 2 - 1.0) + flutter ** 2 * (1.0 + 2.0 * te ** 2)


# ------------------------------------------------------------- beam and heat
def particles_per_s(i_amp: float) -> float:
    return i_amp / E_CHARGE


def beam_power(i_amp: float, t_mev: float) -> float:
    """Watts: current (A) times energy per charge (MV): P = I T/e."""
    return i_amp * t_mev * 1e6


# ------------------------------------------------------------ stopping power
def tmax(t: float, mc2: float = MP) -> float:
    g = gamma(t, mc2)
    b2 = 1.0 - 1.0 / g ** 2
    r = ME / mc2
    return 2 * ME * b2 * g ** 2 / (1 + 2 * g * r + r ** 2)


def bethe(t: float, material: str, mc2: float = MP) -> float:
    """Mass stopping power (MeV cm2/g) of a singly charged heavy particle
    of kinetic energy t (MeV): Bethe without corrections."""
    m = MATERIALS[material]
    g = gamma(t, mc2)
    b2 = 1.0 - 1.0 / g ** 2
    i_mev = m["I"] * 1e-6
    arg = 2 * ME * b2 * g ** 2 * tmax(t, mc2) / i_mev ** 2
    return K_BETHE * m["Z_A"] / b2 * (0.5 * math.log(arg) - b2)


def pstar(material: str) -> tuple[list[float], list[float], list[float]]:
    """PSTAR table (E, S_total, CSDA range) of water or copper (Chapter 3's
    table); for iron, germanium, molybdenum the range column is empty."""
    if material in _REF:
        sp = _SP29 if material != "germanium" else _SP28
        return ([float(x) for x in sp["E_MeV"]],
                [float(x) for x in _REF[material][3]], [])
    sp = data.nuclear()["stopping_power"]
    e = [float(x) for x in sp["E_MeV"]]
    return (e, [float(x) for x in sp[material]["S_total"]],
            [float(x) for x in sp[material]["csda"]])


def shell_ratio(material: str, t: float) -> float:
    """PSTAR / Bethe of an element that has a PSTAR table, at energy t."""
    e, s, _ = pstar(material)
    return interp(t, e, s) / bethe(t, material)


def shell_ratio_z(material: str, t: float, pair: tuple[str, str] = None) -> float:
    """The ratio PSTAR / Bethe interpolated linearly in Z between two
    neighbours that have a PSTAR table (default NEIGHBOURS[material])."""
    a, b = pair or NEIGHBOURS[material]
    f = (Z_OF[material] - Z_OF[a]) / (Z_OF[b] - Z_OF[a])
    ra, rb = shell_ratio(a, t), shell_ratio(b, t)
    return ra + f * (rb - ra)


def interp(x: float, xs: list[float], ys: list[float]) -> float:
    if x < xs[0] or x > xs[-1]:
        return 0.0
    for i in range(1, len(xs)):
        if x <= xs[i]:
            f = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + f * (ys[i] - ys[i - 1])
    return ys[-1]


def s_of(material: str, source: str):
    """Return S(E) callable: 'pstar' (table, linear) or 'bethe'."""
    if source == "bethe":
        return lambda t: bethe(t, material)
    e, s, _ = pstar(material)
    return lambda t: interp(t, e, s)


def water_low() -> tuple[list[float], list[float], list[float]]:
    """PSTAR liquid water from 0.01 to 3 MeV (this chapter's overlay), then
    Chapter 3's table: (E, S_total, CSDA range). Only for the Bragg curve."""
    lo = data.nuclear()["stopping_power28_water_low"]
    e, s, r = ([float(x) for x in lo[k]] for k in ("E_MeV", "S_total", "csda"))
    eh, sh, rh = pstar("water")
    keep = [i for i, x in enumerate(eh) if x > e[-1]]
    return (e + [eh[i] for i in keep], s + [sh[i] for i in keep],
            r + [rh[i] for i in keep])


def csda_range(t: float, s, e0: float = 1.0, n: int = 2000) -> float:
    """g/cm2: integral of dE/S from e0, plus the power-law start
    e0/((1+p) S(e0)) with p the local log slope of S."""
    p = -math.log(s(1.05 * e0) / s(e0)) / math.log(1.05)
    r0 = e0 / ((1 + p) * s(e0))
    h = (t - e0) / n
    vals = [1.0 / s(e0 + k * h) for k in range(n + 1)]
    return r0 + h * (sum(vals) - 0.5 * (vals[0] + vals[-1]))


def energy_after(t: float, rho_x: float, s, step: float = 1e-3) -> float:
    """Energy (MeV) after a mass thickness rho_x (g/cm2): integrate
    dE = -S d(rho x) with small steps (second-order midpoint)."""
    n = max(1, int(rho_x / step))
    h = rho_x / n
    e = t
    for _ in range(n):
        k1 = s(e)
        e -= h * s(e - 0.5 * h * k1)
        if e <= 0.05:
            return 0.0
    return e


def bohr_sigma_e(rho_x: float, material: str) -> float:
    """Energy straggling (MeV, 1 sigma) after mass thickness rho_x."""
    return math.sqrt(OMEGA2 * MATERIALS[material]["Z_A"] * rho_x)


def range_straggling(t: float, material: str, s, e0: float = 3.0,
                     n: int = 600) -> float:
    """sigma_R (g/cm2) = sqrt(integral dOmega2/dx / S^3 dE) from e0..t,
    energies below e0 neglected (small)."""
    w = OMEGA2 * MATERIALS[material]["Z_A"]
    h = (t - e0) / n
    v = [w / s(e0 + k * h) ** 3 for k in range(n + 1)]
    return math.sqrt(h * (sum(v) - 0.5 * (v[0] + v[-1])))


# -------------------------------------------------------------------- yield
def sigma_table(key: str, rx_threshold: float) -> tuple[list[float],
                                                         list[float]]:
    """Chapter 3's convention: TENDL table (mb) with sigma forced to zero
    at and below the exact (AME2020) threshold, linear in between."""
    t = data.nuclear()["cross_sections"][key]
    xs = [float(x) for x in t["E_MeV"]]
    ys = [float(x) for x in t["xs_mb"]]
    ex = [x for x in xs if x < rx_threshold] + [rx_threshold] + [
        x for x in xs if x > rx_threshold]
    sx = [0.0 if x <= rx_threshold else interp(x, xs, ys) for x in ex]
    return ex, sx


def yield_integral(tab, e_in: float, e_out: float, s,
                   step: float = 0.01) -> float:
    """Integral of sigma(E)/S(E) dE (mb per MeV cm2/g times MeV);
    trapezoidal rule on the linear interpolant of the table."""
    xs, ys = tab
    n = max(1, int(round((e_in - e_out) / step)))
    h = (e_in - e_out) / n
    vals = [interp(e_out + k * h, xs, ys) / s(e_out + k * h)
            for k in range(n + 1)]
    return h * (sum(vals) - 0.5 * (vals[0] + vals[-1]))


def thick_yield(tab, e_in: float, e_out: float, s, theta: float,
                a_atom: float, step: float = 0.01) -> float:
    """Reactions per proton = (N_A theta / A) * integral sigma/S dE."""
    return (NA * theta / a_atom) * yield_integral(tab, e_in, e_out, s,
                                                  step) * 1e-27


def sens_exit_fixed(tab, e_in: float, e_out: float, s) -> float:
    """d ln Y / d ln T_in with the exit energy held fixed:
    T_in (sigma/S)_in / integral(sigma/S dT)."""
    return e_in * interp(e_in, *tab) / s(e_in) / yield_integral(
        tab, e_in, e_out, s)


def sens_thickness_fixed(tab, e_in: float, e_out: float, s) -> float:
    """d ln Y / d ln T_in of a layer of FIXED thickness: the exit energy moves
    too, dT_out/dT_in = S_out/S_in, so dY/dT_in ~ (sigma_in - sigma_out)/S_in."""
    return e_in * (interp(e_in, *tab) - interp(e_out, *tab)) / s(e_in) / \
        yield_integral(tab, e_in, e_out, s)


def exit_energy(e_in: float, thick: float, s, step: float = 0.001) -> float:
    """Energy after a mass thickness, summing dT/S downwards from e_in
    (used to check the fixed-thickness sensitivity by a finite step)."""
    e, x = e_in, 0.0
    while e > step:
        dx = step / s(e - 0.5 * step)
        if x + dx > thick:
            return e - step * (thick - x) / dx
        x, e = x + dx, e - step
    return 0.0


def sat_activity(y: float, i_amp: float) -> float:
    """Bq at saturation: Y * (I/e)."""
    return y * particles_per_s(i_amp)


def eob_activity(y: float, i_amp: float, t_irr: float,
                 t_half: float) -> float:
    return sat_activity(y, i_amp) * (1.0 - 2.0 ** (-t_irr / t_half))


def s_shell(material: str):
    """FIRST DRAFT's route, kept for comparison only: Bethe of `material`
    times the ratio PSTAR/Bethe of COPPER, whatever the element."""
    e, s, _ = pstar("copper")
    return lambda t: bethe(t, material) * interp(t, e, s) / bethe(
        t, "copper")


def s_metal(material: str):
    """S(E) in MeV cm2/g of nickel, zinc or yttrium: Bethe of the element
    times the ratio PSTAR/Bethe interpolated in Z between its two
    neighbours with a PSTAR table (lesson f-bethe)."""
    return lambda t: bethe(t, material) * shell_ratio_z(material, t)


def sigma_recommended(key: str, rx_threshold: float) -> tuple[list[float],
                                                               list[float]]:
    """IAEA recommended table (mb): Chapter 3's O-18 table, or this
    chapter's digitized tables. Zero at and below the threshold; between
    the threshold and the first point read, a straight line."""
    t = data.nuclear()["cross_sections_recommended"][key]
    xs = [float(x) for x in t["E_MeV"]]
    ys = [float(x) for x in t["xs_mb"]]
    if xs[0] > rx_threshold:
        xs, ys = [rx_threshold] + xs, [0.0] + ys
    ex = [x for x in xs if x < rx_threshold] + [rx_threshold] + [
        x for x in xs if x > rx_threshold]
    sx = [0.0 if x <= rx_threshold else interp(x, xs, ys) for x in ex]
    return ex, sx
