"""Chapter 3 model: nuclear physics of production (pure functions).

Masses come as AME2020 atomic mass excesses (MeV) through homayoun.data;
the functions below take plain numbers so that tests can check them by hand.

Particles in reaction strings: n, p, d, t, h (helion, He-3), a (alpha), g.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from homayoun import data

ME = data.constant("me_c2_MeV")          # electron rest energy, MeV
UC2 = data.constant("u_c2_MeV")          # atomic mass unit, MeV
E2 = data.constant("e2_4pieps0_MeVfm")   # e^2/(4 pi eps0), MeV fm
HBARC = data.constant("hbar_c_MeVfm")    # MeV fm
ALPHA = data.constant("alpha")

PARTICLE = {"n": "n", "p": "H-1", "d": "H-2", "t": "H-3", "h": "He-3",
            "a": "He-4"}
SYMBOLS = ("n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V "
           "Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru "
           "Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb "
           "Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
           "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh "
           "Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()


# ------------------------------------------------------------ nuclide names
def za(name: str) -> tuple[int, int]:
    """(Z, A) of 'Cu-64', 'Tc-99m', 'n' or a particle letter."""
    name = PARTICLE.get(name, name)
    if name == "n":
        return 0, 1
    sym, a = name.split("-")
    return SYMBOLS.index(sym), int(a.rstrip("m"))


def name_of(z: int, a: int) -> str:
    return "n" if (z, a) == (0, 1) else f"{SYMBOLS[z]}-{a}"


def delta(name: str) -> float:
    """Atomic mass excess (MeV); a gamma ray has none."""
    return 0.0 if name == "g" else data.mass_excess(PARTICLE.get(name, name))


def delta_unc(name: str) -> float:
    return 0.0 if name == "g" else data.mass_excess_unc(
        PARTICLE.get(name, name))


def mass_mev(name: str) -> float:
    """Atomic rest energy m c^2 = A u c^2 + Delta (MeV)."""
    if name == "g":
        return 0.0
    return za(name)[1] * UC2 + delta(name)


# ------------------------------------------------------------ Q-values
def q_value(initial: list[str], final: list[str]) -> float:
    """Q = sum of initial mass excesses - sum of final ones (MeV).

    Charge and nucleon number must balance; then the electron masses
    in the atomic mass excesses cancel and Q is exact."""
    zi = sum(za(x)[0] for x in initial if x != "g")
    zf = sum(za(x)[0] for x in final if x != "g")
    ai = sum(za(x)[1] for x in initial if x != "g")
    af = sum(za(x)[1] for x in final if x != "g")
    if (zi, ai) != (zf, af):
        raise ValueError(f"unbalanced: Z {zi}->{zf}, A {ai}->{af}")
    return sum(map(delta, initial)) - sum(map(delta, final))


def q_unc(initial: list[str], final: list[str]) -> float:
    """1-sigma of Q from the AME2020 uncertainties, taken independent."""
    return math.sqrt(sum(delta_unc(x) ** 2 for x in initial + final))


@dataclass
class Reaction:
    """target(projectile, ejectiles)product, e.g. Reaction('O-18','p',
    ['n'],'F-18'). Ejectiles may be several, as in (p,2n)."""
    target: str
    projectile: str
    ejectiles: list[str]
    product: str

    @property
    def initial(self) -> list[str]:
        return [self.target, self.projectile]

    @property
    def final(self) -> list[str]:
        return [self.product] + list(self.ejectiles)

    def q(self) -> float:
        return q_value(self.initial, self.final)

    def q_unc(self) -> float:
        return q_unc(self.initial, self.final)

    def label(self) -> str:
        ej = self.ejectiles
        if len(ej) > 1 and len(set(ej)) == 1:
            out = f"{len(ej)}{ej[0]}"
        else:
            out = "".join(ej)
        return f"{self.target}({self.projectile},{out}){self.product}"


# ------------------------------------------------------------ thresholds
def threshold_nonrel(q: float, m_a: float, m_x: float) -> float:
    """Non-relativistic threshold kinetic energy of projectile a on a
    target X at rest: T_th = -Q (1 + m_a/m_X); 0 when Q >= 0."""
    return 0.0 if q >= 0 else -q * (1.0 + m_a / m_x)


def threshold_exact(q: float, m_a: float, m_x: float) -> float:
    """Exact (relativistic) threshold from the invariant mass:
    T_th = -Q (1 + m_a/m_X + |Q|/(2 m_X c^2)); masses in MeV."""
    if q >= 0:
        return 0.0
    return -q * (1.0 + m_a / m_x + abs(q) / (2.0 * m_x))


def threshold_krane(q: float, m_a: float, m_b: float, m_y: float) -> float:
    """Non-relativistic form written with the final masses:
    T_th = -Q (m_Y + m_b)/(m_Y + m_b - m_a)."""
    if q >= 0:
        return 0.0
    return -q * (m_y + m_b) / (m_y + m_b - m_a)


def reaction_threshold(r: Reaction, exact: bool = True) -> float:
    m_a, m_x = mass_mev(r.projectile), mass_mev(r.target)
    f = threshold_exact if exact else threshold_nonrel
    return f(r.q(), m_a, m_x)


def e_cm(t_lab: float, m_a: float, m_x: float) -> float:
    """Non-relativistic kinetic energy in the centre-of-mass system."""
    return t_lab * m_x / (m_a + m_x)


def ejectile_energy(t_a: float, q: float, m_a: float, m_b: float,
                    m_y: float, theta_deg: float) -> float:
    """Kinetic energy of the light ejectile b at lab angle theta for
    a + X -> Y + b, target at rest, non-relativistic two-body kinematics
    (the + root of the quadratic in sqrt(T_b)); masses in any one unit."""
    c = math.cos(math.radians(theta_deg))
    s = math.sqrt(m_a * m_b * t_a)
    disc = s * s * c * c + (m_y + m_b) * (m_y * q + (m_y - m_a) * t_a)
    if disc < 0:
        return float("nan")
    u = (s * c + math.sqrt(disc)) / (m_y + m_b)
    return u * u


def gamma_recoil(e_gamma: float, m_c2: float) -> float:
    """Recoil energy of a nucleus that emits a photon of energy e_gamma:
    E_R = E_gamma^2 / (2 M c^2) (same unit as the inputs)."""
    return e_gamma ** 2 / (2.0 * m_c2)


# ------------------------------------------------------------ Coulomb barrier
def coulomb_barrier(z1: int, a1: int, z2: int, a2: int, r0: float) -> float:
    """Height of the Coulomb barrier (MeV, centre of mass) for two
    uniformly charged spheres that just touch:
    V_C = e^2/(4 pi eps0) Z1 Z2 / (r0 (A1^(1/3) + A2^(1/3)))."""
    r = r0 * (a1 ** (1 / 3) + a2 ** (1 / 3))
    return E2 * z1 * z2 / r


def barrier_lab(v_cm: float, m_a: float, m_x: float) -> float:
    """Projectile lab energy that gives a CM energy equal to V_C."""
    return v_cm * (m_a + m_x) / m_x


def sommerfeld_eta(z1: int, z2: int, t_cm: float, mu: float) -> float:
    """Sommerfeld parameter eta = Z1 Z2 alpha c / v, with v the relative
    speed from the CM kinetic energy and the reduced mass (MeV)."""
    beta = math.sqrt(2.0 * t_cm / mu)
    return z1 * z2 * ALPHA / beta


def gamow_factor(z1: int, z2: int, t_cm: float, mu: float) -> float:
    """exp(-2 pi eta): the low-energy limit of the s-wave Coulomb
    penetration probability (an order-of-magnitude guide only)."""
    return math.exp(-2.0 * math.pi * sommerfeld_eta(z1, z2, t_cm, mu))


def wkb_penetration(z1: int, z2: int, t_cm: float, mu: float,
                    v_c: float) -> float:
    """s-wave WKB penetration of the Coulomb barrier from the touching
    radius outwards: exp(-4 eta [arccos(sqrt x) - sqrt(x(1-x))]),
    x = E_cm/V_C; 1 above the barrier. Tends to exp(-2 pi eta)."""
    x = t_cm / v_c
    if x >= 1.0:
        return 1.0
    eta = sommerfeld_eta(z1, z2, t_cm, mu)
    g = math.acos(math.sqrt(x)) - math.sqrt(x * (1.0 - x))
    return math.exp(-4.0 * eta * g)


# ------------------------------------------------------------ tunnelling
def kappa(e: float, v0: float, mc2: float) -> float:
    """Decay constant inside the barrier (1/fm)."""
    return math.sqrt(2.0 * mc2 * (v0 - e)) / HBARC


def t_thick(e: float, v0: float, d: float, mc2: float) -> float:
    """Thick-barrier transmission 16 (E/V0)(1-E/V0) exp(-2 kappa d)."""
    x = e / v0
    return 16.0 * x * (1.0 - x) * math.exp(-2.0 * kappa(e, v0, mc2) * d)


def t_numeric(e: float, v0: float, d: float, mc2: float,
              n: int = 4000) -> float:
    """Integrate psi'' = c (V-E) psi from x = d back to x = 0 (RK4)."""
    c = 2.0 * mc2 / HBARC ** 2           # 1/(MeV fm^2)
    k = math.sqrt(c * e)                 # wave number outside (1/fm)
    psi, dpsi = 1.0 + 0j, 1j * k         # transmitted wave at x = d
    h = -d / n                           # step back towards x = 0
    f = lambda p: c * (v0 - e) * p       # psi'' inside the barrier
    for _ in range(n):
        k1, l1 = dpsi, f(psi)
        k2, l2 = dpsi + h / 2 * l1, f(psi + h / 2 * k1)
        k3, l3 = dpsi + h / 2 * l2, f(psi + h / 2 * k2)
        k4, l4 = dpsi + h * l3, f(psi + h * k3)
        psi += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        dpsi += h / 6 * (l1 + 2 * l2 + 2 * l3 + l4)
    a_inc = 0.5 * (psi + dpsi / (1j * k))  # incident amplitude at x = 0
    return 1.0 / abs(a_inc) ** 2


# ------------------------------------------------------------ decay Q-values
def q_beta_minus(parent: str, daughter: str) -> float:
    """Q(beta-) = Delta(parent) - Delta(daughter), atomic masses."""
    return delta(parent) - delta(daughter)


def q_ec(parent: str, daughter: str) -> float:
    """Q(EC) = Delta(parent) - Delta(daughter) (atomic binding of the
    captured electron neglected)."""
    return delta(parent) - delta(daughter)


def q_beta_plus(parent: str, daughter: str) -> float:
    """Q(beta+) = Delta(parent) - Delta(daughter) - 2 m_e c^2."""
    return q_ec(parent, daughter) - 2.0 * ME


def partial_half_life(t_half: float, br: float) -> float:
    """Partial half-life of a branch with fraction br (same unit)."""
    return t_half / br


# ------------------------------------------------------------ binding energy
def binding_energy(z: int, a: int, delta_mev: float) -> float:
    """Total binding energy from the atomic mass excess (MeV):
    B = Z Delta(H-1) + N Delta(n) - Delta(Z, A)  (atomic electron
    binding neglected)."""
    return z * delta("H-1") + (a - z) * delta("n") - delta_mev


@dataclass
class Semf:
    av: float
    as_: float
    ac: float
    asym: float
    ap: float

    def b(self, z: int, a: int) -> float:
        """Krane eq. (3.28): volume, surface, Coulomb, symmetry, pairing."""
        n = a - z
        pair = 0.0
        if z % 2 == 0 and n % 2 == 0:
            pair = self.ap * a ** -0.75
        elif z % 2 == 1 and n % 2 == 1:
            pair = -self.ap * a ** -0.75
        return (self.av * a - self.as_ * a ** (2 / 3)
                - self.ac * z * (z - 1) * a ** (-1 / 3)
                - self.asym * (a - 2 * z) ** 2 / a + pair)

    def z_min(self, a: int) -> float:
        """Krane (1988) sec. 3.3: most stable Z of an isobar chain (smooth)."""
        return a / 2.0 / (1.0 + 0.25 * a ** (2 / 3) * self.ac / self.asym)


def semf_from_register() -> Semf:
    g = "nuclear_models."
    return Semf(data.reg(g + "semf_av_MeV"), data.reg(g + "semf_as_MeV"),
                data.reg(g + "semf_ac_MeV"), data.reg(g + "semf_asym_MeV"),
                data.reg(g + "semf_ap_MeV"))


def beta_side(z: int, a: int) -> str:
    """Which way a nuclide can decay by single beta processes, from the
    atomic masses of its two isobar neighbours: 'stable', 'beta-',
    'EC/beta+' or 'both'. Unknown neighbours count as 'cannot decay'."""
    me = data.nuclear()["mass_excess"]
    own = delta(name_of(z, a))
    up, down = name_of(z + 1, a), name_of(z - 1, a)
    minus = up in me and own - delta(up) > 0
    plus = down in me and own - delta(down) > 0
    if minus and plus:
        return "both"
    return "beta-" if minus else ("EC/beta+" if plus else "stable")


# ------------------------------------------------------------ excitation energy
def separation_energy(projectile: str, target: str) -> float:
    """Binding of the projectile in the compound nucleus C = a + X:
    S_a = Delta(a) + Delta(X) - Delta(C) (MeV)."""
    zc = za(projectile)[0] + za(target)[0]
    ac = za(projectile)[1] + za(target)[1]
    return delta(projectile) + delta(target) - delta(name_of(zc, ac))


def excitation_energy(projectile: str, target: str, t_lab: float) -> float:
    """E* of the compound nucleus = S_a + E_cm (non-relativistic CM)."""
    m_a, m_x = mass_mev(projectile), mass_mev(target)
    return separation_energy(projectile, target) + e_cm(t_lab, m_a, m_x)


# ------------------------------------------------------------ cross sections
def ri_one_over_v(sigma0: float, e0: float, e_cd: float) -> float:
    """Resonance integral of a pure 1/v absorber above e_cd:
    integral sigma0 sqrt(e0/E) dE/E = 2 sigma0 sqrt(e0/e_cd)."""
    return 2.0 * sigma0 * math.sqrt(e0 / e_cd)


def xs_table(key: str) -> tuple[list[float], list[float]]:
    """(E in MeV, sigma in mb) of an evaluated table in the data files."""
    t = data.nuclear()["cross_sections"][key]
    return [float(e) for e in t["E_MeV"]], [float(s) for s in t["xs_mb"]]


def xs_recommended(key: str) -> tuple[list[float], list[float]]:
    """(E in MeV, sigma in mb) of a table fitted to measurements (IAEA),
    kept apart from the model tables of `xs_table`."""
    t = data.nuclear()["cross_sections_recommended"][key]
    return [float(e) for e in t["E_MeV"]], [float(s) for s in t["xs_mb"]]


def with_threshold(xs: list[float], ys: list[float],
                   e_th: float) -> tuple[list[float], list[float]]:
    """Force sigma = 0 at and below the threshold e_th, so that linear
    interpolation on a coarse grid starts from the threshold."""
    ex = [x for x in xs if x < e_th] + [e_th] + [x for x in xs if x > e_th]
    sx = [0.0 if x <= e_th else interp(x, xs, ys) for x in ex]
    return ex, sx


def interp(x: float, xs: list[float], ys: list[float]) -> float:
    """Linear interpolation; zero outside the table."""
    if x < xs[0] or x > xs[-1]:
        return 0.0
    for i in range(1, len(xs)):
        if x <= xs[i]:
            f = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
            return ys[i - 1] + f * (ys[i] - ys[i - 1])
    return ys[-1]


def integral_xs(e_lo: float, e_hi: float, xs: list[float],
                ys: list[float], step: float = 0.01) -> float:
    """Energy-integrated cross section over [e_lo, e_hi] (mb MeV),
    trapezoidal rule on the linear interpolant."""
    n = max(1, int(round((e_hi - e_lo) / step)))
    h = (e_hi - e_lo) / n
    vals = [interp(e_lo + k * h, xs, ys) for k in range(n + 1)]
    return h * (sum(vals) - 0.5 * (vals[0] + vals[-1]))


def peak(xs: list[float], ys: list[float]) -> tuple[float, float]:
    """(energy, value) of the largest tabulated cross section."""
    i = max(range(len(ys)), key=ys.__getitem__)
    return xs[i], ys[i]


def stopping(material: str) -> tuple[list[float], list[float]]:
    """(E in MeV, total mass stopping power in MeV cm2/g), NIST PSTAR."""
    sp = data.nuclear()["stopping_power"]
    return ([float(x) for x in sp["E_MeV"]],
            [float(x) for x in sp[material]["S_total"]])


def yield_integral(xs: list[float], ys: list[float], es: list[float],
                   ss: list[float], e_out: float, e_in: float,
                   step: float = 0.01) -> float:
    """Integral of sigma(E)/S(E) dE over [e_out, e_in] (mb per MeV cm2/g
    times MeV), both tables interpolated linearly; trapezoidal rule."""
    n = max(1, int(round((e_in - e_out) / step)))
    h = (e_in - e_out) / n
    vals = [interp(e_out + k * h, xs, ys) / interp(e_out + k * h, es, ss)
            for k in range(n + 1)]
    return h * (sum(vals) - 0.5 * (vals[0] + vals[-1]))


def saturation_factor(t_irr: float, t_half: float) -> float:
    """1 - exp(-lambda t_irr): fraction of the saturation activity."""
    return 1.0 - math.exp(-math.log(2) * t_irr / t_half)


def decay_factor(t: float, t_half: float) -> float:
    return math.exp(-math.log(2) * t / t_half)


def channel_rate(key: str, rx: Reaction, theta: float, e_out: float,
                 e_in: float) -> float:
    """Relative production rate theta * integral(sigma dE) (mb MeV)
    in a window, with the stopping power taken as constant (it then
    cancels in every ratio between channels of the same target)."""
    e, s = xs_table(key)
    e, s = with_threshold(e, s, reaction_threshold(rx))
    return theta * integral_xs(e_out, e_in, e, s)


def mixture(main: str, enrichment: float, element: list[str]) -> dict:
    """Atom fractions of a target enriched in `main`; the rest keeps the
    natural proportions of the other isotopes of the element."""
    rest = {k: data.abundance(k) for k in element if k != main}
    tot = sum(rest.values())
    out = {k: (1.0 - enrichment) * v / tot for k, v in rest.items()}
    out[main] = enrichment
    return out
