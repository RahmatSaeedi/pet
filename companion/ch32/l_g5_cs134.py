"""Lesson i, the largest omission of the spent-fuel network: Cs-134. The
network of Chapter 22 knows fission and decay, not neutron capture. Cs-134 is
made by capture in stable Cs-133. A two-nuclide estimate, cycle by cycle, with
the capture rate R = phi_th (sigma_0 + I_0 / f) of the fuel (Chapter 26), and
its size next to the printed air kerma rate of the assembly."""
import math

import common as c
import model as m
from homayoun import data
from homayoun.chapters import load

d = "companion/ch32/expected/"
YEAR = 31536000.0                                          # s, as in l_g_spent
XS = data.nuclear()["cs133_ng"]
PHI = c.ho(26, "position.in-core_fuel_avg.phi_th")
FB = c.reg("cs134")
L4 = c.lam("Cs-134")
c22 = load(22, "common")


def chain_yield(mass):
    """Atoms of the stable end of a mass chain per fission: the sum of the
    independent yields of all its members in Chapter 22's network."""
    net = c22.network()
    y = net.yields(c22.mix_hrr())
    return float(sum(v for n, v in zip(net.names, y) if n.split("-")[1].rstrip("mn") == str(mass)))


Y133 = chain_yield(133)


def history():
    share = int(data.reg("hrr.plates_standard")) / int(data.reg("hrr_safety13.plates_total"))
    F = float(data.reg("hrr.power")) * 1e6 * float(data.reg("hrr.fissions_per_joule"))
    return [(t, f * F) for t, f in c22.cycle_segments(int(c22.ch22("storage")["cycles_in_core"]), frac=share)]


# [start: cs134]
def cs134_atoms(sig0, I0, f):
    """Atoms of Cs-134 at discharge. Cs-133 grows with the fissions; capture
    turns a little of it into Cs-134, which decays all the time."""
    N3 = N4 = 0.0
    for T, F in history():
        n = max(int(T / 21600.0), 1)
        dt = T / n
        R = PHI * (sig0 + I0 / f) * 1e-24 if F > 0 else 0.0
        for _ in range(n):
            mid = N3 + 0.5 * dt * (F * Y133 - R * N3)
            N4 = N4 * math.exp(-L4 * dt) + mid * R * dt * math.exp(-0.5 * L4 * dt)
            N3 += dt * (F * Y133 - R * mid)
    return N3, N4
# [end: cs134]


def kerma_1m(A0, t):                                        # Gy/h
    return A0 * math.exp(-L4 * t) / 1e12 * c.gamma_K("Cs-134")


CASES = {"low": (XS["sigma_g_b"]["endfb71"], XS["I_g_b"]["endfb71"], FB["f_high"]),
         "high": (XS["sigma_g_b"]["atlas"], XS["I_g_b"]["atlas"], FB["f_low"])}


def added():
    """{case: {time label: (added Gy/h, share of the printed rate)}}"""
    gs = d + "l_g_spent.txt"
    K = {"30 d": c.printed_col(gs, "30 d", 5), "1 a": c.printed_col(gs, "1 a", 5), "10 a": c.printed_col(gs, "10 a", 5),
         "30 a": c.printed(gs, "air kerma rate at 1 m after 30 a")}
    ts = {"30 d": 2.592e6, "1 a": YEAR, "10 a": 10 * YEAR, "30 a": 30 * YEAR}
    out = {}
    for k, v in CASES.items():
        A0 = L4 * cs134_atoms(*v)[1]
        out[k] = {q: (kerma_1m(A0, t), kerma_1m(A0, t) / K[q]) for q, t in ts.items()}
    return out


def main():
    r = c.Report()
    r.kv("thermal flux in the fuel (Ch 26)", PHI, ".3e", "n/(cm2 s)")
    r.kv("Cs-133 atoms per fission (sum of the chain of mass 133)", Y133, ".4f")
    r.kv("Gamma_K of Cs-134", c.gamma_K("Cs-134"), ".4f", "uGy m2/(MBq h)")
    A137 = c.lam("Cs-137") * c.printed(d + "we5_spent.txt", "Cs-137 atoms at discharge, network")
    for k, v in CASES.items():
        N3, N4 = cs134_atoms(*v)
        r.line()
        r.line(f"{k}: sigma_0 {v[0]} b, I_0 {v[1]} b, f {v[2]}")
        r.kv(f"  capture rate per Cs-133 atom, {k}", PHI * (v[0] + v[1] / v[2]) * 1e-24, ".2e", "1/s")
        r.kv(f"  share of Cs-133 turned into Cs-134, {k}", N4 / (N3 + N4), ".3f")
        r.kv(f"  Cs-134 activity at discharge, {k}", L4 * N4, ".3e", "Bq")
        r.kv(f"  photon power at 1 a, {k}", L4 * N4 * math.exp(-L4 * YEAR) * m.energy_per_decay_keV(c.lines("Cs-134")) * 1e-3 * m.MEV_J, ".2f", "W")
    r.line()
    r.kv("Cs-137 activity at discharge", A137, ".3e", "Bq")
    a = added()
    r.table(["cooling", "low Gy/h", "low share", "high Gy/h", "high share"],
            [[q, a["low"][q][0], a["low"][q][1], a["high"][q][0], a["high"][q][1]] for q in a["low"]],
            ["", ".3g", ".4f", ".3g", ".4f"])
    r.line("share: of the rate printed by l_g_spent, which has no Cs-134;")
    r.line("capture of Cs-134 itself and Eu-154 are not counted")
    r.save(c.out("l_g5_cs134"))


if __name__ == "__main__":
    main()
