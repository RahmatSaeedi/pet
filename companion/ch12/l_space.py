"""Lesson 12-d (limits): how long does a distorted flux shape survive?

Modified one-group picture of a bare cube whose fundamental buckling equals
the ANL buckling (A-233): k_n = k_inf / (1 + M^2 B_n^2) with
k_inf = 1 + M^2 B_1^2 (fundamental exactly critical) and M^2 from the EIR
fresh-LEU two-group constants (Ch 10). The second mode (2,1,1) has
B_2^2 = 2 B_1^2. With the one-group generation time Lambda = 1/(v nu Sf)
the same for every mode, the mode behaves like a reactor of reactivity
rho_2 = (k_2 - 1)/k_2: its prompt part decays at (rho_2 - beta)/Lambda,
the prompt drop leaves beta/(beta - rho_2), and the rest decays with the
slowest inhour root of rho_2.
"""
from __future__ import annotations

from common import beta_eff, data, hrr, model
from homayoun.report import Report


# [start: solve]
def solve():
    D1, D2, Sa1, Sa2, nSf1, nSf2, S12, kinf = data.reg("hrr_xs2g.fuel_leu_bu0")
    M2 = D1 / (Sa1 + S12) + D2 / Sa2                  # migration area, cm^2
    B1 = float(data.reg("hrr.anl_buckling_cm2"))
    i, j, l = data.reg("ch12.space_model")["mode"]
    B2 = B1 * (i * i + j * j + l * l) / 3.0           # cube: B^2 ~ sum n^2
    k_inf = 1.0 + M2 * B1                             # fundamental critical
    k2 = k_inf / (1.0 + M2 * B2)
    rho2 = (k2 - 1.0) / k2
    k = hrr()
    prompt_rate = (rho2 - k.beta) / k.Lam             # 1/s
    drop = k.beta / (k.beta - rho2)
    slow = -1.0 / model.inhour_roots(rho2, k)[0]
    return M2, B1, B2, k_inf, k2, rho2, prompt_rate, drop, slow
# [end: solve]


def main():
    M2, B1, B2, k_inf, k2, rho2, rate, drop, slow = solve()
    r = Report()
    r.line("Second spatial mode of an HRR-like bare cube (modified one-group)")
    r.kv("M^2 (EIR fresh LEU)", M2, ".2f", "cm^2")
    r.kv("B_1^2 (ANL)", B1, ".4e", "1/cm^2")
    r.kv("B_2^2, mode (2,1,1)", B2, ".4e", "1/cm^2")
    r.kv("k_inf = 1 + M^2 B_1^2", k_inf, ".5f")
    r.kv("k_2", k2, ".5f")
    r.kv("rho_2 = (k_2 - 1)/k_2", rho2, ".5f")
    r.kv("rho_2 in book dollars", rho2 / beta_eff(), ".2f", "$")
    r.kv("prompt decay rate of mode 2", rate, ".0f", "1/s")
    r.kv("prompt e-folding time", -1e3 / rate, ".3f", "ms")
    r.kv("prompt drop beta/(beta - rho_2)", drop, ".4f")
    r.kv("slow decay -1/w1 of mode 2", slow, ".2f", "s")
    k = hrr()
    n = model.step_exact(rho2, k, [0.005, 3.0, 10.0, 100.0, 600.0])
    r.line()
    r.line("What is left of a sudden distortion of the shape (all six groups)")
    r.table(["t s", "left"], list(zip((0.005, 3.0, 10.0, 100.0, 600.0), n)), [".3g", ".5f"])
    k2 = 1.0 / (1.0 - rho2)
    half = 1.0 - 2.0 / (1.0 + k2)                       # 1 - k_2 halved
    r.kv("rho_2 if the distance of k_2 from one were half", half / beta_eff(), ".1f", "$")
    r.kv("left after the prompt drop then", k.beta / (k.beta - half), ".3f")
    r.kv("prompt e-folding time then", 1e3 * k.Lam / (k.beta - half), ".2f", "ms")
    r.save("companion/ch12/expected/l_space.txt")


if __name__ == "__main__":
    main()
