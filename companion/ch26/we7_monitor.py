"""WE 26-7 (N): how large may a cobalt monitor wire be?  Thermal self-shielding
of a Co-59 wire against its radius, and the radius at which the thermal
correction reaches 1, 5 and 10 percent.

    python companion/ch26/we7_monitor.py
"""
from __future__ import annotations

from common import Report, atomic_weight, density, model, n_density, save, sigma, BARN

T_K = 311.15  # 38 C, Chapter 6


def g_th(n: float, r_cm: float) -> float:
    sa = n * sigma("Co-59", "sigma_a") * BARN
    ss = n * sigma("Co-59", "sigma_s_bound") * BARN
    return model.g_thermal_maxwell("cyl", r_cm, sa, ss, T_K, n=24)


def radius_for_loss(n: float, loss: float) -> float:
    """Radius (cm) at which 1 - G_th equals `loss` (bisection)."""
    lo, hi = 1e-3, 1.0
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        if 1.0 - g_th(n, mid) < loss:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main() -> None:
    n = n_density(density("Co"), atomic_weight("Co"))
    sa = n * sigma("Co-59", "sigma_a") * BARN
    rep = Report()
    rep.line("WE 26-7: cobalt monitor wire, thermal self-shielding, Maxwellian 38 C")
    rep.line(f"N(Co) ............................ {n:.4e} 1/cm3")
    rep.line(f"Sigma_a (2200 m/s) ............... {sa:.4f} 1/cm")
    rows = []
    for r_mm in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0):
        r = r_mm / 10.0
        x = sa * model.mean_chord("cyl", r)
        g = g_th(n, r)
        rows.append([r_mm, x, 1 / (1 + x), g, 100 * (1 - g)])
    rep.table(["R mm", "x", "1/(1+x)", "G_th", "loss %"], rows,
              ["", ".4f", ".4f", ".4f", ".2f"])
    for loss in (0.01, 0.05, 0.10):
        rep.line(f"radius for a {100 * loss:.0f} % thermal loss ........ "
                 f"{10 * radius_for_loss(n, loss):.3f} mm")
    rep.line("loss = 1 - G_th on the thin-wire base (rate without self-shielding)")
    save(rep, "we7")


if __name__ == "__main__":
    main()
