"""Lesson h-decon: decontamination factor, two-pool model, penetrated fraction
from the pore capacity of a finish."""
import math

import common as c
import model as m
from homayoun.report import Report

D = c.R("decon")
names = D["finishes"]
film = D["film_um"]
tgt = D["target_residual"]
r = Report()
r.line("finish          s um    phi     r    r_p   DF1    DF3    DF8   n to 1 %")
rows = []
for nm, s, rs, rp in zip(names, D["s_um"], D["r_surface"], D["r_pore"]):
    phi = m.pen_fraction(s, film)
    res = [m.decon_residual(phi, rs, rp, n) for n in (1, 3, 8)]
    n99 = m.cycles_to(tgt, phi, rs, rp)
    rows.append((nm, s, phi, rs, rp, [1 / x for x in res], n99))
    r.line(f"{nm:<14} {s:6.1f} {phi:6.4f} {rs:4.2f} {rp:5.2f} {1 / res[0]:6.2f} {1 / res[1]:6.1f} "
           f"{1 / res[2]:6.1f}   {n99 if n99 is not None else '>500'}")
r.line()
r.line("ceiling of DF if the pore pool were never touched (r_p = 0): 1/phi")
for nm, s, phi, rs, rp, dfs, n99 in rows:
    r.line(f"  {nm:<14} 1/phi = {1 / phi:8.2f}   DF8 / (1/phi) = {dfs[2] * phi:6.3f}")
r.line()
# the knee: first n where the penetrated pool exceeds the surface pool
r.line("knee: first n at which the penetrated pool exceeds the surface pool")
for nm, s, phi, rs, rp, dfs, n99 in rows:
    kn = None
    for n in range(0, 200):
        if phi * (1 - rp) ** n > (1 - phi) * (1 - rs) ** n:
            kn = n
            break
    r.line(f"  {nm:<14} n = {kn}")
r.line()
# waste per decade of DF
r.line("waste produced to reach DF 100 (2 L per m2 per cycle), if reachable:")
for nm, s, phi, rs, rp, dfs, n99 in rows:
    n100 = m.cycles_to(0.01, phi, rs, rp)
    r.line(f"  {nm:<14} cycles {str(n100):>5}  litres per m2 {('-' if n100 is None else format(n100 * D['waste_L_per_m2_cycle'], '.1f')):>6}")
r.line()
# marginal DF gain per cycle for bare concrete and stainless
for nm in ("stainless", "bare_concrete"):
    i = names.index(nm)
    s, rs, rp = D["s_um"][i], D["r_surface"][i], D["r_pore"][i]
    phi = m.pen_fraction(s, film)
    g = [1 / m.decon_residual(phi, rs, rp, n) for n in range(0, 9)]
    r.line(f"{nm}: DF after n = 0..8: " + " ".join(f"{x:.2f}" for x in g[:5]))
    r.line("                      " + " ".join(f"{x:.2f}" for x in g[5:]))
# sensitivity of tile with grout: area-weighted phi
phi_t = 0.9 * m.pen_fraction(1.0, film) + 0.1 * m.pen_fraction(300.0, film)
r.kv("tile 90 % glaze (s=1 um) + 10 % grout (s=300 um): phi", phi_t, ".4f")
r.kv("   DF8 with r=0.75, r_p=0.08", 1 / m.decon_residual(phi_t, 0.75, 0.08, 8), ".2f")
r.line()
r.line("partition rule: phi = s/(s+film) against phi' = min(1, s/film)")
r.line("finish          phi    phi'   DF8 (rule 1)  DF8 (rule 2)  ratio")
for nm, s_, phi_, rs_, rp_ in [(rw[0], rw[1], rw[2], rw[3], rw[4]) for rw in rows]:
    phi2 = min(1.0, s_ / film)
    d1 = 1 / m.decon_residual(phi_, rs_, rp_, 8)
    d2 = 1 / m.decon_residual(phi2, rs_, rp_, 8)
    r.line(f"{nm:<15} {phi_:5.3f} {phi2:6.3f} {d1:12.2f} {d2:13.2f} {d2 / d1:6.3f}")
c.publish(decon_phi_stainless=rows[0][2], decon_phi_bare=rows[5][2], decon_df8_stainless=rows[0][5][2],
          decon_df8_sealed=rows[3][5][2], decon_df8_bare=rows[5][5][2])
r.save(c.out("l_decon"))
