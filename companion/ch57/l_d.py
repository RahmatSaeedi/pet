r"""Lessons d-wall, d-box, d-pen.  Raw strings only.
Run from the project root: python -X utf8 companion/ch57/l_d.py"""
import math
import common as c
import model as m
from homayoun.report import Report

d, P = c.D_OP, c.P_T
muPb, muFe, muCo = c.mu_total("lead"), c.mu_total("iron"), c.mu_total("concrete")
n = "I-131"
A_MBq = c.BATCH_GBQ[n] * 1000.0
kept, dropped = c.weights(n)
T = m.required_T(P, A_MBq, c.GK(n), d)

# ------------------------------------------------------------- d-wall
r = Report()
r.line("Wall for the I-131 batch: four ways to read one source term (A-1120)")
# [start: wall]
x_lines = m.thickness_for(T, kept, muPb)                      # every kept line
E_main = max(kept, key=lambda t: t[1])[0]   # strongest line only
x_main = math.log(1 / T) / muPb(E_main)
# kerma-weighted mean energy
E_mean = sum(E * w for E, w in kept) / sum(w for _, w in kept)
x_mean = math.log(1 / T) / muPb(E_mean)
x_nocoh = m.thickness_for(T, kept, c.mu_nocoh("lead"))
# [end: wall]
r.kv("required transmission", T, ".4e")
r.kv("strongest line", E_main, ".3f", "MeV")
r.kv("kerma-weighted mean energy of kept lines", E_mean, ".4f", "MeV")
r.table(["reading", "Pb mm", "vs lines %"], [
    ["every kept line (total mu)", 10 * x_lines, 0.0],
    ["strongest line only", 10 * x_main, 100 * (x_main / x_lines - 1)],
    ["kerma-weighted mean energy", 10 * x_mean, 100 * (x_mean / x_lines - 1)],
    ["every kept line (no-coherent)", 10 * x_nocoh, 100 * (x_nocoh / x_lines - 1)]],
    ["s", ".2f", ".1f"])
r.line()
tx = [(E, w, math.exp(-muPb(E) * x_lines) * w) for E, w in kept]
share = sum(t for _, _, t in tx)
r.line("kept lines with the largest transmitted share at the lines-wall:")
for E, w, t in sorted(tx, key=lambda q: -q[2])[:3]:
    r.line(f"  {E:.3f} MeV: unshielded share {w:.3f}, share of the transmitted kerma {t / share:.3f}")
r.kv("transmitted share carried by 0.637 MeV and above",
     sum(t for E, _, t in tx if E >= 0.6) / share, ".3f")
# indicative buildup: Chapter 33 lead at 1 MeV, read by name, log-interpolated in mean free paths
Bk = {4: c.ho(33, "buildup.lead.1MeV.at_4mfp"), 7: c.ho(33, "buildup.lead.1MeV.at_7mfp"),
      10: c.ho(33, "buildup.lead.1MeV.at_10mfp")}
mfp = muPb(E_main) * x_lines
B = math.exp(math.log(Bk[7]) + (math.log(Bk[10]) - math.log(Bk[7])) * (mfp - 7) / 3)
r.kv("mean free paths of the strongest line in the wall", mfp, ".2f")
r.kv("Chapter 33 lead B at 1 MeV (log-interpolated, other energy)", B, ".3f")
r.kv("extra lead if B applied to the strongest line", 10 * math.log(B) / muPb(E_main), ".2f", "mm")
r.kv("same, as a share of the narrow-beam wall", 100 * math.log(B) / muPb(E_main) / x_lines, ".1f", "%")
# --- the three coefficients one wall offers, and what each does to a buildup penalty
# [start: buildup]
T_wall = m.transmission(kept, muPb, x_lines)                   # = T by construction
mu_loc = sum(w * muPb(E) * math.exp(-muPb(E) * x_lines) for E, w in kept) / T_wall   # -dlnT/dx
mu_eq = math.log(1 / T) / x_lines                              # secant from 0 to the wall
mu_min = min(muPb(E) for E, _ in kept)                         # the tail
mu_364 = muPb(E_main)
dx_364 = math.log(B) / mu_364                                  # the printed first estimate
dx_eq = math.log(B) / mu_eq
dx_loc = math.log(B) / mu_loc                                  # B applied to T, converted at the local slope
dx_glob = m.thickness_for(T / B, kept, muPb) - x_lines         # same B, wall re-solved exactly
_pts = [(0.0, 1.0)] + [(float(k), c.ho(33, f"buildup.lead.1MeV.at_{k}mfp")) for k in (1, 2, 4, 7, 10)]


def B_of(mfp_i):
    """Chapter 33 lead B at 1 MeV, log B linear in mean free paths (extrapolated past 10)."""
    pts = _pts
    for (a, Ba), (b, Bb) in zip(pts, pts[1:] + [(2 * pts[-1][0] - pts[-2][0], 2 * pts[-1][1] - pts[-2][1])]):
        if mfp_i <= b or (b, Bb) == pts[-1]:
            return math.exp(math.log(Ba) + (math.log(Bb) - math.log(Ba)) * (mfp_i - a) / (b - a))


def T_buildup(x):
    return sum(w * B_of(muPb(E) * x) * math.exp(-muPb(E) * x) for E, w in kept)


lo_, hi_ = 0.0, 60.0
for _ in range(200):
    mid_ = 0.5 * (lo_ + hi_)
    lo_, hi_ = (mid_, hi_) if T_buildup(mid_) > T else (lo_, mid_)
dx_line = 0.5 * (lo_ + hi_) - x_lines                          # B at each line's own mean free paths
# [end: buildup]
r.line()
r.kv("local log-slope of the wall, -dlnT/dx = mu_eff", mu_loc, ".4f", "/cm")
r.kv("secant slope, ln(1/T_req)/x = mu_eq", mu_eq, ".4f", "/cm")
r.kv("tail slope mu_min", mu_min, ".4f", "/cm")
r.kv("strongest-line coefficient mu(364 keV)", mu_364, ".4f", "/cm")
r.table(["buildup penalty, same B = %.3f" % B, "extra Pb mm", "% of wall"], [
    ["ln(B)/mu(364 keV)  [first estimate]", 10 * dx_364, 100 * dx_364 / x_lines],
    ["ln(B)/mu_eq (secant)", 10 * dx_eq, 100 * dx_eq / x_lines],
    ["ln(B)/mu_eff (local slope)", 10 * dx_loc, 100 * dx_loc / x_lines],
    ["B*T(x) = T_req, exact re-solve", 10 * dx_glob, 100 * dx_glob / x_lines],
    ["B at each line's own mfp, re-solved", 10 * dx_line, 100 * dx_line / x_lines]],
    ["s", ".2f", ".1f"])
# what each thinner reading would let through, as a multiple of the target (same lines, same source)
r.line()
r.line("kerma behind each reading's wall, as a multiple of the target:")
for lab, xx in (("strongest line only", x_main), ("kerma-weighted mean energy", x_mean), ("no-coherent mu", x_nocoh)):
    r.kv("  " + lab, m.transmission(kept, muPb, xx) / T, ".2f", "x target")
sens = []
for lab, f_P, f_d in (("target x2", 2, 1), ("target /2", 0.5, 1), ("distance x1.5", 1, 1.5), ("distance /1.5", 1, 1 / 1.5)):
    Tq = m.required_T(P * f_P, A_MBq, c.GK(n), d * f_d)
    sens.append([lab, 10 * (m.thickness_for(Tq, kept, muPb) - x_lines)])
r.line()
r.table(["change", "wall change mm"], sens, ["s", "+.2f"])
if __name__ == "__main__":
    r.save(c.out("l_wall"))

# ------------------------------------------------------------- d-box
r = Report()
r.line("The cell as a box: shell mass, footprint and floor load (A-1123)")
W, D, H = c.BOX["inner_W_m"], c.BOX["inner_D_m"], c.BOX["inner_H_m"]
cases = [("I-131 batch", "I-131", c.BATCH_GBQ["I-131"]), ("F-18 100 GBq", "F-18", 100.0)]
rows = []
# [start: box]
for lab, nuc, gbq in cases:
    k_, _ = c.weights(nuc)
    Tq = m.required_T(P, gbq * 1000.0, c.GK(nuc), d)
    for mat, mu in (("lead", muPb), ("iron", muFe), ("concrete", muCo)):
        x = m.thickness_for(Tq, k_, mu)
        rho = c.RHO[mat]
        foot = (W + 2 * x / 100) * (D + 2 * x / 100)
        mass = m.shell_mass_kg(W, D, H, x, rho)
        kN = mass * 9.80665 / 1000.0
        rows.append([lab, mat, 10 * x, rho * x * 10, mass, foot,
                     kN / foot, kN / (foot - W * D)])
# [end: box]
r.line(f"inner box {W} x {D} x {H} m; shell = four walls, roof, no floor")
r.table(["case", "material", "mm", "kg/m2", "shell kg", "foot m2", "avg kPa", "ring kPa"], rows,
        ["s", "s", ".1f", ".0f", ".0f", ".2f", ".1f", ".1f"])
r.line()
for lab, nuc, gbq in cases:
    sub = [q for q in rows if q[0] == lab]
    pb = [q for q in sub if q[1] == "lead"][0]
    for q in sub:
        r.line(f"{lab.split()[0]} {q[1]}: x{q[2] / pb[2]:.2f} thick, x{q[4] / pb[4]:.2f} mass, "
               f"x{q[5] / pb[5]:.2f} foot (lead=1)")
r.kv("floor-load scale (invented, a ratio base only)", c.BOX["slab_scale_kN_m2"], ".1f", "kN/m2")
for q in rows:
    if q[1] == "lead":
        r.kv(f"{q[0]} lead: average / scale", q[6] / c.BOX["slab_scale_kN_m2"], ".3f")
        r.kv(f"{q[0]} lead: ring / scale", q[7] / c.BOX["slab_scale_kN_m2"], ".3f")
if __name__ == "__main__":
    r.save(c.out("l_box"))

# ------------------------------------------------------------- d-pen
r = Report()
r.line("A straight bore in a lead wall: line of sight and best-line path (A-1124)")
a, w = c.PEN["bore_radius_mm"], c.PEN["wall_mm"]
# [start: pen]
theta_c = m.theta_clear_deg(a, w)
rows = []
for th in c.PEN["tilt_deg"]:
    L = m.min_wall_path_cm(a, w, th)    # cm of lead on the best line
    rows.append([th, 10 * L, math.exp(-muPb(E_main) * L) if th > 0 else 1.0])
# [end: pen]
r.kv("bore radius", a, ".1f", "mm")
r.kv("wall thickness at the bore", w, ".1f", "mm")
r.kv("largest clear angle atan(2a/w)", theta_c, ".2f", "deg")
r.table(["ray deg", "best-line Pb mm", "T at 0.364 MeV"], rows, [".1f", ".2f", ".3e"])
r.line()
Tfull = math.exp(-muPb(E_main) * w / 10)
r.kv("full wall, same line", Tfull, ".3e")
r.kv("full wall, I-131 line sum", m.transmission(kept, muPb, w / 10), ".3e")
r.kv("angle where the best line sees half the wall", next(
    (th for th in range(0, 90) if m.min_wall_path_cm(a, w, th) * 10 >= w / 2 and th > theta_c), float("nan")), ".0f", "deg")
r.kv("solid angle of the open cone, one side", 2 * math.pi * (1 - math.cos(math.radians(theta_c))), ".3f", "sr")
if __name__ == "__main__":
    r.save(c.out("l_pen"))
