"""Plot data for the Chapter 22 figures added in the readability rewrite (v5):
ch22-ww, ch22-groups, ch22-actinides, ch22-buoy, ch22-lowflow, ch22-depth and
ch22-storage. Every value is computed here with the chapter's own functions or
read from the chapter's own outputs (dh_core, lessons_c, lessons_g); nothing is
typed. Run after run_all's lesson programs. Writes diagrams/data/ch22-*.csv
and prints the numbers the captions quote, so a caption can be checked."""
import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import write_csv

P0 = c.P_NOM


def rows_of(name, ncol):
    """Numeric rows of a text table in expected/<name>.txt with ncol fields."""
    out = []
    with open(c.ROOT_OUT(name), encoding="utf-8") as fh:
        for ln in fh:
            p = ln.split()
            if len(p) == ncol:
                try:
                    out.append([float(x) for x in p])
                except ValueError:
                    pass
    return out


# ---------------------------------------------------- ch22-ww (one cycle)
hist = c.load_csv("history")                     # t, inf, cycle, day, ww_cycle
sel = hist[:, 0] >= 1.0
write_csv(c.csv("ww"), ["t", "summation", "ww", "ratio"],
          [[t, s, w, w / s] for t, s, w in zip(hist[sel, 0], hist[sel, 2], hist[sel, 4])])
band = (hist[:, 0] >= 10.0) & (hist[:, 0] <= 3.0e4)
short = 1.0 - hist[band, 4] / hist[band, 2]
print(f"ww: WW below summation, 10 s - 8 h: {short.min()*100:.1f} .. {short.max()*100:.1f} %")
day = hist[:, 0] >= 86400.0
print(f"ww: WW/summation after 1 d: {np.min(hist[day, 4]/hist[day, 2]):.3f} .. "
      f"{np.max(hist[day, 4]/hist[day, 2]):.3f}")

# ------------------------------------------------ ch22-groups (fit error)
g = rows_of("l_groups_a", 3)
write_csv(c.csv("groups"), ["n", "err"], [[r[0], max(r[1], 1e-4)] for r in g])
print("groups:", ", ".join(f"{int(r[0])}: {r[1]:.3f}" for r in g))

# ------------------------------------------- ch22-actinides (act / FP)
src = c.load_csv("sources")                      # t, fp, act, fission
keep = (src[:, 0] >= 1.0) & (src[:, 0] <= 1.0e7)
ratio = src[keep, 2] / src[keep, 1]
write_csv(c.csv("actinides"), ["t", "ratio"], [[t, r] for t, r in zip(src[keep, 0], ratio)])
k = int(np.argmax(ratio))
print(f"actinides: at 1 s {ratio[0]:.4f}; peak {ratio[k]:.4f} at {src[keep, 0][k]/86400:.2f} d")

# ------------------------------------------------ ch22-buoy (core channels)
core = c.Core()
Tin = core.Tin
rho_in = c.water(Tin, "rho")
rows = []
for dT in np.linspace(0.0, 50.0, 51):
    Tm = Tin + dT / 2.0
    rows.append([dT, m.G * (rho_in - c.water(Tm, "rho")) * core.H,
                 m.G * rho_in * c.beta_water((Tin + Tm) / 2.0) * dT / 2.0 * core.H])
write_csv(c.csv("buoy"), ["dT", "table", "boussinesq"], rows)
print(f"buoy: rise 40 K -> {rows[40][1]:.2f} Pa (table), {rows[40][2]:.2f} Pa (Boussinesq)")

# ------------------------------------------- ch22-lowflow (h against flow)
k40 = c.water(40.0, "k")
Pr = c.water(40.0, "mu") * c.water(40.0, "cp") / k40
h_lam = m.nu_laminar_plates(2) * k40 / (2.0 * core.gap)
rows = []
for fr in np.logspace(-3, 0, 61):
    W = core.W0 * fr
    Re = core.reynolds(W, 40.0)
    rows.append([fr, m.dittus_boelter(Re, Pr) * k40 / core.Dh, h_lam, core.h_film(W, 40.0)])
write_csv(c.csv("lowflow"), ["frac", "db", "lam", "used"], rows)
# Dittus-Boelter goes as W^0.8 at fixed properties: exact crossing from any point
fr_x = rows[-1][0] * (h_lam / rows[-1][1]) ** (1.0 / 0.8)
print(f"lowflow: h_lam {h_lam:.0f}; Dittus-Boelter falls below it near W/W0 = {fr_x:.3f}")

# ------------------------------------ ch22-depth (saturation vs depth)
pool = c.ch22("pool")
sat = data.reg("water22.nist_saturation")
rho40 = c.water(40.0, "rho")
z_top = float(pool["core_top_depth_m"])
rows = []
for z in np.linspace(0.0, 12.0, 49):
    p = 1.01325e5 + rho40 * m.G * z
    rows.append([z, float(np.interp(p / 1e5, sat["p_bar"], sat["T_C"]))])
write_csv(c.csv("depth"), ["z", "Tsat"], rows)
with open(c.ROOT_OUT("l_nccore_a"), encoding="utf-8") as fh:
    one_min = [ln.split() for ln in fh if ln.startswith("1 min")][0]
dT, Tw, Tw_hot = float(one_min[5]), float(one_min[6]), float(one_min[7])  # '1','min',P,W,v,rise,Tw,Tw_hot
pts = [[z_top, core.Tpool + dT, Tw, Tw_hot]]
write_csv(c.csv("depth-pts"), ["z", "outlet", "wall", "wall_hot"], pts)
Ts_top = float(np.interp((1.01325e5 + rho40 * m.G * z_top) / 1e5, sat["p_bar"], sat["T_C"]))
print(f"depth: core top {z_top} m, T_sat {Ts_top:.2f} C; outlet {pts[0][1]:.2f}, "
      f"wall {Tw:.1f}, hot wall {Tw_hot:.1f} C")

# ------------------------------- ch22-storage (one element after discharge)
lam, a_h, _ = c.groups()
Q = c.q_fission_MeV()
net = c.network()
iu, inp = net.index("U-239"), net.index("Np-239")
R = c.u238_capture_per_fission()
share = int(data.reg("hrr.plates_standard")) / int(data.reg("hrr_safety13.plates_total"))
seg = c.cycle_segments(int(c.ch22("storage")["cycles_in_core"]), frac=share)


def element_W(t, segments):
    """Decay power of the element (W): groups plus U-239/Np-239 of the last
    cycle, the same sum as lessons_d.ratio."""
    fp = m.exp_history(t, segments, a_h, lam, Q)
    p1, p2 = m.u239_np239_power(t, segments[-1][0], R, net.lam[iu], net.lam[inp],
                                net.e_tot[iu], net.e_tot[inp], Q)
    return (fp + (p1 + p2) * segments[-1][1]) * P0


ts = np.logspace(np.log10(3600.0), np.log10(3.1536e8), 61)
full, last = element_W(ts, seg), element_W(ts, seg[-1:])
write_csv(c.csv("storage"), ["t_d", "full", "last"],
          [[t / 86400.0, a, b] for t, a, b in zip(ts, full, last)])
chk = element_W(np.array([2.592e6]), seg)[0]
print(f"storage: 30 d {chk:.1f} W (l_storage_a 475.2); ratio full/last at 1 a "
      f"{element_W(np.array([3.1536e7]), seg)[0]/element_W(np.array([3.1536e7]), seg[-1:])[0]:.2f}")
