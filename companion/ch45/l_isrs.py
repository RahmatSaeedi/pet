"""Lessons j-isrs: floor motion and floor response spectra of the three-storey building."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report, write_csv

t, a, dt = c.motion()
G = c.G
ze = c.R("damping")["zeta_equip"]
fl = c.R("floor")
M, K = c.bldg3()
w, ph = m.modes(M, K)
Gam, _ = m.participation(M, ph)
fa = c.floor_acc(a, dt)
zpa = np.max(np.abs(fa), axis=1)
r = Report()
r.kv("ground ZPA (Chapter 42)", c.PGA_G, ".4f", "g")
for j in range(3):
    r.kv(f"floor {j+1} peak acceleration (ZPA)", zpa[j] / G, ".4f", "g")
r.line("ratio floor ZPA / ground ZPA: " + " ".join(f"{zpa[j]/G/c.PGA_G:.3f}" for j in range(3)))
r.line("height ratio (4.5 m per storey):   0.333 0.667 1.000")
r.line("mode 1 shape, floors 1..3:         " + " ".join(f"{ph[j,0]/ph[2,0]:.3f}" for j in range(3)))
r.line()
fe = np.array(fl["f_equip_Hz"] + [w[0] / 2 / math.pi, w[1] / 2 / math.pi])
fe = np.sort(fe)
gnd = c.isrs(a, dt, fe, ze) / G
fl_ = [c.isrs(fa[j], dt, fe, ze) / G for j in range(3)]
Sa = np.array([w_i ** 2 * m.sdof_peaks(a, dt, w_i, 0.05)[0] for w_i in w])
Aj = np.abs(Gam * ph[2, :] * Sa)
r.line("equipment damping 0.03; peak absolute acceleration of the oscillator (g)")
r.line("  f Hz  ground  floor 1  floor 2  floor 3  approx(top)")
apx = []
for i, f in enumerate(fe):
    s = math.sqrt(sum((Aj[q] * m.transmissibility((w[q] / 2 / math.pi) / f, ze)) ** 2 for q in range(3)) + 0.0)
    apx.append(s / G)
    r.line(f"{f:7.3f} {gnd[i]:7.3f} {fl_[0][i]:8.3f} {fl_[1][i]:8.3f} {fl_[2][i]:8.3f} {apx[-1]:10.3f}")
r.line()
r.kv("peak of top-floor spectrum", float(fl_[2].max()), ".3f", "g")
r.kv("at frequency", float(fe[np.argmax(fl_[2])]), ".3f", "Hz")
r.kv("peak / floor ZPA", float(fl_[2].max()) / (zpa[2] / G), ".3f")
r.kv("peak / ground spectrum at that f", float(fl_[2].max() / gnd[np.argmax(fl_[2])]), ".3f")
# fine grid, unbroadened and broadened, for the figure
ff = np.logspace(math.log10(1.5), math.log10(35.0), 70)
scales = [1 - fl["broaden_frac"], 1 - fl["broaden_frac"] / 2, 1.0, 1 + fl["broaden_frac"] / 2, 1 + fl["broaden_frac"]]
base = c.isrs(fa[2], dt, ff, ze) / G
fan = np.array([c.isrs(c.floor_acc(a, dt, s)[2], dt, ff, ze) / G for s in scales])
env = fan.max(axis=0)
grd = c.isrs(a, dt, ff, ze) / G
write_csv("diagrams/data/ch45-isrs.csv", ["f", "ground", "top", "broad"], [[ff[i], grd[i], base[i], env[i]] for i in range(len(ff))])
i0 = int(np.argmax(base))
r.line()
r.line("peak broadening: shift all structure frequencies by +-15 percent (5 cases)")
r.kv("plain peak on the 70-point grid", float(base.max()), ".3f", "g")
r.kv("at f", float(ff[i0]), ".3f", "Hz")
r.kv("broadened envelope at that f", float(env[i0]), ".3f", "g")
r.kv("broadened peak", float(env.max()), ".3f", "g")
r.kv("envelope peak / plain peak", float(env.max() / base.max()), ".3f")
wide_u = ff[base > base.max() * 0.7]
wide_b = ff[env > env.max() * 0.7]
r.kv("width above 70% of peak, plain", float(wide_u.max() - wide_u.min()), ".3f", "Hz")
r.kv("width above 70% of peak, broadened", float(wide_b.max() - wide_b.min()), ".3f", "Hz")
r.kv("grid points, scales", len(ff) * len(scales), "d")
r.save(c.out("l_isrs"))
np.save(c.CACHE + "/_fa.npy", fa)
k1 = int(np.argmin(np.abs(fe - w[0] / 2 / math.pi)))
k2 = int(np.argmin(np.abs(fe - w[1] / 2 / math.pi)))
c.publish(isrs_zpa1=zpa[0] / G, isrs_zpa2=zpa[1] / G, isrs_zpa3=zpa[2] / G, isrs_peak3=float(fl_[2].max()), isrs_peak3_over_zpa=float(fl_[2].max()) / (zpa[2] / G),
          isrs_apx_f1=apx[k1], isrs_th_f1=float(fl_[2][k1]), isrs_apx_f2=apx[k2], isrs_th_f2=float(fl_[2][k2]),
          isrs_broad_peak=float(env.max()), isrs_plain_peak=float(base.max()), isrs_width_plain=float(wide_u.max() - wide_u.min()),
          isrs_width_broad=float(wide_b.max() - wide_b.min()), isrs_f1=w[0] / 2 / math.pi, isrs_floor2_8Hz=float(c.isrs(fa[1], dt, [8.0], ze)[0] / G),
          isrs_floor2_8Hz_broad=float(max(c.isrs(c.floor_acc(a, dt, s)[1], dt, [8.0], ze)[0] for s in scales) / G))
