"""Lesson j-tuned: the amplification at tuning, and how ragged one record is."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

G = c.G
M, K = c.bldg3()
w, ph = m.modes(M, K)
f1 = w[0] / 2 / math.pi
fa0 = np.load(c.CACHE + "/_fa.npy")
t, a0, dt = c.motion()
r = Report()
r.line("equipment tuned to mode 1 (3.18 Hz), top floor; base record and 40 records")
NREC = 40
zes = (0.01, 0.03, 0.10)
res = {z: [] for z in zes}
zpas = []
sa5 = []
for k in range(NREC):
    _, ak, _ = c.motion(seed=1000 + k)
    fk = c.floor_acc(ak, dt)[2]
    zpas.append(float(np.max(np.abs(fk))))
    sa5.append(w[0] ** 2 * m.sdof_peaks(ak, dt, w[0], 0.05)[0])
    for z in zes:
        res[z].append(m.sdof_peaks(fk, dt, w[0], z)[2])
r.line("zeta_e  base record   mean of 40   sd     se(mean)   1/(2 zeta)")
base = {}
stat = {}
for z in zes:
    b = m.sdof_peaks(fa0[2], dt, w[0], z)[2] / G
    arr = np.array(res[z]) / G
    base[z] = b
    stat[z] = (arr.mean(), arr.std(ddof=1), arr.std(ddof=1) / math.sqrt(NREC))
    r.line(f"{z:6.2f} {b:11.3f} {arr.mean():11.3f} {stat[z][1]:7.3f} {stat[z][2]:9.3f} {1/(2*z):12.2f}")
r.kv("n records", NREC, "d")
zp = np.array(zpas) / G
r.kv("floor ZPA: mean, sd over records", zp.mean(), ".4f", "g")
r.kv("sd", zp.std(ddof=1), ".4f", "g")
sv = np.array(sa5) / G
r.kv("ground Sa(f1) 5 percent: mean", sv.mean(), ".4f", "g")
r.kv("sd", sv.std(ddof=1), ".4f", "g")
r.kv("coefficient of variation of ISRS(3 %)", stat[0.03][1] / stat[0.03][0], ".4f")
r.kv("mean ISRS(3 %) / mean Sa(f1)", stat[0.03][0] / sv.mean(), ".3f")
r.line()
r.line("cycles in the strong phase, and cycles needed to build 90 percent")
r.kv("strong-shaking window (2 s to 10 s)", 8.0, ".1f", "s")
r.kv("cycles of 3.18 Hz in it", 8.0 * f1, ".1f")
for z in zes:
    r.line(f"  zeta_e {z:4.2f}: ln(10)/(2 pi zeta) = {math.log(10)/(2*math.pi*z):7.2f} cycles")
r.kv("bandwidth of the floor signal 2 z_s f1", 2 * 0.05 * f1, ".3f", "Hz")
r.kv("bandwidth of the equipment 2 z_e f1", 2 * 0.03 * f1, ".3f", "Hz")
r.line()
r.line("floor ratio at tuning (3 percent): ISRS(floor j) / ISRS(floor 3), base record")
pk = [m.sdof_peaks(fa0[j], dt, w[0], 0.03)[2] for j in range(3)]
r.line("  " + " ".join(f"{p/pk[2]:.4f}" for p in pk))
r.line("  mode 1 shape ratios: " + " ".join(f"{ph[j,0]/ph[2,0]:.4f}" for j in range(3)))
r.save(c.out("l_tuned"))
c.publish(tuned_base_01=base[0.01], tuned_base_03=base[0.03], tuned_base_10=base[0.10], tuned_mean_03=stat[0.03][0],
          tuned_se_03=stat[0.03][2], tuned_cov_03=stat[0.03][1] / stat[0.03][0], tuned_mean_01=stat[0.01][0], tuned_mean_10=stat[0.10][0],
          tuned_floor1=pk[0] / pk[2], tuned_zpa_mean=zp.mean(), tuned_sa_mean=sv.mean(), tuned_n=NREC)
