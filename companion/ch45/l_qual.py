"""Lessons j-qual, j-test: required and test response spectra; resonance search by half-power."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report, write_csv

G = c.G
Q = c.R("qual")
fl = c.R("floor")
t, a, dt = c.motion()
ff = np.logspace(math.log10(1.5), math.log10(33.0), 45)
zr = 0.05
scales = [1 - fl["broaden_frac"], 1 - fl["broaden_frac"] / 2, 1.0, 1 + fl["broaden_frac"] / 2, 1 + fl["broaden_frac"]]
rrs = np.max([c.isrs(c.floor_acc(a, dt, s)[2], dt, ff, zr) for s in scales], axis=0) / G
p = dict(c.R("ground_motion"))
p["seed"], p["duration_s"], p["t_flat_s"] = Q["seed"], Q["duration_s"], 20.0
tt, ta = m.synth_motion(p, 1.0 * G)
trs1 = c.isrs(ta, dt, ff, zr) / G
r = Report()
r.line("required response spectrum (RRS): top floor, 5 percent, broadened +-15 percent")
r.line("test table motion: other seed, 30 s, zeta 0.05, unit-g peak scale")
r.kv("RRS peak", float(rrs.max()), ".3f", "g")
r.kv("RRS at highest frequency (ZPA-like)", float(rrs[-1]), ".3f", "g")
r.kv("test motion peak scale 1.0 g, TRS at 33 Hz", float(trs1[-1]), ".3f", "g")
ratio = trs1 / rrs
s_req = float(np.max(1.0 / ratio))
r.line()
r.kv("scale needed so that TRS >= RRS everywhere", s_req, ".4f")
r.kv("frequency where it binds", float(ff[np.argmax(1.0 / ratio)]), ".3f", "Hz")
r.line("scale   share of points with TRS < RRS   min TRS/RRS   max TRS/RRS")
rows = []
for sc in (0.5, 1.0, 1.5, 2.0, s_req, 1.1 * s_req):
    rr = sc * ratio
    share = float(np.mean(rr < 1.0))
    rows.append((sc, share, float(rr.min()), float(rr.max())))
    r.line(f"{sc:7.3f} {share:20.3f} {rr.min():16.3f} {rr.max():13.3f}")
r.kv("over-test: TRS/RRS at the scale that envelopes, max", rows[4][3], ".3f")
fover = float(ff[np.argmax(ratio)])
r.kv("at frequency", fover, ".3f", "Hz")
r.kv("points", len(ff), "d")
write_csv("diagrams/data/ch45-rrs.csv", ["f", "rrs", "trs"], [[ff[i], rrs[i], s_req * trs1[i]] for i in range(len(ff))])
r.line()
r.line("resonance search: sine sweep, equipment 8 Hz, zeta 0.03, transmissibility")
fn, zt = Q["f_equip_Hz"], Q["zeta_equip"]
r.line("step Hz   f_peak est   zeta est    error in zeta")
est = []
for df in (0.5, 0.25, 0.1, 0.05, 0.025):
    f = np.arange(fn - 3.0, fn + 3.0 + 1e-9, df)
    H = np.array([m.transmissibility(x / fn, zt) for x in f])
    z_, fp = m.half_power_zeta(f, H)
    est.append((df, fp, z_))
    r.line(f"{df:7.3f} {fp:12.4f} {z_:10.5f} {(z_-zt)/zt:+14.4f}")
r.kv("true zeta", zt, ".4f")
r.kv("true f_n", fn, ".4f", "Hz")
r.save(c.out("l_qual"))
c.publish(qual_sreq=s_req, qual_fbind=float(ff[np.argmax(1.0 / ratio)]), qual_overtest=rows[4][3], qual_rrs_peak=float(rrs.max()),
          qual_share_s1=rows[1][1], qual_zeta_est_05=est[0][2], qual_zeta_est_025=est[1][2], qual_zeta_est_01=est[2][2], qual_zeta_est_005=est[3][2],
          qual_zeta_est_0025=est[4][2])
