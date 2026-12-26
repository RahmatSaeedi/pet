"""WE 37-1 (N): the 1.50 $ in 0.5 s insertion with point kinetics, adiabatic
heating and feedback (TECDOC-643 problem definition). Hand route: the peak
sits where the net reactivity has fallen back to just below one dollar, and
the shutdown insertion is linear, so the time from the start of the
insertion to the peak is a division."""
import math

import numpy as np

import common as c
import scen as s
from homayoun import data
from homayoun.report import Report

D = c.dollar()
a = data.reg("hrr_kin12.anl_fast_leu_150")
res = s.ria(1.5, 0.5, 1.2)
ctl = c.c13.bench_scram()
i = int(res.P.argmax())
t_pk, P_pk = float(res.t[i]), float(res.P[i])
t_s = res.t_trip + ctl.delay                    # start of the insertion
rate = ctl.worth / ctl.duration / D             # $/s, absolute value
net = (res.rho_ext + res.rho_fb) / D
j = int(np.searchsorted(res.t, t_s))
net_s = float(np.interp(t_s, res.t, net))
net_pk = float(net[i])
# the feedback keeps falling while the shutdown is inserted: fuel heating
# rate P/Cf times the Doppler coefficient, with P about 100 MW (hand guess)
C_f = c.c13.thermal().Cf
af = float(data.reg("hrr.alpha_doppler"))
fd = float(data.reg("hrr_safety13.moderator_direct_heating"))
fb_rate = (1 - fd) * 100e6 / C_f * abs(af) / D          # $/s, magnitude
dt_hand1 = (net_s - 0.99) / rate
dt_hand = (net_s - 0.99) / (rate + fb_rate)
r = Report()
r.line("WE 37-1: 1.50 $ in 0.5 s from 1 W, benchmark shutdown definition")
r.kv("insertion ends at", 0.5, ".3f", "s")
r.kv("12 MW reached (trip) at", res.t_trip, ".4f", "s")
r.kv("insertion of the shutdown starts at", t_s, ".4f", "s")
r.kv("net reactivity when it starts", net_s, ".4f", "$")
r.kv("shutdown insertion rate", rate, ".1f", "$/s")
Lam, beta = c.c13.kin().Lam, c.BETA
tau_hand = Lam / (1.5 * beta - beta)
r.kv("prompt period Lambda/(rho - beta) with rho = 1.5 $", tau_hand * 1e3, ".2f", "ms")
r.kv("smallest period of the model run", c.m13.min_period(res) * 1e3, ".2f", "ms")
P05 = float(res.at("P", 0.5))
r.kv("power when the insertion ends (0.5 s)", P05 / 1e3, ".2f", "kW")
r.kv("hand: 12 MW / exp((t_trip - 0.5)/tau)",
     12e6 / math.exp((res.t_trip - 0.5) / tau_hand) / 1e3, ".2f", "kW")
r.line()
r.line("Hand route: dt = (net at start - 0.99 $) / rate")
r.kv("dt, shutdown insertion alone", dt_hand1 * 1e3, ".2f", "ms")
r.kv("peak time, shutdown insertion alone", t_s + dt_hand1, ".4f", "s")
r.kv("feedback rate at P = 100 MW: P(1-fd)/Cf |af|/beta", fb_rate, ".2f", "$/s")
r.kv("dt with the feedback rate added", dt_hand * 1e3, ".2f", "ms")
r.kv("peak time by hand", t_s + dt_hand, ".4f", "s")
r.kv("peak time, model", t_pk, ".4f", "s")
r.kv("net reactivity at the model peak", net_pk, ".4f", "$")
r.line()
r.line("Peak and energy against the benchmark (ANL, PARET)")
rows = [["peak power MW", P_pk / 1e6, a["p_peak_MW"]],
        ["time of peak s", t_pk, a["t_peak_s"]],
        ["energy to peak MJ", float(res.E[i]) / 1e6, a["e_peak_MJ"]],
        ["trip time s", res.t_trip, a["trip_s"]]]
r.table(["quantity", "model", "ANL"], rows, ["", ".4g", ".4g"])
r.line()
fb_pk = float(res.rho_fb[i]) / D
r.kv("feedback reactivity at the peak", fb_pk, ".4f", "$")
r.kv("fuel node rise at the peak", float(res.Tf[i] - res.Tf[0]), ".2f", "K")
r.kv("energy to the trip (1 W start)", float(res.E[np.searchsorted(res.t, res.t_trip)]) / 1e6, ".3f", "MJ")
r.save(c.out("we1_ria"))
