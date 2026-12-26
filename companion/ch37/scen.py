"""Scenario runners shared by the lesson programs, the worked examples and
the hand-over: reactivity insertions (Chapter 13's two-node core on Chapter
12's reference kinetics matrix) and loss-of-flow runs (Chapter 22's teaching
model). One function per scenario, so that a number printed in two places
comes from one call."""
from __future__ import annotations

import math

import numpy as np

import common as c
from homayoun import data

m13, c13, c22, m22 = c.m13, c.c13, c.c22, c.m22
D = c.dollar()
# coolant hot-channel factor of the Ch 13 hot-spot estimate: radial-local x
# engineering = 1.4 x 1.2 = 1.68 on the core-average coolant rise
F_COOL = (float(data.reg("hrr.hcf_radial_local"))
          * float(data.reg("hrr.hcf_engineering")))
P0_RIA = float(data.reg("hrr_kin12.tr_initial_power"))      # 1 W, critical


# [start: opts]
def opts():
    o = c13.solver_opts()
    o["max_step"] = 1.0e-3
    return o
# [end: opts]


# [start: scram]
def scram(delay=None, worth=None, p_trip=None):
    s = c13.bench_scram()
    return m13.Scram(worth=s.worth if worth is None else worth,
                     delay=s.delay if delay is None else delay,
                     duration=s.duration,
                     p_trip=s.p_trip if p_trip is None else p_trip)
# [end: scram]


# [start: ria]
def ria(rho_dollar, t_ramp, t_end, trip=True, delay=None, worth=None,
        scale_f=1.0, scale_c=1.0, scale_h=1.0, max_step=None, ramp_max=None,
        P0=None):
    """Linear insertion of rho_dollar over t_ramp (t_ramp = 0: a step)
    from 1 W critical, benchmark shutdown definition when trip is True."""
    k = c13.kin()
    th = c13.thermal(scale_h=scale_h)
    fb = c13.feedback(scale_f, scale_c)
    rho = rho_dollar * D
    rmax = rho if ramp_max is None else ramp_max
    ext = (m13.step(rho) if t_ramp == 0.0 else
           m13.ramp(rho / t_ramp, rho_max=rmax))
    o = opts()
    if max_step:
        o["max_step"] = max_step
    p_start = P0_RIA if P0 is None else P0
    return m13.simulate(k, th, fb, p_start, t_end, rho_ext=ext,
                        scram=scram(delay, worth) if trip else None, **o)
# [end: ria]


# [start: ria_full]
TAIL = 1.5      # s kept after the start of the rod motion


def finished(r, trip=True):
    """The event is over: the shutdown has acted (when there is one), and at
    the end of the run power and mean plate temperature are both falling and
    below their maxima."""
    b = c13.bench_scram()
    if trip and (r.t_trip is None
                 or r.t[-1] < r.t_trip + b.delay + b.duration):
        return False
    return bool(r.P[-1] < 0.5 * r.P.max() and r.Tf[-1] < r.Tf[-2]
                and int(np.argmax(r.Tf)) < len(r.t) - 1)


def ria_full(rho_dollar, t_ramp, **kw):
    """The insertion followed until the shutdown has acted and the plates
    cool down. No number of this chapter may come from a run that stops
    earlier; the length is found here, never typed by a caller. Raises when
    the trip level is not reached in 3000 s."""
    for t_try, step in ((20.0, 0.02), (200.0, 0.05), (3000.0, 0.5)):
        first = ria(rho_dollar, t_ramp, t_try, max_step=step, **kw)
        if first.t_trip is not None:
            break
    else:
        raise RuntimeError("the trip level is not reached in 3000 s")
    t_end = max(first.t_trip, t_ramp) + TAIL
    r = ria(rho_dollar, t_ramp, t_end, max_step=1.0e-3 if t_end < 5 else 0.01,
            **kw)
    if not finished(r):
        raise RuntimeError("the run ends before the event does")
    return r
# [end: ria_full]


# [start: lof]
def lof(tau=None, P=None, flywheel=False, t_end=300.0, trip=True, n1=4001,
        n2=7000, max_step=0.5, scale_worth=1.0):
    """Loss-of-flow run of Chapter 22's teaching model. tau: exponential
    time constant of the pump flow; flywheel: Chapter 22's hyperbolic
    coastdown (A-422). Returns a dict of the traces and the maxima."""
    P = float(data.reg("hrr_safety13.lof_initial_power")) if P is None else P
    if flywheel:
        pp = c22.ch22("pump")
        core = c22.Core()
        w0 = float(pp["speed_rpm"]) * 2 * math.pi / 60
        P_sh = (c22.water(core.Tin, "rho") * m22.G * core.Q0
                * float(pp["head_m"]) / float(pp["efficiency"]))
        tau_h = m22.flywheel_tau(float(pp["I_rotor_kgm2"])
                                 + float(pp["I_flywheel_kgm2"]), w0, P_sh)
        fl = lambda t: 1.0 / (1.0 + t / tau_h)           # noqa: E731
    else:
        tau_h = None
        fl = lambda t: math.exp(-t / tau)                # noqa: E731
    M = c22.lof_model(fl, P_init=P)
    M.scram_worth *= scale_worth if trip else 0.0
    nm = M.kin.m
    te = np.concatenate((np.linspace(0, 20, n1),
                         np.linspace(20.02, t_end, n2)))
    t, Y, t_trip, (Tf0, Tc0) = m22.lof_simulate(M, t_end, t_eval=te,
                                                max_step=max_step)
    Tf, Tc, W = Y[1 + nm], Y[2 + nm], Y[3 + nm]
    n = Y[0]
    hc = c22.hot_channel(M.Tin, Tf, Tc)
    k = np.where(W < 0)[0]
    if len(k) and k[0] > 0:        # linear zero crossing, not the grid point
        j = k[0]
        frac = W[j - 1] / (W[j - 1] - W[j])
        t_rev = float(t[j - 1] + (t[j] - t[j - 1]) * frac)
    else:
        t_rev = float(t[k[0]]) if len(k) else math.nan
    t15 = (float(t[np.where(np.array([fl(x) for x in t]) <= 0.15)[0][0]])
           if np.any(np.array([fl(x) for x in t]) <= 0.15) else math.nan)
    early = t <= t15 if not math.isnan(t15) else t < t_trip + 5
    late = ~early
    i1 = int(np.argmax(np.where(early, Tf, -1)))
    i2 = int(np.argmax(np.where(late, Tf, -1)))
    h1 = int(np.argmax(np.where(early, hc, -1)))
    h2 = int(np.argmax(np.where(late, hc, -1)))
    return dict(t=t, Tf=Tf, Tc=Tc, W=W, n=n, hc=hc, trip=t_trip, t15=t15,
                rev=t_rev, Tf0=Tf0, Tc0=Tc0, Tf1=float(Tf[i1]),
                t1=float(t[i1]),
                Tf2=float(Tf[i2]), t2=float(t[i2]), hc1=float(hc[h1]),
                hc2=float(hc[i2]), hc2max=float(hc[h2]), t_hc2=float(t[h2]),
                Tout1=float(np.max(np.where(early, 2 * Tc - M.Tin, -1))),
                Tout1_hot=float(np.max(np.where(
                    early, M.Tin + F_COOL * (2 * Tc - 2 * M.Tin), -1))),
                Wmin=float(W.min()), tau_h=tau_h, M=M)
# [end: lof]


# [start: decay_ratio]
def decay_ratio(t):
    """Decay power / operating power after one Ch 14 cycle, summation with
    U-239/Np-239 (Chapter 22's we_common.ratio)."""
    from homayoun.chapters import load
    w = load(22, "we_common")
    return np.atleast_1d(w.ratio(np.atleast_1d(np.asarray(t, float))))
# [end: decay_ratio]


# [start: decay_energy]
def decay_energy(t_end, n=400):
    from homayoun.chapters import load
    w = load(22, "we_common")
    return float(w.energy(t_end, n=n))
# [end: decay_energy]
