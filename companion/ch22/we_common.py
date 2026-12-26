"""Shared helpers of the worked-example programs: decay power after one or
more Ch 14 cycles from the chapter's groups plus U-239/Np-239 (the same
function as lessons_d.ratio)."""
import math

import numpy as np

import common as c
import model as m

lam, a_h, a_u = c.groups()
Q = c.q_fission_MeV()
P0 = c.P_NOM
cyc = c.cycle()
T1 = cyc["fpd"] * 86400.0
net = c.network()
iu, inp = net.index("U-239"), net.index("Np-239")
R = c.u238_capture_per_fission()


def ratio(t, segments=None):
    """Decay power / P0 after the history `segments` (default one cycle)."""
    seg = segments or [(T1, 1.0)]
    fp = m.exp_history(t, seg, a_h, lam, Q)
    p1, p2 = m.u239_np239_power(t, seg[-1][0], R, net.lam[iu], net.lam[inp],
                                net.e_tot[iu], net.e_tot[inp], Q)
    return fp + (p1 + p2) * seg[-1][1]


def energy(t_end, segments=None, n=600):
    """Decay energy (J) released from shutdown to t_end."""
    s = np.concatenate(([0.0], np.logspace(-3, math.log10(t_end), n)))
    return float(np.trapezoid(ratio(s, segments), s)) * P0
