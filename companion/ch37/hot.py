"""The explicit hot channel of Chapter 37: one plate and its half channels,
cut into axial cells, driven by the power and flow histories of the
core-average model. This is the second step of the two-step method that
TECDOC-643 (vol. 3, App. G-1, section 6.2) reports to give the same peak
temperatures as its two-channel model.

Power of the hot plate: average plate x 1.4 x 1.2 (Appendix G-0 and G-1),
axial shape a chopped cosine with peak 1.5. Flow: downward only; the model
stops before the flow reaches 15 % of its initial value. Wall heat transfer:
single phase by Dittus-Boelter; above the saturation temperature, when
boiling=True, the larger of the single-phase flux and McAdams' fully
developed nucleate boiling. No void feedback, no critical heat flux, no
clad melting: outside those the numbers mean nothing."""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

import common as c
from homayoun import data

c21 = c.load(21, "common")
c22, m22 = c.c22, c.m22
# McAdams (1949), read in a secondary source (nuclear-power.com, opened
# 2026-12-24; the exponent also in Oufer's thesis, Oregon State 1986):
# q = 0.074 (T_w - T_sat)^3.86 in Btu/(h ft2) and F, 0.1 to 0.6 MPa
C_MCADAMS = 0.074 * 3.15459 * 1.8 ** 3.86            # W/(m2 K^3.86), 2.26


def chopped_cosine(n: int, peak: float) -> np.ndarray:
    """Cell means of cos(pi (x - 1/2) s) with peak/mean = peak."""
    s = optimize.brentq(lambda s: (math.pi * s / 2) / math.sin(math.pi * s / 2)
                        - peak, 0.1, 1.0 - 1e-9) if peak < math.pi / 2 else 1.0
    x = np.linspace(-0.5, 0.5, n + 1)
    F = np.sin(math.pi * s * x)
    y = np.diff(F)
    return y / y.mean()


class HotChannel:
    def __init__(self, n=24, F_rl=None, F_e=None, F_z=None, boiling=True,
                 scale_h=1.0, film="DB"):
        F_rl = float(data.reg("hrr.hcf_radial_local")) if F_rl is None else F_rl
        F_e = float(data.reg("hrr.hcf_engineering")) if F_e is None else F_e
        F_z = float(data.reg("hrr.hcf_axial")) if F_z is None else F_z
        core = c22.Core()
        h19 = c.handover(19)
        self.n, self.boiling, self.sh, self.film = n, boiling, scale_h, film
        self.area = float(h19["heated_area_m2"])
        self.C2 = float(h19["plate_heat_capacity_J_K"]) / self.area   # J/m2K
        self.R_meat = float(h19["R_meat_m2K_W"])
        self.R_clad = float(h19["R_clad_m2K_W"])
        self.R = 2 / 3 * self.R_meat + self.R_clad
        self.fd = float(data.reg("hrr_safety13.moderator_direct_heating"))
        self.f = F_rl * F_e * chopped_cosine(n, F_z)
        self.Tin, self.W0 = core.Tin, core.W0
        self.Dh, self.Aflow = core.Dh, core.A
        self.Cw_vol = core.A * core.H / self.area              # m3 water / m2
        p20 = c.handover(20)
        z = (np.arange(n) + 0.5) / n
        p = (float(p20["p_channel_inlet_Pa"]) * (1 - z)
             + float(p20["p_channel_outlet_Pa"]) * z) / 1e5
        self.Tsat = np.array([c21.t_sat(x) for x in p])
        # property tables once, for speed
        T = np.linspace(20.0, 99.9, 81)
        k = np.array([c22.water(x, "k") for x in T])
        mu = np.array([c22.water(x, "mu") for x in T])
        cp = np.array([c22.water(x, "cp") for x in T])
        rho = np.array([c22.water(x, "rho") for x in T])
        self._T, self._cp, self._rcp = T, cp, rho * cp
        self._mu = mu
        self._st = 0.027 * mu ** -0.8 * (mu * cp / k) ** (1 / 3) * k
        self._db = 0.023 * mu ** -0.8 * (mu * cp / k) ** 0.4 * k
        self.cp0 = float(np.interp(self.Tin, T, cp))

    def h1(self, G, Tb, Tw=None):
        """Single-phase coefficient at mass flux G (kg/m2 s): Dittus-Boelter,
        or Sieder-Tate (film="ST") with the viscosity ratio at the wall."""
        f = self.sh * (abs(G) * self.Dh) ** 0.8 / self.Dh
        if self.film == "DB":
            return f * np.interp(Tb, self._T, self._db)
        Tw = Tb if Tw is None else np.minimum(Tw, 99.9)
        return (f * np.interp(Tb, self._T, self._st)
                * (np.interp(Tb, self._T, self._mu)
                   / np.interp(Tw, self._T, self._mu)) ** 0.14)

    def wall(self, Tf, Tb, G):
        """Surface flux (W/m2) and clad surface temperature."""
        Tw = None
        for _ in range(1 if self.film == "DB" else 4):
            h = self.h1(G, Tb, Tw)
            q = (Tf - Tb) / (self.R + 1 / h)
            Tw = Tf - q * self.R
        if self.boiling:
            hot = Tw > self.Tsat
            if np.any(hot):
                lo, hi = np.where(hot, self.Tsat, Tw), Tw.copy()
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    qc = (Tf - mid) / self.R
                    qw = np.maximum(h * (mid - Tb), C_MCADAMS
                                    * np.maximum(mid - self.Tsat, 0.0) ** 3.86)
                    up = qw > qc
                    hi, lo = np.where(up, mid, hi), np.where(up, lo, mid)
                Tw = np.where(hot, 0.5 * (lo + hi), Tw)
                q = np.where(hot, (Tf - Tw) / self.R, q)
        return q, Tw

    def run(self, t, P, W, dt=2.0e-4):
        """March the hot channel along P(t) (W, whole core heat) and W(t)
        (kg/s, whole core). Implicit in the plate-to-water exchange through
        a small step; returns the maxima and their times."""
        n = self.n
        qn = self.f / self.area                      # 1/m2 per W of the core
        dz_mass = self.area / n                      # heated area per layer

        def steady(P0, W0):
            G = W0 / self.Aflow
            Tb, Te = np.empty(n), np.empty(n)
            T = self.Tin
            for i in range(n):
                dT = P0 * qn[i] * dz_mass / (W0 * self.cp0)
                Tb[i] = T + dT / 2
                T += dT
                Te[i] = T
            q = (1 - self.fd) * P0 * qn
            Tw = Tb + 0.0
            for _ in range(12):
                Tw = Tb + q / self.h1(G, Tb, Tw)
            if self.boiling:
                Tw = np.minimum(Tw, self.Tsat + (q / C_MCADAMS) ** (1 / 3.86))
            return Tw + q * self.R, Te
        # the water state is the temperature LEAVING each layer; the plate
        # sees the mean of the entering and leaving water of its layer, so
        # the march and the steady start share one fixed point
        Tf, Te = steady(float(P[0]), float(W[0]))
        tt = np.arange(t[0], t[-1], dt)
        Pt, Wt = np.interp(tt, t, P), np.interp(tt, t, W)
        out = []
        for k, x in enumerate(tt):
            G = Wt[k] / self.Aflow
            up = np.concatenate(([self.Tin], Te[:-1]))
            q, Tw = self.wall(Tf, 0.5 * (up + Te), G)
            Tc = Tf + q * self.R_meat / 3            # plate centre
            Tout = Te[-1]
            j = int(np.argmax(Tw))
            out.append((x, Tw[j], Tc.max(), Tout, q[j], self.Tsat[j], j))
            Pq = Pt[k] * qn
            rcp = np.interp(Te, self._T, self._rcp)
            Tf = Tf + dt * ((1 - self.fd) * Pq - q) / self.C2
            Te = Te + dt * (self.fd * Pq + q - Wt[k] * self.cp0
                            * (Te - up) / dz_mass) / (rcp * self.Cw_vol)
        a = np.array(out)
        i, ic, io = int(a[:, 1].argmax()), int(a[:, 2].argmax()), int(a[:, 3].argmax())
        return dict(trace=a, clad=a[i, 1], t_clad=a[i, 0], centre=a[ic, 2],
                    t_centre=a[ic, 0], outlet=a[io, 3], t_out=a[io, 0],
                    Tsat=a[i, 5], clad0=a[0, 1], out0=a[0, 3],
                    flux=a[:, 4].max())
