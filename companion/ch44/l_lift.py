"""Lesson g-lift: lifting-path geometry: sling angle, hook height budget,
pendulum swing. Geometry only; no rating of any crane and no procedure."""
import math

import common as c
import model as m
from homayoun.report import Report

M = c.R("maintenance")
K = c.R("crane")
rho = c.density("concrete")
t_plug = c.hv(34, "vault.wall_concrete.zone_a") / 100.0
W_plug_t = M["plug_w_m"] * M["plug_h_m"] * t_plug * rho
g = 9.81
r = Report()
r.kv("plug weight", W_plug_t * 1000 * g / 1000, ".2f", "kN")
r.line()
r.line("two-leg sling, leg tension T = W/(2 sin(beta)), beta from the horizontal:")
r.line("  beta deg  T/W     T kN (plug)   length for half-spacing 0.60 m")
for beta in (75, 60, 45, 30, 15):
    T = m.sling_tension(W_plug_t * 1000 * g / 1000, beta)
    r.line(f"  {beta:6d}  {1 / (2 * math.sin(math.radians(beta))):6.3f}  {T:10.2f}   {m.sling_length(0.60, beta):8.3f} m")
r.kv("with dynamic factor 1.15 at 60 deg", K["dyn_factor"] * m.sling_tension(W_plug_t * g, 60), ".2f", "kN")
r.line()
r.line("hook height budget: obstacle + clearance + component + sling apex + block")
apex = K["sling_half_spacing_m"] * math.tan(math.radians(K["sling_angle_deg"]))
r.kv("sling apex height above the lugs", apex, ".4f", "m")
for nm, h in (("plug lying (1.20 high)", 1.20), ("plug upright", t_plug), ("yoke (1.40 high)", M["yoke_h_m"])):
    need = K["obstacle_m"] + K["clearance_m"] + h + apex + K["block_min_m"]
    r.line(f"  {nm:<24} need {need:6.3f} m  max {K['hook_height_max_m']:.2f}  margin {K['hook_height_max_m'] - need:+.3f}")
r.line()
Lr = K["rope_len_m"]
r.kv("pendulum period, rope 6.0 m", m.pendulum_period(Lr), ".3f", "s")
phi = math.degrees(math.atan(K["accel_m_s2"] / g))
r.kv("equilibrium swing angle for a = 0.10 m/s2", phi, ".4f", "deg")
r.kv("lateral displacement of the load", Lr * math.tan(math.radians(phi)), ".4f", "m")
for a_ in (0.05, 0.1, 0.3, 0.5):
    r.line(f"  a={a_:4.2f} m/s2: angle {math.degrees(math.atan(a_ / g)):6.3f} deg, displacement {Lr * a_ / g * 100:6.2f} cm")
r.kv("a ramp-up time that keeps the 0.10 m/s2 for 0.5 m/s", 0.5 / 0.10, ".1f", "s")
r.kv("distance covered while ramping", 0.5 * 0.10 * 5.0 ** 2, ".2f", "m")
# residual swing after a constant-acceleration ramp of duration Tr: closed form
# against a nonlinear RK4 integration of the pendulum (independent route)
r.line()
r.line("ramp duration Tr, constant a = 0.10 m/s2 then stop; residual swing amplitude")
w0 = math.sqrt(g / Lr)
Tper = 2 * math.pi / w0
a0 = K["accel_m_s2"]


def rk4_residual(Tr, dt=0.002, tail=40.0):
    def f(t, th, om):
        acc = a0 if t < Tr else 0.0
        return om, -(g / Lr) * math.sin(th) - (acc / Lr) * math.cos(th)
    t, th, om = 0.0, 0.0, 0.0
    peak = 0.0
    n = int((Tr + tail) / dt)
    for _ in range(n):
        k1 = f(t, th, om)
        k2 = f(t + dt / 2, th + dt / 2 * k1[0], om + dt / 2 * k1[1])
        k3 = f(t + dt / 2, th + dt / 2 * k2[0], om + dt / 2 * k2[1])
        k4 = f(t + dt, th + dt * k3[0], om + dt * k3[1])
        th += dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        om += dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        t += dt
        if t > Tr:
            peak = max(peak, abs(th))
    return peak


r.line("  Tr s   closed form deg   RK4 deg   displacement cm (closed)")
for Tr in (1.0, 2.457, 4.0, Tper, 7.0, 2 * Tper):
    cf = 2 * (a0 / g) * abs(math.sin(w0 * Tr / 2))
    nu = rk4_residual(Tr)
    r.line(f"{Tr:7.3f} {math.degrees(cf):12.4f} {math.degrees(nu):10.4f} {Lr * cf * 100:12.2f}")
    if Tr == 2.457:
        c.publish(lift_swing_cf_deg=math.degrees(cf), lift_swing_rk4_deg=math.degrees(nu))
r.kv("period 2 pi sqrt(L/g)", Tper, ".4f", "s")
c.publish(lift_apex=apex, lift_T60_kN=m.sling_tension(W_plug_t * g, 60))
r.save(c.out("l_lift"))
