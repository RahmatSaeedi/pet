"""Lesson sec-ch18-f-gamma: gamma heating by calorimetry. Adiabatic rate
(eq-ch18-adiabatic), the calorimeter with Newton heat loss (eq-ch18-cooling),
heating from the initial slope and from a fit of the whole record, and the
two gamma-thermometer temperature differences (radial and axial, eq-ch18-gt).

    python companion/ch18/l_gamma.py
"""
import numpy as np

from common import Report, csv, data, model, save, t18
import calor_record


def main() -> None:
    rep = Report()
    c, cp = calor_record.params()
    q, h_l = c["q_true_W_per_g"], c["loss_W_per_gK"]
    rep.line("Aluminium calorimeter (teaching record A-354)")
    rep.kv("true gamma heating q", q, ".3f", "W/g")
    rep.kv("specific heat c_p (Al, PARET)", cp, ".3f", "J/(g K)")
    rep.kv("loss coefficient h_L", h_l, ".4f", "W/(g K)")
    rep.kv("adiabatic rate q/c_p", model.adiabatic_rate(q, cp), ".4f", "K/s")
    tau = cp / h_l
    rep.kv("time constant tau = c_p/h_L", tau, ".1f", "s")
    rep.kv("steady rise T_inf = q/h_L", q / h_l, ".1f", "K")
    rep.line()
    t, y, true = calor_record.build()
    sel = [0, 1, 2, 3, 6, 9, 18, 30, 45, 60]
    rep.table(["t s", "T true K", "T meas K"], [[t[i], true[i], y[i]] for i in sel],
              [".0f", ".3f", ".3f"])
    rep.line()
    n0 = t18("gamma_thermometer")["fit_points_initial"]
    s = calor_record.initial_slope(t, y, n0)
    rep.line(f"Heating from the record (first {n0} points, then the whole record)")
    rep.kv("initial slope", s, ".4f", "K/s")
    rep.kv("initial slope, noise-free record", calor_record.initial_slope(t, true, n0),
           ".4f", "K/s")
    rep.kv("q = c_p x slope", cp * s, ".4f", "W/g")
    t_inf, tau_f, rms = model.fit_exponential_rise(t, y, np.arange(60.0, 120.0, 0.05))
    rep.kv("fit: T_inf", t_inf, ".2f", "K")
    rep.kv("fit: tau", tau_f, ".2f", "s")
    rep.kv("fit: q = c_p T_inf / tau", cp * t_inf / tau_f, ".4f", "W/g")
    rep.kv("fit: rms residual", rms, ".4f", "K")
    rep.kv("naive q = c_p T(600)/600", cp * y[-1] / t[-1], ".4f", "W/g")
    rep.line()
    rho = float(data.reg("materials06.density_Al"))
    k = float(data.reg("hrr_safety13.clad_k"))   # PARET Al clad, tag b
    r = c["gt_radius_cm"]
    lgt = t18("gamma_thermometer")["insulated_length_cm"]
    rep.line("Gamma thermometer, aluminium rod")
    rep.kv("radial: q rho R^2/(4k)", model.gamma_thermometer_dt(q, rho, r, k), ".4f", "K")
    rep.kv("axial: q rho l^2/(8k)", model.gamma_thermometer_axial_dt(q, rho, lgt, k), ".3f", "K")
    rep.kv("sensitivity, axial", model.gamma_thermometer_axial_dt(1.0, rho, lgt, k), ".3f",
           "K per W/g")
    csv("calor", ["t", "meas", "true"], [[a, b, d] for a, b, d in zip(t, y, true)])
    save(rep, "l_gamma")


if __name__ == "__main__":
    main()
