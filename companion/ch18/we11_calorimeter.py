"""WE 18-11: gamma heating from the synthetic calorimeter record (A-354):
three ways of reading q (initial slope of 2 and 4 points, fit of the whole
record), their scatter over many noisy records (A-359), the effect of a
larger heat loss, and the reading of a gamma thermometer (eq-ch18-gt).

    python companion/ch18/we11_calorimeter.py
"""
import numpy as np

from common import Report, data, model, save, t18
import calor_record

TAU_GRID = np.arange(40.0, 140.0, 1.0)


def readings(t, y, cp):
    s2 = calor_record.initial_slope(t, y, 2)
    s4 = calor_record.initial_slope(t, y, 4)
    _, tau0, _ = model.fit_exponential_rise(t, y, TAU_GRID)
    fine = np.arange(tau0 - 1.0, tau0 + 1.0, 0.01)
    t_inf, tau, _ = model.fit_exponential_rise(t, y, fine)
    return cp * s2, cp * s4, cp * t_inf / tau


def main() -> None:
    rep = Report()
    c, cp = calor_record.params()
    gt = t18("gamma_thermometer")
    t, y, true = calor_record.build()
    q2, q4, qf = readings(t, y, cp)
    rep.line(f"Record A-354: q true {c['q_true_W_per_g']} W/g, c_p {cp} J/(g K)")
    rep.table(["method", "q W/g", "q/q_true"],
              [["slope, 2 points", q2, q2 / c["q_true_W_per_g"]],
               ["slope, 4 points", q4, q4 / c["q_true_W_per_g"]],
               ["fit, whole record", qf, qf / c["q_true_W_per_g"]]],
              ["s", ".4f", ".4f"])
    rep.line()
    n = gt["mc_records"]
    rng = np.random.default_rng(gt["mc_seed"])
    out = []
    for _ in range(n):
        yy = true + c["noise_K"] * rng.standard_normal(len(t))
        out.append(readings(t, yy, cp))
    out = np.array(out)
    rep.line(f"{n} noisy copies (noise {c['noise_K']} K): mean and sd of q (W/g)")
    rep.table(["method", "mean", "sd", "sd %"],
              [[lab, out[:, k].mean(), out[:, k].std(),
                out[:, k].std() / out[:, k].mean() * 100]
               for k, lab in enumerate(["slope, 2 points", "slope, 4 points",
                                        "fit, whole record"])],
              ["s", ".4f", ".4f", ".3f"])
    rep.line()
    # larger heat loss: same q, h_L doubled
    t2 = t
    y2 = model.calorimeter_temperature(t2, c["q_true_W_per_g"], cp, 2 * c["loss_W_per_gK"])
    rep.line("Heat loss doubled (h_L = 0.020 W/(g K)), noiseless record")
    a, b, d = readings(t2, y2, cp)
    rep.kv("slope, 2 points", a / c["q_true_W_per_g"], ".4f", "x q_true")
    rep.kv("slope, 4 points", b / c["q_true_W_per_g"], ".4f", "x q_true")
    rep.kv("fit, whole record", d / c["q_true_W_per_g"], ".4f", "x q_true")
    rep.kv("plateau T_inf", y2[-1], ".2f", "K")
    rep.line()
    rho = float(data.reg("materials06.density_Al"))
    sens = model.gamma_thermometer_axial_dt(1.0, rho, gt["insulated_length_cm"],
                                            float(data.reg("hrr_safety13.clad_k")))
    dt_gt = gt["reading_K"]
    rep.line(f"Gamma thermometer reading {dt_gt} K (illustrative) in the same rod")
    rep.kv("sensitivity rho l^2/(8k)", sens, ".4f", "K per W/g")
    rep.kv("q = Delta T / sensitivity", dt_gt / sens, ".4f", "W/g")
    save(rep, "we11_calorimeter")


if __name__ == "__main__":
    main()
