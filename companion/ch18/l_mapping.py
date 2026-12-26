"""Lesson sec-ch18-f-mapping: an axial traverse in the flux trap fitted with a
chopped cosine by linearised least squares (eq-ch18-cosine), the hand
estimate of the centre shift from one symmetric pair (eq-ch18-z0), and the
calculated-to-measured ratio against the symmetric Chapter 10 shape
(eq-ch18-ce). Synthetic record A-353 (true shape: H = 60 + 2 x 8 cm).

    python companion/ch18/l_mapping.py
"""
import math

import numpy as np

from common import Report, csv, data, model, save, t18


def record():
    """Relative traverse: y_k = cos(pi (z_k - z0)/H) (1 + noise)."""
    m = t18("axial_map")
    h_act = float(data.reg("hrr.active_height")) / 10.0          # cm
    h_ext = h_act + 2 * float(data.reg("hrr.axial_reflector_savings_cm"))
    z = np.array(m["z_cm"], dtype=float)
    rng = np.random.default_rng(m["seed"])
    true = np.cos(math.pi * (z - m["z0_true_cm"]) / h_ext)
    y = true * (1 + m["noise_rel"] * rng.standard_normal(len(z)))
    return m, h_act, h_ext, z, y, true


def main() -> None:
    rep = Report()
    m, h_act, h_ext, z, y, true = record()
    rep.line(f"Synthetic traverse: H_true = {h_ext:.0f} cm, z0_true = "
             f"{m['z0_true_cm']} cm, noise {m['noise_rel']*100:.0f} % (A-353)")
    rep.table(["z cm", "y measured", "y true"], [[a, b, c] for a, b, c in zip(z, y, true)],
              [".1f", ".4f", ".4f"])
    rep.line()
    # hand estimate from the pair +/- 21 cm at the known H
    b = math.pi / h_ext
    i_p, i_m = int(np.where(z == 21.0)[0][0]), int(np.where(z == -21.0)[0][0])
    q = y[i_p] / y[i_m]
    z0_hand = (q - 1) / (q + 1) / (b * math.tan(b * 21.0))
    rep.line("Hand estimate of the shift from the pair z = +/-21 cm (eq-ch18-z0)")
    rep.kv("ratio y(+21)/y(-21)", q, ".4f")
    rep.kv("z0 from the pair", z0_hand, ".2f", "cm")
    rep.line()
    lo, hi, step = m["h_grid_cm"]
    grid = np.arange(lo, hi + step / 2, step)
    phi0, z0, h, rms = model.cosine_fit(z, y, grid)
    rep.line("Least-squares fit over H (eq-ch18-cosine)")
    rep.kv("fitted amplitude phi0 (relative)", phi0, ".4f")
    rep.kv("fitted centre z0", z0, ".2f", "cm")
    rep.kv("fitted extrapolated height H", h, ".2f", "cm")
    rep.kv("rms residual (relative)", rms, ".4f")
    rows = []
    for hh in (66.0, 71.0, 76.0, 81.0, 86.0):
        _, _, _, r = model.cosine_fit(z, y, np.array([hh]))
        rows.append([hh, r])
    rep.table(["H cm", "rms"], rows, [".1f", ".4f"])
    rep.line("(each row: H fixed, amplitude and z0 free)")
    # symmetric Chapter 10 shape: z0 = 0, H = 76, only the amplitude fitted
    cs = np.cos(math.pi * z / h_ext)
    amp = float(np.sum(y * cs) / np.sum(cs * cs))
    rms_sym = float(np.sqrt(np.mean((y - amp * cs) ** 2)))
    rep.kv("symmetric shape (z0 = 0, H = 76): amplitude", amp, ".4f")
    rep.kv("symmetric shape: rms residual", rms_sym, ".4f")
    rep.kv("symmetric rms / noise", rms_sym / m["noise_rel"], ".2f")
    rep.line()
    # axial average / peak over the active height
    def avg_over_peak(hh, zz0):
        bb = math.pi / hh
        half = h_act / 2
        return (math.sin(bb * (half - zz0)) + math.sin(bb * (half + zz0))) / (bb * h_act)
    rep.line("Axial average over the active height / peak value")
    rep.kv("Chapter 10 shape (H = 76, centred)", model.chopped_cosine_ratio(h_act, h_ext), ".4f")
    rep.kv("fitted shape", avg_over_peak(h, z0), ".4f")
    mid = math.cos(math.pi * z0 / h)
    rep.kv("fitted shape, midplane value / peak", mid, ".4f")
    rep.kv("fitted average / midplane value", avg_over_peak(h, z0) / mid, ".4f")
    rep.line()
    rep.line("C/E of the symmetric Chapter 10 shape against the fitted one")
    ce = []
    for zz in (-27.0, -15.0, 0.0, 15.0, 27.0):
        c = math.cos(math.pi * zz / h_ext)
        e = math.cos(math.pi * (zz - z0) / h) / math.cos(math.pi * z0 / h)
        ce.append([zz, c, e, c / e])
    rep.table(["z cm", "C (rel. z=0)", "E (rel. z=0)", "C/E"], ce, [".1f", ".4f", ".4f", ".4f"])
    zz = np.linspace(-38.0, 38.0, 77)
    csv("mapfit", ["z", "fit", "calc"],
        [[a, phi0 * math.cos(math.pi * (a - z0) / h), phi0 * math.cos(math.pi * z0 / h)
          * math.cos(math.pi * a / h_ext)] for a in zz])
    csv("mappts", ["z", "y"], [[a, b2] for a, b2 in zip(z, y)])
    save(rep, "l_mapping")


if __name__ == "__main__":
    main()
