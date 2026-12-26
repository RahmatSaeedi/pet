"""Lesson g4: void channels and cracks in a photon wall (concrete, 1 MeV).

Normal channel of area fraction f: mean transmission (1-f)exp(-mu t)+f.
Slit seen at angle theta from the normal: trapezoid average over the entry
offset.  One exact-transport Monte Carlo check (periodic slit slab, the
book's Klein-Nishina physics list).  Teaching values are tag c: thicknesses,
void fractions, slit width and pitch are chosen by the book, not measured."""
import math

import common as C
import l_slab
import model_voids as V
from common import m

E_MEV = 1.0
T_LIST = [20.0, 40.0, 60.0, 80.0, 100.0]          # cm  (tag c)
F_LIST = [1.0e-4, 1.0e-3, 1.0e-2]                  # area fraction (tag c)
SLIT = {"t": 40.0, "w": 1.0, "pitch": 100.0}       # cm  (tag c)
ANGLES = [0.0, 0.5, 1.0, 1.432, 2.0, 3.0, 5.0, 10.0, 30.0, 60.0]
MC_CASES = [("normal", 40.0, 0.1, 100.0, 0.0, 1500000),
            ("normal", 80.0, 0.1, 100.0, 0.0, 1500000),
            ("slit 1deg", 40.0, 1.0, 100.0, 1.0, 1000000)]


def mu_concrete():
    return float(m.make_medium("concrete").mu(E_MEV))


# [start: solve]
def channel_table(mu, ts, fs):
    rows = []
    for f in fs:
        for t in ts:
            solid = math.exp(-mu * t)
            mean = V.mean_t_channel(mu, t, f)
            rows.append((f, t, solid, mean, mean / solid, f / mean))
    return rows


def slit_table(mu, s, angles):
    rows = []
    for a in angles:
        r = V.slit_mean_t(mu, s["t"], s["w"], s["pitch"], math.radians(a))
        rows.append((a, r["open"], r["solid"], r["mean"],
                     r["mean"] / r["solid"]))
    return rows
# [end: solve]


def mc_cases():
    med = m.make_medium("concrete")
    mu = float(med.mu(E_MEV))
    out = []
    for name, t, w, pitch, ang, n in MC_CASES:
        th = math.radians(ang)
        a = V.slit_mean_t(mu, t, w, pitch, th)
        r = V.slit_mc(med, E_MEV, t, w, pitch, th, n, seed=331)
        out.append((name, t, w / pitch, a, r))
    return out


def main():
    r = C.Report()
    mu = mu_concrete()
    r.line(f"Concrete, {E_MEV:g} MeV: mu = {mu:.5f} 1/cm, HVL "
           f"{math.log(2) / mu:.3f} cm, TVL {math.log(10) / mu:.2f} cm")
    r.line()
    r.line("Normal channel, narrow beam: T = (1-f) exp(-mu t) + f")
    r.table(["f", "t cm", "solid", "mean T", "mean/solid", "void share"],
            [list(x) for x in channel_table(mu, T_LIST, F_LIST)],
            [".0e", ".0f", ".3e", ".3e", ".3e", ".4f"])
    r.line()
    r.line("Crossover thickness t_c = ln((1-f)/f)/mu (void = solid term)")
    r.table(["f", "t_c cm"], [[f, V.crossover_t(mu, f)] for f in F_LIST],
            [".0e", ".1f"])
    r.line()
    r.line("Homogenised wall (wrong): exp(-(1-f) mu t) against the channel")
    rows = []
    for f in F_LIST:
        t = 60.0
        rows.append([f, math.exp(-(1 - f) * mu * t),
                     V.mean_t_channel(mu, t, f)])
    r.table(["f", "T homog", "T channel"], rows, [".0e", ".3e", ".3e"])
    s = SLIT
    r.line()
    r.line(f"Slit t={s['t']:g} cm, w={s['w']:g} cm, pitch {s['pitch']:g} cm "
           f"(f={s['w'] / s['pitch']:.2f}), beam at angle from the normal")
    r.line("  cut-off angle atan(w/t) = "
           f"{math.degrees(math.atan(s['w'] / s['t'])):.3f} deg")
    r.table(["theta deg", "open", "solid", "mean T", "mean/solid"],
            [list(x) for x in slit_table(mu, s, ANGLES)],
            [".3f", ".4f", ".3e", ".3e", ".3f"])
    r.line()
    r.line("Slab Monte Carlo, periodic slit, all photons (response/|cos|)")
    rows = []
    extra = []
    for name, t, f, a, mc in mc_cases():
        rows.append([name, t, f, a["mean"], mc["mean"], mc["se"],
                     mc["mean_void"], mc["mean"] - mc["mean_void"]])
        extra.append([name, t, mc["mean"] / a["mean"], mc["se"] / a["mean"],
                      (mc["mean"] - mc["mean_void"]) / a["solid"]])
    r.table(["case", "t cm", "f", "formula", "MC", "se", "slit-born",
             "solid-born"], rows,
            ["s", ".0f", ".0e", ".3e", ".3e", ".1e", ".3e", ".3e"])
    r.line()
    r.line("MC / formula and solid-born / exp(-mu t) (buildup-like factor)")
    r.table(["case", "t cm", "MC/formula", "rel se", "solid-born/solid"],
            extra, ["s", ".0f", ".3f", ".3f", ".3f"])
    xs = mu * 40.0
    rows = {x: b for x, b, _, _ in l_slab.compare("concrete")}
    b4, b7 = rows[4], rows[7]
    bi = b4 * (b7 / b4) ** ((xs - 4.0) / 3.0)
    r.line(f"l_slab B at {xs:.2f} mfp (log-linear between 4 and 7): {bi:.3f}")
    r.save("companion/ch33/expected/l_voids.txt")


if __name__ == "__main__":
    main()
