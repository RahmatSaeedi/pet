"""Chapter 30: the teaching HPGe, its synthetic efficiency-calibration record,
the efficiency fit and the budgets of the two assays (shared by the lessons,
the worked examples and the hand-over file).

The "truth" is the teaching efficiency curve of register ch30.hpge (A-584);
the record is Poisson noise on top of it (A-587).
"""
from __future__ import annotations

import math

import numpy as np

import common as c
import model as m


def hp() -> dict:
    return c.t30("hpge")


def eps_true(e_kev: float) -> float:
    h = hp()
    return m.eps_peak(e_kev, h["eps_a"], h["eps_b"], h["eps_ec_keV"])


def fwhm_hpge(e_kev: float) -> float:
    d = c.qc()["detector_physics"]
    return m.hpge_fwhm(e_kev, d["fano_ge"]["value"], d["w_ge_eV"]["value"],
                       hp()["noise_fwhm_keV"])


def background_rate(e_kev: float) -> float:
    """Continuum b(E) in counts per second per keV (A-586)."""
    b = c.t30("background")
    return b["b0_cps_per_keV"] * math.exp(-e_kev / b["scale_keV"]) + b["b1_cps_per_keV"]


def calibration_record() -> list[dict]:
    """One row per calibration line: source, E, I, activity at the count
    date, true efficiency, background counts, gross-minus-background peak
    counts (Poisson) and the counting uncertainty of the efficiency."""
    cs = c.t30("calibration_set")
    rng = np.random.default_rng(cs["seed"])
    rows = []
    for nuc in ["Am-241", "Co-57", "Ba-133", "Na-22", "Cs-137", "Co-60"]:
        lam = c.lam_s(nuc)
        a_cert = cs["a_ref_Bq"][nuc]
        age = cs["age_d"][nuc] * 86400.0
        a_now = a_cert * math.exp(-lam * age)
        for e, i in c.lines(nuc):
            if e < 55.0 or nuc == "Na-22" and e < 600.0:
                continue
            eps = eps_true(e)
            t = cs["live_time_s"]
            mean = a_now * i * eps * t
            n = float(rng.poisson(mean))
            rows.append({"src": nuc, "E": e, "I": i, "A_now": a_now,
                         "A_cert": a_cert, "eps_true": eps, "N": n, "t": t,
                         "eps": n / (a_now * i * t),
                         "u_stat": 1.0 / math.sqrt(n)})
    return rows


def fit_efficiency(rows: list[dict], deg: int = 4, e0: float = 300.0):
    """Generalised least squares of ln eps on x = ln(E/e0). The covariance of
    the data in ln eps: diagonal counting variance plus a block of ONE common
    relative variance (the certificate uncertainty is shared by the lines of one
    source; sources are independent of each other)."""
    cs = c.t30("calibration_set")
    x = np.log(np.array([r["E"] for r in rows]) / e0)
    y = np.log(np.array([r["eps"] for r in rows]))
    n = len(rows)
    cov = np.diag([r["u_stat"] ** 2 for r in rows])
    for i in range(n):
        for j in range(n):
            if rows[i]["src"] == rows[j]["src"]:
                cov[i, j] += cs["cert_rel_unc"] ** 2
    beta, cb, chi2, dof = m.gls_fit(x, y, cov, deg)
    return {"beta": beta, "cov": cb, "chi2": chi2, "dof": dof, "e0": e0, "deg": deg}


def eps_fit(fit: dict, e_kev: float) -> tuple[float, float]:
    """(eps, u_rel) from the fit at energy E."""
    ly, u = m.poly_eval(fit["beta"], fit["cov"], math.log(e_kev / fit["e0"]))
    return math.exp(ly), u


# ------------------------------------------------------------------- budgets
def dc_budget(nuclide: str = "F-18") -> list[dict]:
    """Relative-uncertainty budget of a dose-calibrator assay (model
    A = R_net * C_ref * C_set * C_geo * C_lin * exp(lambda dt)); every input
    is a relative standard uncertainty (A-589); c_rel is the relative
    sensitivity (+1 for a factor, lambda dt-type for the time)."""
    a = c.t30("assay_inputs")
    lam = c.lam_s(nuclide)
    rows = [
        ("repeat", "readings (mean of n)", 1.0, a["repeat_rel"] / math.sqrt(a["readings"]), "A"),
        ("bkg", "background subtraction", 1.0, a["bkg_rel"], "B"),
        ("ref", "reference-source calibration", 1.0, a["ref_source_rel"], "B"),
        ("set", "setting for this nuclide and container", 1.0, a["setting_rel"], "B"),
        ("geo", "geometry and volume", 1.0, a["geometry_rel"], "B"),
        ("lin", "linearity", 1.0, a["linearity_rel"], "B"),
        ("time", "decay-correction time", lam, a["timing_s"], "B"),
    ]
    return _rows(rows)


def _rows(rows) -> list[dict]:
    """Add the Chapter 17 class: random (repeatability, counting, background)
    or systematic of unknown sign (everything else)."""
    rnd = {"repeat", "count", "bkg"}
    return [{"key": k, "name": n, "c": cc, "u": u, "type": t, "cu": cc * u,
             "cls": "random" if k in rnd else "systematic"}
            for k, n, cc, u, t in rows]


def hpge_budget(fit: dict, e_kev: float, n_net: float, u_n: float,
                nuclide_line: tuple[float, float, float], lam: float,
                delay_s: float, t_real_s: float) -> list[dict]:
    """Relative budget of an HPGe assay of one line:
    A = N / (eps I t_live) * C_sum * C_dec * exp(lam dt).
    nuclide_line = (E, I, u_I as a fraction). Relative c are 1 for factors."""
    h = c.t30("hpge_assay_inputs")
    eps, u_eps = eps_fit(fit, e_kev)
    _, i, ui = nuclide_line
    rows = [
        ("count", "net peak counts", 1.0, u_n / n_net, "A"),
        ("eps", "full-energy-peak efficiency (fit)", 1.0, u_eps, "B"),
        ("I", "emission probability", 1.0, ui, "B"),
        ("geo", "source position and geometry", 1.0, h["geometry_rel"], "B"),
        ("sum", "coincidence summing correction", 1.0, h["summing_rel"], "B"),
        ("dead", "dead time and live-time clock", 1.0, h["dead_rel"], "B"),
        ("time", "decay correction (timing)", lam, h["timing_s"], "B"),
    ]
    return _rows(rows)


def combine(rows: list[dict]) -> dict:
    uc, cont = m.gum_combine([r["c"] for r in rows], [r["u"] for r in rows])
    rnd = math.sqrt(sum(v * v for v, r in zip(cont, rows) if r["cls"] == "random"))
    sysu = math.sqrt(sum(v * v for v, r in zip(cont, rows) if r["cls"] == "systematic"))
    return {"uc": uc, "U": 2.0 * uc, "shares": m.variance_shares(cont), "cont": cont,
            "random": rnd, "systematic": sysu}
