"""Lessons of section c (decay modes): the decay modes of every campus
product with Q-values from AME2020 masses, and a check of the masses
against the ENSDF end-point energies (end-point + level = Q).

Outputs: expected/decay_q.txt, chapters/03/_03-gen-decay.qmd.
"""
from __future__ import annotations

import common
from common import data, model, Report, ltr, nuc_md, write_qmd

# (nuclide, daughter of the EC/beta+ side, daughter of the beta- side)
PRODUCTS = [
    ("F-18", "O-18", None), ("C-11", "B-11", None), ("N-13", "C-13", None),
    ("O-15", "N-15", None), ("Ga-68", "Zn-68", None),
    ("Ge-68", "Ga-68", None), ("Rb-82", "Kr-82", None),
    ("Sr-82", "Rb-82", None), ("Cu-64", "Ni-64", "Zn-64"),
    ("Zr-89", "Y-89", None), ("I-124", "Te-124", None),
    ("Lu-177", None, "Hf-177"), ("Yb-177", None, "Lu-177"),
    ("I-131", None, "Xe-131"), ("Te-131", None, "I-131"),
    ("Mo-99", None, "Tc-99"), ("Tc-99m", None, None),
]
UNIT_FA = {"min": "min", "h": "h", "d": "d", "s": "s", "a": "a"}

# End-point checks: (nuclide, mode, daughter, ENSDF end-point keV,
# level fed in the daughter keV and where that level energy comes from)
ENDPOINTS = [
    ("F-18", "B+", "O-18", None, 0.0, "ground state"),
    ("C-11", "B+", "B-11", None, 0.0, "ground state"),
    ("N-13", "B+", "C-13", None, 0.0, "ground state"),
    ("O-15", "B+", "N-15", None, 0.0, "ground state"),
    ("Ga-68", "B+", "Zn-68", None, 0.0, "ground state"),
    ("Rb-82", "B+", "Kr-82", None, 0.0, "ground state"),
    ("Cu-64", "B+", "Ni-64", None, 0.0, "ground state"),
    ("Cu-64", "B-", "Zn-64", None, 0.0, "ground state"),
    ("I-124", "B+", "Te-124", None, 0.0, "ground state"),
    ("Zr-89", "B+", "Y-89", None, "gamma:909.15", "Y-89 level"),
    ("Lu-177", "B-", "Hf-177", None, 0.0, "ground state"),
    ("I-131", "B-", "Xe-131", None, "gamma:364.489", "Xe-131 level"),
    ("Mo-99", "B-", "Tc-99", None, "Tc-99m", "Tc-99m level"),
]


def endpoint(nuc: str, mode: str) -> float:
    key = "beta_plus" if mode == "B+" else "beta_minus"
    return float(model.data.nuc(nuc)[key]["endpoint_keV"])


def level_keV(spec) -> float:
    if isinstance(spec, float):
        return spec
    if spec.startswith("gamma:"):
        return float(spec.split(":")[1])
    return float(data.nuc(spec)["excitation_keV"])


# [start: solve]
def q_decay(nuc: str, mode: str, daughter: str) -> float:
    """Q of one decay mode in keV from AME2020 atomic mass excesses."""
    if mode == "B+":
        return model.q_beta_plus(nuc, daughter) * 1000
    if mode in ("EC", "B-"):
        return model.q_ec(nuc, daughter) * 1000
    raise ValueError(mode)


def endpoint_check():
    rows = []
    for nuc, mode, dau, _, lev, where in ENDPOINTS:
        q = q_decay(nuc, mode, dau)
        e_lev = level_keV(lev)
        rows.append([nuc, mode, q, e_lev, q - e_lev, endpoint(nuc, mode)])
    return rows
# [end: solve]


def main() -> None:
    r = Report()
    r.line("Decay Q-values from AME2020 vs ENSDF end-point energies (keV)")
    r.line("end-point expected = Q - energy of the level fed in the daughter")
    r.line()
    rows = endpoint_check()
    r.table(["nuclide", "mode", "Q masses", "level", "Q-level",
             "ENSDF E_max"], [x + [] for x in rows],
            ["s", "s", ".2f", ".2f", ".2f", ".2f"])
    worst = max(rows, key=lambda x: abs(x[4] - x[5]))
    r.line()
    r.kv("largest |(Q-level) - E_max|",
         f"{abs(worst[4] - worst[5]):.2f} keV ({worst[0]})")
    r.line()
    r.line("Decay energies of every mode (keV)")
    tab = []
    for nuc, dplus, dminus in PRODUCTS:
        if dplus:
            qec = q_decay(nuc, "EC", dplus)
            tab.append([nuc, "EC", dplus, qec])
            if qec > 2 * model.ME * 1000:
                tab.append([nuc, "B+", dplus, qec - 2 * model.ME * 1000])
        if dminus:
            tab.append([nuc, "B-", dminus, q_decay(nuc, "B-", dminus)])
    r.table(["nuclide", "mode", "daughter", "Q keV"], tab,
            ["s", "s", "s", ".2f"])
    r.save("companion/ch03/expected/decay_q.txt")
    write_table()


def modes_md(nuc: str) -> str:
    fa = {"B+": "$\\beta^+$", "B-": "$\\beta^-$", "EC": ltr("EC"),
          "IT": ltr("IT")}
    parts = []
    for d in data.nuc(nuc)["decay"]:
        parts.append(f"{fa[d['mode']]} {ltr(format(float(d['br']), 'g'))}")
    return "، ".join(parts)


def write_table() -> None:
    lines = ["| هسته | نیمه‌عمر | مُدهای واپاشی و نسبت انشعاب (درصد) "
             "| هسته دختر | $Q$ ([keV]{.ltr}) | نسبت به دره پایداری |",
             "|---|-----|---------|-----|------|----|"]
    side_fa = {"both": "هر دو واپاشی بتا", "EC/beta+": "غنی از پروتون",
               "beta-": "غنی از نوترون", "stable": "پایدار"}
    for nuc, dplus, dminus in PRODUCTS:
        h = data.nuc(nuc)["half_life"]
        hl = ltr(f"{h['value']} {UNIT_FA[h['unit']]}")
        dau, q = [], []
        if dplus:
            dau.append(nuc_md(dplus))
            q.append(f"{q_decay(nuc, 'EC', dplus):.1f}")
        if dminus:
            dau.append(nuc_md(dminus))
            q.append(f"{q_decay(nuc, 'B-', dminus):.1f}")
        if nuc == "Tc-99m":
            dau = [nuc_md("Tc-99")]
            q = [f"{float(data.nuc('Tc-99m')['excitation_keV']):.1f}"]
            side = "حالت برانگیخته"
        else:
            z, a = model.za(nuc)
            side = side_fa[model.beta_side(z, a)]
        qtxt = ltr(" / ".join(q))
        lines.append(f"| {nuc_md(nuc)} | {hl} | {modes_md(nuc)} | "
                     f"{'، '.join(dau)} | {qtxt} | {side} |")
    cap = (": مُدهای واپاشی محصولات و هسته‌های مادر پردیس همایون. نیمه‌عمر "
           "و نسبت انشعاب از [ENSDF]{.ltr} (پیوست @sec-app-c)؛ $Q$ از "
           "اضافه جرم‌های [AME2020]{.ltr}: $Q_\\mathrm{EC}$ برای هسته غنی از پروتون "
           "و $Q_{\\beta^-}$ برای هسته غنی از نوترون. برای $^{99m}\\mathrm{Tc}$ انرژی "
           "تراز برانگیخته آمده است. نتیجه آموزشی — مقدار طراحی نیست. "
           "{#tbl-ch03-decay-modes}")
    write_qmd("decay", "\n".join(lines) + "\n\n" + cap)


if __name__ == "__main__":
    main()
