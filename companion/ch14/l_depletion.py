"""Lessons sec-ch14-c-balance and sec-ch14-c-power: one fuel nuclide at
constant flux and at constant power.

Inputs: ANL three-group U-235 cross sections (fresh LEU cell) and the ANL
BOL core-average group fluxes (benchmark, tag b); the average standard
element of A-261 (390 g U-235, power share 10 MW / 23.957 elements).
Writes expected/l_balance.txt, expected/l_power.txt and the plot data
diagrams/data/ch14-depletion.csv (constant flux vs constant power).
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import model
from homayoun.report import Report, write_csv

DAY = model.DAY


# [start: solve]
def balance_inputs() -> dict:
    """Rates per U-235 atom at the ANL BOL core-average flux (lesson L3)."""
    x = c.anl_xs3()
    phi = c.anl_flux("bol")
    sa = [x[g][0] for g in range(3)]
    sf = [x[g][1] for g in range(3)]
    parts = [s * p * model.BARN for s, p in zip(sa, phi)]
    ra = sum(parts)
    rf = model.group_rate(sf, phi)
    t5 = -math.log(0.95) / ra
    return dict(phi=phi, sa=sa, sf=sf, parts=parts, ra=ra, rf=rf,
                sig1=model.one_group_sigma(sa, phi), phi_tot=sum(phi),
                t5=t5, fluence5=-math.log(0.95) / (ra / sum(phi)))
# [end: solve]


def power_inputs(b: dict) -> dict:
    """Constant power for the average fresh element (lesson L4)."""
    n25 = c.element_n0()[0]
    fe = c.element_fission_rate()
    alpha = b["ra"] / b["rf"] - 1.0
    rate = (1.0 + alpha) * fe                     # U-235 atoms destroyed per s
    t5_power = 0.05 * n25 / rate
    amp0 = fe / (b["rf"] * n25)                   # flux needed / ANL BOL flux
    b_bol = 0.242                                 # mean of the BOL map (Ch 10)
    amp_bol = amp0 / (1.0 - b_bol)
    # the full chain model (Pu fissions share the power)
    cd = c.chain_data()
    ts, ns, amps = model.deplete_constant_power(
        cd, c.anl_flux("bol"), c.element_n0(), fe, 1.0 * DAY, 400)
    bpct = 100.0 * (1.0 - ns[:, 0] / ns[0, 0])
    t5_model = float(np.interp(5.0, bpct, ts)) / DAY
    return dict(n25=n25, fe=fe, alpha=alpha, rate=rate, t5_power=t5_power,
                amp0=amp0, b_bol=b_bol, amp_bol=amp_bol, ts=ts, ns=ns,
                amps=amps, bpct=bpct, t5_model=t5_model,
                ra_fresh=b["ra"] * amp0)


def main():
    b = balance_inputs()
    r = Report()
    r.line("One nuclide at constant flux: U-235 at the ANL BOL core flux")
    r.table(["group", "phi_g 1/(cm2 s)", "sigma_a b", "sigma_f b",
             "sigma_a phi 1/s"],
            [[g + 1, b["phi"][g], b["sa"][g], b["sf"][g], b["parts"][g]]
             for g in range(3)],
            ["d", ".4e", ".4f", ".4f", ".4e"])
    r.kv("absorption rate per atom r_a", b["ra"], ".4e", "1/s")
    r.kv("fission rate per atom r_f", b["rf"], ".4e", "1/s")
    r.kv("thermal-group share of r_a", b["parts"][2] / b["ra"], ".4f")
    r.kv("total flux (three groups)", b["phi_tot"], ".4e", "1/(cm2 s)")
    r.kv("one-group sigma_a (flux-weighted)", b["sig1"], ".2f", "b")
    r.kv("time to 5 % at this flux", b["t5"] / DAY, ".2f", "d")
    r.kv("fluence (all groups) for 5 %", b["fluence5"], ".4e", "1/cm2")
    r.save("companion/ch14/expected/l_balance.txt")

    p = power_inputs(b)
    r = Report()
    r.line("Constant power: the average fresh standard element")
    r.kv("U-235 atoms N25(0)", p["n25"], ".4e")
    r.kv("fissions per second F_e", p["fe"], ".4e", "1/s")
    r.kv("alpha (spectrum-weighted)", p["alpha"], ".4f")
    r.kv("U-235 destroyed per second", p["rate"], ".4e", "1/s")
    r.kv("time to 5 % (all power from U-235)", p["t5_power"] / DAY, ".2f", "d")
    r.kv("time to 5 % (chain model, Pu shares)", p["t5_model"], ".2f", "d")
    r.kv("flux needed / ANL BOL flux (fresh)", p["amp0"], ".4f")
    r.kv("r_a at that flux", p["ra_fresh"], ".4e", "1/s")
    r.kv("same element at 24.2 % (U-235 only)", p["amp_bol"], ".4f")
    r.line()
    r.line("Chain model: flux amplitude needed at constant power")
    rows = []
    for d in (0, 10, 20, 30, 40, 50, 60):
        i = d
        amp = p["amps"][i] if i < len(p["amps"]) else p["amps"][-1]
        rows.append([d, p["bpct"][i], amp, amp / p["amps"][0],
                     1.0 / (1.0 - p["bpct"][i] / 100.0)])
    r.table(["day", "B %", "amp", "amp/amp0", "1/(1-B)"], rows,
            ["d", ".3f", ".4f", ".4f", ".4f"])
    r.save("companion/ch14/expected/l_power.txt")

    # plot data: N25/N0 at constant flux (fresh amplitude) and constant power
    days = np.arange(0, 401, 5.0)
    rows = []
    for d in days:
        t = d * DAY
        nf = float(model.remaining_constant_flux(p["ra_fresh"], 1.0, t))
        npw = float(model.remaining_constant_power(p["rate"] / p["n25"], t))
        nm = float(np.interp(t, p["ts"], p["ns"][:, 0] / p["ns"][0, 0]))
        rows.append([d, nf, npw, nm, 1.0 / npw])
    write_csv("diagrams/data/ch14-depletion.csv",
              ["day", "flux", "power", "model", "amp"], rows)


if __name__ == "__main__":
    main()
