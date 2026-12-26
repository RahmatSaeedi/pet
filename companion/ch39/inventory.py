"""Lesson c2/c3: radionuclide inventory of the HRR core from the Chapter 22
summation network (ENDF/B-VIII.0, 923 nuclides, D-914).  History: seven HRR
cycles (Chapter 14 cycle length) at 10 MW with the benchmark fissions per
joule and the ANL EOL fission shares.  Writes inventory_shutdown.csv (atoms)
and prints the group table.  HEAVY (about 90 s): run_all runs it once."""
from __future__ import annotations

import numpy as np

import common as c
from common import m, Report

m22 = c.load(22, "model")
CSV = "inventory_shutdown.csv"


def history_segments():
    cyc = c.c22().cycle()
    F = c.c22().fission_rate()
    n = int(c.reg("source_term.history")["cycles"])
    seg = []
    for i in range(n):
        seg.append((cyc["fpd"] * 86400.0, F))
        if i < n - 1:
            seg.append((cyc["outage_d"] * 86400.0, 0.0))
    return seg, cyc, F


def compute():
    net = c.net()
    seg, cyc, F = history_segments()
    N = m22.history_inventory(net, c.c22().mix_hrr(), seg)
    c.write_csv(CSV, ["name", "atoms"], [[n, repr(float(x))] for n, x in zip(net.names, N)])
    return net, N


def main():
    net, N = compute()
    act = net.lam * N
    r = Report()
    seg, cyc, F = history_segments()
    r.line("Inventory of the HRR core at shutdown (Chapter 22 network)")
    r.kv("nuclides in the network", len(net.names))
    r.kv("fission rate at 10 MW", F, ".4g", "1/s")
    r.kv("cycles x full-power days", f"{int(c.reg('source_term.history')['cycles'])} x {cyc['fpd']}")
    r.kv("total activity at shutdown", act.sum(), ".4e", "Bq")
    r.line()
    r.line("activity by chemical group (all nuclides of the group)")
    rows = []
    for g in c.GROUPS:
        idx = [i for i, n in enumerate(net.names) if c.group_of(n) == g]
        rows.append([g, len(idx), act[idx].sum(), act[idx].sum() / act.sum()])
    r.table(["group", "n", "A (Bq)", "share"], rows, ["s", "d", ".3e", ".3f"])
    r.save("companion/ch39/expected/inventory.txt")


if __name__ == "__main__":
    main()
