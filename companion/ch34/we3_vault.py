"""WE 34-3 (D): vault concrete, unshielded cyclotron versus self-shielded unit
(teaching values). Output: expected/we3_vault.txt"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_vault as lv


def main():
    cs, i_ua, q = lv.source()
    rep = Report()
    lam, hrs = cs["lambda_cm"], cs["beam_hours_per_year"]
    rep.line("WE 34-3: concrete around the cyclotron room, and a self-shielded unit")
    h0 = lv.rate(0.0)
    rep.kv("neutrons per second", q, ".3e")
    rep.kv("dose rate at 2.3 m, no wall (mSv/h)", h0, ".0f")
    goal = c.P_A / hrs
    rep.kv("goal as a rate over the beam hours (mSv/h)", goal, ".1e")
    rep.kv("first estimate, distance fixed (cm)", lam * math.log(h0 / goal), ".1f")
    for p in (c.P_A, c.P_B):
        rep.kv(f"with 1/r2, goal {p} mSv/a (cm)", lv.wall_thickness(q, cs, p, 1.0), ".1f")
    ss = c.r("self_shielded")
    ann = lv.self_shielded_annual_mSv(ss, hrs)
    rep.kv("self-shielded unit: a year at 2 m (mSv)", ann, ".3f")
    for p in (c.P_A, c.P_B):
        rep.kv(f"extra concrete, goal {p} (cm)", max(0.0, lam * math.log(ann / p)), ".1f")
    rep.line("wall built for zone a with lambda 14; dose / goal if the true lambda is")
    t = lv.wall_thickness(q, cs, c.P_A, 1.0)
    for la in (11.4, 12.0, 14.0, 16.8):
        rep.line(f"{la:6.1f} {lv.rate(t, la) * hrs / c.P_A:10.2f}")
    extra, tb = lam * math.log(ann / c.P_B), lv.wall_thickness(q, cs, c.P_B, 1.0)
    rep.line("zone b, true lambda 20 % longer: dose / goal")
    rep.kv("room around the bare machine", lv.rate(tb, 1.2 * lam) * hrs / c.P_B, ".1f")
    rep.kv("wall beside the self-shielded unit", ann * math.exp(-extra / (1.2 * lam)) / c.P_B, ".2f")
    rep.save("companion/ch34/expected/we3_vault.txt")


if __name__ == "__main__":
    main()
