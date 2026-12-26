"""Chapter 51 checks: hand-written closed forms recomputed from the register, compared with the
programs' published values (expected/valid.json). Written to expected/checks.json.
Each check names what DIFFERS between the two routes (D-928): the closed form below is typed
from the lesson's own formula with literal numbers, the value is the program's output."""
import json
import math

import common as c

V = c.V()
checks = []


def add(name, value, hand, tol, differs):
    ok = abs(value - hand) <= tol * abs(hand)
    checks.append({"name": name, "value": value, "hand": hand, "rel_tol": tol, "ok": bool(ok), "differs": differs})
    assert ok, (name, value, hand)


add("fan_q_retrofit", V["we1_q"], (-300 + math.sqrt(300 ** 2 + 4 * (1100 / 1.5 ** 2 + 180) * 1100)) / (2 * (1100 / 1.5 ** 2 + 180)), 1e-12,
    "literal numbers typed here, program reads the register")
add("room_recovery", V["we4_trec"], math.log(7.5e5 / (1e7 * 0.2 ** 2.08)) / (30 / 3600), 1e-12, "hand logarithm against program")
add("damper_approx_n2", V["we5_a2"], (0.85 * 0.02) ** 2 + 0.15 * 0.02, 1e-12, "literal products against program")
add("damper_exact_n2", V["we5_e2"], 0.15 * 0.02 + (1 - 0.15 * 0.02) * (0.85 * 0.02) ** 2, 1e-12, "literal products against program")
add("chain_pair_P", V["we3_P_two"], 0.8 * (5e-4 + 0.9995 / 800) ** 2 + 0.2 * (5e-4 + 0.9995 / 800), 1e-12, "literal numbers against register")
add("test_Nup", V["we6_Nup"], 2000 * (28.3 * 1000 / 60) * 600, 1e-12, "literal numbers against register")
add("test_LD", V["we6_LD"], 2.71 + 4.65 * math.sqrt(30), 1e-12, "literal numbers against register")
add("mix_Ceq", V["mix_Ceq"], 5000.0 / (120 * 12 / 3600), 1e-12, "literal numbers against register")
add("net_leak_balance", V["we2_leak"], 0.03, 1e-9, "supply minus extract typed by hand; the solver never sees that sum")
add("ar_ratio_closed", V["ar_ratio"], V["ar_Rclosed"], 1e-5, "Chapter 32 numerical integral against the closed form of the same geometry")
_g = lambda A, d: 0.6 * A * math.sqrt(2 * d / 1.2)   # noqa: E731
_back, _in = _g(0.03, V["T1_ph"] - V["T1_pl"]), _g(0.004, -V["T1_ph"])
add("puzzle_cell_balance", V["T1_qcell"] + _back, _in, 2e-3, "gap flows typed from the two pressures against the fan flow of the network solver")
add("puzzle_share", V["pz_share"], _back / _in, 5e-3, "the same gap flows; share of the cell air that goes to the laboratory")
add("door_stop_flow", V["door_stop"], 2 / 3 * 0.6 * 2 * math.sqrt(2 * 9.80665 * 3 / 293.15 * 2), 1e-12, "literal numbers against register")
add("probe_ratio", V["probe_ratio"], (8.9465 + (471.667 - 8.9465) * 1e-3) / 471.667 / 1e-3, 1e-4, "leak and probe flow typed by hand")
for _x in (10, 25, 50):                       # the finding that holds in every random case
    add(f"random_{_x}_margin_and_flow", (V[f"rnd{_x}_shrink"] + V[f"rnd{_x}_less"]) / 2, 100.0, 1e-12, "count over the random sets against 'always'")
# Two ratios of the first edition, kept as checks of the fan curve and of the delay pipe.
_A, _B, _dp0, _q0, _s = 900 / 1.2 ** 2 + 220, 250.0, 900.0, 1.2, 0.8
_q_full = (-_B + math.sqrt(_B ** 2 + 4 * _A * _s ** 2 * _dp0)) / (2 * _A)
_q_naive = _s * V["drop_q"]
add("w2_fan_full_solve", _q_full, 0.69084, 1e-4, "closed-form quadratic with the fan curve scaled by s^2, against the printed l_f_drop value")
_r_fan = _q_full / _q_naive - 1.0
# Like-for-like at ONE residence time (30 s): plug flow against one mixed tank, the swap the lesson teaches.
_surv_tube = math.exp(-V["n16_lam"] * 30.0)
_surv_mix = 1.0 / (1.0 + V["n16_lam"] * 30.0)
_r_n16 = _surv_mix / _surv_tube
add("w2_n16_tube", _surv_tube, 0.054125, 1e-4, "exp(-lambda t) at 30 s against the printed l_e_n16 value")
add("w2_n16_mixed", _surv_mix, 0.25533, 1e-4, "1/(1+lambda tau) at 30 s against the printed l_e_n16 value")
add("w2_ratio_fan_full_over_naive_minus_1", _r_fan, 0.69084 / 0.7157 - 1.0, 2e-3,
    "ratio typed from the two printed l_f_drop flows (%.2f percent in prose) against the program's quadratic solve" % (100 * _r_fan))
add("w2_ratio_mixed_over_tube", _r_n16, 0.25533 / 0.054125, 1e-3,
    "ratio of the two printed l_e_n16 survivals at 30 s (factor %.2f in prose) against the program's closed forms" % _r_n16)
print("w2 ratios: fan %.4f, n16 %.4f" % (_r_fan, _r_n16))
with open(c.HERE + "/expected/checks.json", "w", encoding="utf-8", newline="\n") as fh:
    json.dump(checks, fh, indent=1, ensure_ascii=False)
    fh.write("\n")
print(f"{len(checks)} checks passed")
