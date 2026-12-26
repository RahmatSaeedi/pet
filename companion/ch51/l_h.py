"""Lessons h-iso, h-clean, h-unidir, h-interface: clean-air classes as comparators, dilution, sweeping, the boundary."""
import math

import common as c
import model as m
from homayoun.report import Report

G, IF, OP, NET = c.R("gmp"), c.R("interface"), c.R("opening"), c.R("network")
FN = c.R("fan")


def class_limit(N, D_um, expo=G["class_exponent"]):
    """Recalled form C_N(D) = 10^N (0.1 / D)^expo per cubic metre (a classroom comparator)."""
    return 10.0 ** N * (0.1 / D_um) ** expo


def class_of(C, D_um, expo=G["class_exponent"]):
    return math.log10(C / (0.1 / D_um) ** expo)


# ------------------------------------------------------------------ h-iso
r = Report()
r.kv("exponent of the recalled law", G["class_exponent"], ".2f")
r.kv("reference size", G["D_ref_um"], ".2f", "um")
r.kv("(0.1/0.5)^2.08", (0.1 / 0.5) ** G["class_exponent"], ".6f")
r.kv("limit at N = 5, D = 0.5 um", class_limit(5, 0.5), ".1f", "1/m3")
r.kv("figure kept in the register (rounded)", G["iso5_limit_per_m3"], ".1f", "1/m3")
r.kv("rounding difference (base: computed)", G["iso5_limit_per_m3"] / class_limit(5, 0.5) - 1, ".5f")
r.line()
r.line("limit per cubic metre by class N and size D (um):")
r.line("  N    D=0.1     D=0.3     D=0.5     D=1.0     D=5.0")
for N in (3, 4, 5, 6, 7, 8):
    r.line(f"  {N}  " + " ".join(f"{class_limit(N, d):9.3g}" for d in (0.1, 0.3, 0.5, 1.0, 5.0)))
r.line()
V = G["sample_volume_L"] / 1000.0
r.kv("sample volume", V, ".4f", "m3")
for N in (5, 6, 7):
    lim = class_limit(N, 0.5)
    k = lim * V
    r.line(f"  N={N}: limit {lim:10.1f}/m3 -> {k:9.2f} counts per sample, relative sd {1 / math.sqrt(k):.4f}")
r.line()
r.line("size dependence at fixed class: C(0.5)/C(1.0) against 2^expo:")
r.kv("C(0.5)/C(1.0) at fixed N", class_limit(5, 0.5) / class_limit(5, 1.0), ".4f")
r.kv("2^2.08", 2 ** G["class_exponent"], ".4f")
r.save(c.out("l_h_iso"))
c.publish(iso_lim5=class_limit(5, 0.5), iso_lim7=class_limit(7, 0.5))

# ------------------------------------------------------------------ h-clean
r = Report()
Vr, ach, S = G["room_V_m3"], G["ach_per_h"], G["source_per_s"]
Qs = Vr * ach / 3600.0
Ceq = S / Qs
r.kv("room volume", Vr, ".1f", "m3")
r.kv("supply flow V n / 3600", Qs, ".5f", "m3/s")
r.kv("time constant 1/n", 3600.0 / ach / 60.0, ".3f", "min")
r.kv("steady concentration S / Q", Ceq, ".4e", "1/m3")
r.kv("equivalent class N at 0.5 um", class_of(Ceq, 0.5), ".4f")
r.line()
for N in (5, 6, 7, 8):
    lim = class_limit(N, 0.5)
    r.line(f"  N={N}: limit {lim:10.4g}/m3: ratio Ceq/limit {Ceq / lim:9.3f}, ach needed {S / (Vr * lim) * 3600.0:10.1f}/h")
r.line()
r.line("recovery after the source stops (C = Ceq e^{-n t}):")
for N in (7, 6, 5):
    lim = class_limit(N, 0.5)
    t = math.log(Ceq / lim) / (ach / 3600.0)
    r.line(f"  down to the N={N} limit: {t:8.1f} s = {t / 60.0:7.2f} min")
r.kv("100-fold drop: ln 100 / n", math.log(100.0) / (ach / 3600.0) / 60.0, ".3f", "min")
r.kv("10-fold drop: ln 10 / n", math.log(10.0) / (ach / 3600.0) / 60.0, ".3f", "min")
r.line()
r.line("effect of imperfect mixing (effectiveness e: Q_eff = e Q):")
for e in (1.0, 0.7, 0.5, 0.3):
    r.line(f"  e = {e:3.1f}: steady C {S / (e * Qs):.4e}/m3, class N {class_of(S / (e * Qs), 0.5):.3f}")
r.save(c.out("l_h_clean"))
c.publish(clean_Ceq=Ceq, clean_N=class_of(Ceq, 0.5), clean_t100=math.log(100.0) / (ach / 3600.0))

# ------------------------------------------------------------------ h-unidir
r = Report()
H = IF["unidir_height_m"]
v = IF["v_unidir_m_s"]
Au = Vr / H
Qu = v * Au
r.kv("room height", H, ".2f", "m")
r.kv("floor or section area V / H", Au, ".2f", "m2")
r.kv("sweep time H / v", H / v, ".3f", "s")
r.kv("sweep time in mixed-room time constants", (H / v) / (3600.0 / ach), ".5f")
r.kv("unidirectional flow v A", Qu, ".3f", "m3/s")
r.kv("equivalent air changes per hour", Qu * 3600.0 / Vr, ".1f", "1/h")
r.kv("ratio to the mixed room (20 /h)", Qu * 3600.0 / Vr / ach, ".2f")
r.kv("100-fold drop by sweeping (about 2 H / v after the source)", 2.0 * H / v, ".2f", "s")
r.kv("100-fold drop by dilution", math.log(100.0) / (ach / 3600.0), ".1f", "s")
r.kv("ratio dilution / sweep", math.log(100.0) / (ach / 3600.0) / (2.0 * H / v), ".1f")
r.kv("fan power ratio at equal pressure rise (flow ratio)", Qu / Qs, ".2f")
r.kv("velocity pressure of the sweep rho v^2/2", 0.5 * OP["rho_air_kg_m3"] * v * v, ".4f", "Pa")
r.kv("downstream concentration of a source S in the sweep", S / (v * Au), ".4e", "1/m3")
r.kv("same source in the mixed room (steady)", S / Qs, ".4e", "1/m3")
r.save(c.out("l_h_unidir"))
c.publish(uni_Q=Qu, uni_ratio=Qu / Qs, uni_sweep_s=H / v)

# ------------------------------------------------------------------ h-interface
r = Report()
dP = IF["dP_clean_to_cell_Pa"]
Ad = IF["A_door_m2"]
Cd, rho = OP["Cd"], OP["rho_air_kg_m3"]
Qgap = Cd * OP["gap_area_m2"] * math.sqrt(2 * dP / rho)
vx = m.door_exchange_velocity(OP["door_height_m"], OP["dT_door_K"], OP["T_air_K"], OP["g"])
Qdoor = 2 / 3 * Cd * Ad * math.sqrt(2) * vx    # net flow that just stops the exchange (lesson d-airlock)
v = Qdoor / Ad
r.kv("pressure step across the boundary", dP, ".1f", "Pa")
r.kv("flow through the gap under a closed door", Qgap, ".5f", "m3/s")
r.kv("gap velocity sqrt(2 dP / rho)", math.sqrt(2 * dP / rho), ".3f", "m/s")
r.kv("buoyant exchange velocity at the open door", vx, ".4f", "m/s")
r.kv("mean speed that just stops the exchange", v, ".3f", "m/s")
Qex = Cd * Ad / 3.0 * vx
r.kv("buoyant exchange flow Cd A sqrt(g H dT/T) / 3 (airlock lesson)", Qex, ".4f", "m3/s")
r.kv("exchange flow over the closed-door flow", Qex / Qgap, ".3f")
r.kv("exchange flow over the cell extract", Qex / NET["extract_cell_m3_s"], ".3f")
r.kv("flow that just stops the exchange, v A", Qdoor, ".3f", "m3/s")
r.kv("ratio needed flow / closed-door flow", Qdoor / Qgap, ".2f")
r.kv("cell extract flow of the network lesson", NET["extract_cell_m3_s"], ".3f", "m3/s")
r.kv("ratio needed flow / cell extract", Qdoor / NET["extract_cell_m3_s"], ".2f")
r.kv("mean door velocity if only the cell extract passes", NET["extract_cell_m3_s"] / Ad, ".4f", "m/s")
r.kv("pressure that makes that speed (Cd = 1)", 0.5 * rho * v * v, ".4f", "Pa")
r.kv("fan flow at the operating point (fan lesson)", c.V()["drop_q"], ".4f", "m3/s")
r.kv("needed flow over the fan flow", Qdoor / c.V()["drop_q"], ".4f")
r.save(c.out("l_h_interface"))
c.publish(if_Qgap=Qgap, if_Qdoor=Qdoor, if_vx=vx)
