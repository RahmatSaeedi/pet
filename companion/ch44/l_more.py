"""Numbers asked for by the reviews of Chapter 44 (2026-12-24), lesson by lesson."""
import math
import random

import common as c
import model as m
from homayoun import data

r = c.wrapped_report()
A, B, S = c.R("anthropometry"), c.R("body_ratios"), c.R("sight")
AL, D, E, H = c.R("alarm"), c.R("decon"), c.R("envelope"), c.R("hfe_stages")
mf, sf, mm_, sm = (A[k] / 1000 for k in ("stature_f_mean_mm", "stature_f_sd_mm", "stature_m_mean_mm", "stature_m_sd_mm"))
z05 = 1.6448536269514722

r.line("== c-task, c-hick")
T = c.R("task_times")
grab = lambda w: T["fitts_a_s"] + T["fitts_b_s"] * math.log2(0.5 / w + 1)
r.kv("handle twice as wide saves (0.50 m, 4 -> 8 cm)", grab(.04) - grab(.08), ".3f", "s")
r.kv("fixed part, hatch and look", 11 / 20.146, ".3f")
r.kv("manipulator slowness adds", (3.105 + 3.020) * 3 / 4, ".3f", "s")
r.kv("  as a share of the cycle", (3.105 + 3.020) * .75 / 20.146, ".3f")

r.line("== f-alarm")
for lam in (6, 60, 75):
    rho = lam * 45 / 3600
    r.line(f"  {lam}/h: rho {rho:.4f}, wait random {m.mm1_wq_s(lam, 45):.2f} s, fixed {m.md1_wq_s(lam, 45):.2f} s, elasticity {1 / (1 - rho):.1f}")
r.kv("P(wait > 60 s) at 60/h", .75 * math.exp(-.25 * 60 / 45), ".3f")
rc = 20.146 / 60
r.kv("busy with the hot cell, 60/h", rc + .75, ".3f")
r.kv("alarms per hour that fill the rest", (1 - rc) * 80, ".1f")

r.line("== f-burst: hidden consequences and late answers")
rng = random.Random(44)


def shown(mb, cut, n=200000):
    """Branching with Poisson(mb) daughters; every daughter alarm is not shown with
    probability cut, but still has daughters. -> mean number shown."""
    tot = 0
    for _ in range(n):
        gen, s = 1, 1
        while gen:
            kids = 0
            for _ in range(gen):
                L_, k_, p_ = math.exp(-mb), 0, 1.0
                while True:
                    p_ *= rng.random()
                    if p_ <= L_:
                        break
                    k_ += 1
                kids += k_
            s += sum(rng.random() > cut for _ in range(kids))
            gen = kids
        tot += s
    return tot / n


for mb in (.8, .9):
    n_ = m.branching_total(mb)
    r.line(f"  m={mb}: all {n_:.2f}; half not shown {1 + (n_ - 1) / 2:.2f} (sim {shown(mb, .5, 60000):.2f}); half not produced {m.branching_total(mb / 2):.2f}")
r.kv("60/h with half not shown: alarms per hour", 12 * 3, ".0f")
r.kv("  mean wait if independent", m.mm1_wq_s(36, 45), ".1f", "s")
med, sig, win = AL["response_median_min"], AL["response_sigma"], AL["window_min"]
p0 = m.p_late(win, med, sig)
r.kv("late with no queue", p0, ".5f")
for lam in (6, 60):
    p = m.p_late_with_wait(win, med, sig, lam, 45)
    c.publish(**{f"late_sum_{lam}": p})
    r.line(f"  {lam}/h, wait added draw by draw: {p:.5f}  ratio {p / p0:.3f}")

r.line("== e-anthro")
r.line("normal table: " + " ".join(f"{k / 10:.1f}:{m.Phi(k / 10):.4f}" for k in range(0, 36, 2)))
v1, v2 = (sf ** 2 + sm ** 2) / 2, ((mm_ - mf) / 2) ** 2
r.line(f"  variance: inside {v1:.5f}, between {v2:.5f}, share between {v2 / (v1 + v2):.3f}, sd {math.sqrt(v1 + v2):.4f}")
p5m = m.mix_ppf(.05, mf, sf, mm_, sm, .5)
a5 = ((mf - z05 * sf) + (mm_ - z05 * sm)) / 2
r.line(f"  mean of the two fifth percentiles {a5:.3f}, true {p5m:.3f}; below the mean one {m.mix_cdf(a5, mf, sf, mm_, sm, .5):.3f}")
wo = m.Phi((p5m - mf) / sf) * .5 / .05
r.kv("  women among the lowest five per cent", wo, ".3f")
lm = mm_ + z05 * sm
r.kv("  limit 1.820 with 50 % women, 30 % women", f"{m.mix_cdf(lm, mf, sf, mm_, sm, .5):.4f} {m.mix_cdf(lm, mf, sf, mm_, sm, .3):.4f}")
r.line("== e-corr")
j = m.biv_box(.8, -z05, z05)
r.line(f"  joint {j:.4f}; inside second given first {j / .9:.4f}; outside {1 - j / .9:.4f}")

r.line("== e-reach")
ss, rr = B["shoulder_height_over_stature"], B["arm_reach_over_stature"]
Hs = m.reach_interval(.60, 1.50, rr, ss)
zf, zm = (Hs[0] - mf) / sf, (Hs[0] - mm_) / sm
r.line(f"  z=1.50 x=0.60: roots {Hs[0]:.4f} {Hs[1]:.3f}; z women {zf:.3f} -> {1 - m.Phi(zf):.4f}; men {zm:.3f} -> {1 - m.Phi(zm):.4f}")
r.line(f"  coefficients: {ss ** 2 - rr ** 2:.4f} {2 * ss * 1.5:.3f} {1.5 ** 2 + .36:.3f}")
for x in (.60, .70):
    h0 = x / rr
    r.line(f"  x={x}: shortest who reaches {h0:.3f} m, at height {ss * h0:.3f} m; shorter users {m.mix_cdf(h0, mf, sf, mm_, sm, .5):.4f}")
for h in (1.452, 1.820):
    r.line(f"  H={h}: spare reach at z=1.20 {rr * h - math.hypot(.6, 1.2 - ss * h):.3f} m")
rng = random.Random(45)
r.line("  own scatter of shoulder and arm (means and sd of the source), correlation 0, 0.8:")
for x, zs in ((.60, (1.1, 1.4, 1.5, 1.6, 1.7, 1.8)), (.70, (1.2, 1.25, 1.3, 1.35, 1.4))):
    for z in zs:
        res = []
        for rho in (0.0, .8):
            hit, n = 0, 100000
            for q in range(n):
                g = "f" if q % 2 else "m"
                u, v = rng.gauss(0, 1), rng.gauss(0, 1)
                sh = B[f"shoulder_{g}_mean_mm"] + B[f"shoulder_{g}_sd_mm"] * u
                ar = B[f"arm_{g}_mean_mm"] + B[f"arm_{g}_sd_mm"] * (rho * u + math.sqrt(1 - rho ** 2) * v)
                hit += math.hypot(1000 * x, 1000 * z - sh) <= ar
            res.append(100 * hit / n)
        iv = m.reach_interval(x, z, rr, ss)
        one = 100 * (m.mix_cdf(iv[1], mf, sf, mm_, sm, .5) - m.mix_cdf(iv[0], mf, sf, mm_, sm, .5)) if iv else 0
        r.line(f"    x={x:.2f} z={z:.2f}: one ratio {one:6.2f} %; own scatter {res[0]:5.1f} to {res[1]:5.1f} %")
        c.publish(**{f"reach_{int(100 * x)}_{int(100 * z)}": one / 100})

r.line("== e-sight")
seat, ch, cd, DD = S["seat_height_m"], S["console_edge_height_m"], S["console_edge_depth_m"], S["display_distance_m"]
F = lambda g, e: m.Phi((1000 * (e - seat) - B[f"seated_eye_{g}_mean_mm"]) / B[f"seated_eye_{g}_sd_mm"])
for row in (.80, .90, 1.00):
    e = (row - ch * DD / cd) / (1 - DD / cd)
    a_, b_ = F("f", e), F("m", e)
    c.publish(**{f"sight_out_{int(100 * row)}": (a_ + b_) / 2, f"sight_outf_{int(100 * row)}": a_, f"sight_outm_{int(100 * row)}": b_, f"sight_e_{int(100 * row)}": e})
    r.line(f"  row {row:.2f} m: eye {e:.4f} m, {e - seat:.4f} above the seat; do not see it: women {a_:.4f}, men {b_:.4f}, all {(a_ + b_) / 2:.4f}")
for g in "fm":
    for lab, zz in (("5", -z05), ("50", 0), ("95", z05)):
        e = seat + (B[f"seated_eye_{g}_mean_mm"] + zz * B[f"seated_eye_{g}_sd_mm"]) / 1000
        r.line(f"  {g} P{lab}: eye {e:.3f} m, lowest visible {m.min_visible_height(e, ch, cd, DD):.3f} m")
r.line("  one ratio for everybody instead: " + ", ".join(
    f"{q:.2f}: {100 * m.mix_cdf((1.157143 - seat) / q, mf, sf, mm_, sm, .5):.0f} %" for q in (.43, .45, .47, .49)))
for n in (1.0, 1.5, 1.8):
    r.line(f"  window with refraction, n={n}: {m.window_fov_refracted_deg(.6, .25, .30, n):.1f} deg")
r.kv("  8.7 mm at 37 deg", 8.727 / math.cos(math.radians(37)), ".2f", "mm")

r.line("== d-link")
L = c.R("link_table")
w = m.link_weights(L["freq"], L["importance"])
costs = m.all_costs(w, L["slot_x_m"], L["slot_y_m"])
v = sorted(q[0] for q in costs)
asb = m.layout_cost(w, L["slot_x_m"], L["slot_y_m"], L["as_built"])
r.kv("  median of 720 (mean of the middle two)", (v[359] + v[360]) / 2, ".2f")
r.kv("  arrangements cheaper than the first one", sum(q < asb - 1e-9 for q in v) / 720, ".4f")
pr = sorted(((w[i][j], i, j) for i in range(6) for j in range(i + 1, 6)), reverse=True)
r.line("  weights: " + ", ".join(f"{L['elements'][i]}-{L['elements'][j]} {q}" for q, i, j in pr))
w5 = [[0] * 6 for _ in range(6)]
for q, i, j in pr[:5]:
    w5[i][j] = w5[j][i] = q
b5 = min(m.all_costs(w5, L["slot_x_m"], L["slot_y_m"]))
r.line(f"  best with five links only {b5[1]}: full cost {m.layout_cost(w, L['slot_x_m'], L['slot_y_m'], b5[1]):.2f}")
r.line("== d-robust: rs = 0.99 means a typical rank shift of")
r.kv("  root mean square, of 720", math.sqrt((1 - .99) * (720 ** 2 - 1) / 6), ".1f")
r.line("== f-way")
p3, p4, p2 = (m.decision_error(k, .02) for k in (3, 4, 2))
tot = 3 * p3 + 2 * p2 + p4
r.line(f"  sum {tot:.4f}; signs at the four-way and one three-way cut {.7 * (p4 + p3):.4f} = {.7 * (p4 + p3) / tot:.3f}")

r.line("== g-route, g-lift, g-sway, g-access")
P = c.R("maintenance")
Lm = 2 * math.sqrt(2) * P["corridor_a_m"]
tp = c.V("plug_mass_t") / (P["plug_w_m"] * P["plug_h_m"]) / c.density("concrete_ordinary") if False else None
yk = Lm - P["yoke_l_m"] - 2 * P["yoke_w_m"]
pl = Lm - 2.0286 - 2 * P["plug_w_m"]
r.line(f"  spare length: yoke {yk:.3f} - 6c (c=0.05 -> {yk - .3:.3f}, c=0.10 -> {yk - .6:.3f}); plug {pl:.3f} - 6c, zero at c = {pl / 6:.3f}")
r.kv("  corridor for the yoke on its side, 2.60 and 1.60 wide -> 0.80 half?", (2.60 + 1.60) / (2 * math.sqrt(2)), ".4f", "m")
Wp = c.V("plug_mass_t") * 9.81
r.line(f"  plug weight {Wp:.3f} kN, half {Wp / 2:.2f}; leg at 60 {m.sling_tension(Wp, 60):.2f}, at 45 {m.sling_tension(Wp, 45):.2f}, at 30 {m.sling_tension(Wp, 30):.2f}; times 1.15 {1.15 * m.sling_tension(Wp, 60):.2f}")
hz = lambda q: Wp / 2 / math.tan(math.radians(q))
r.line(f"  horizontal part: {hz(60):.2f} at 60, {hz(45):.2f} at 45: +{100 * (hz(45) / hz(60) - 1):.0f} %; tension +{100 * (m.sling_tension(Wp, 45) / m.sling_tension(Wp, 60) - 1):.0f} %")
CR = c.R("crane")
T6 = m.pendulum_period(6.0)
for q in (6.6, 5.4):
    r.line(f"  rope {q} m, speeding up for the period of 6 m: residual {2 * CR['accel_m_s2'] / 9.81 * abs(math.sin(math.pi * T6 / m.pendulum_period(q))) * q * 100:.2f} cm")
AC = c.R("access")
r.kv("  ramp 1:12 with mu 0.04", m.ramp_force(100, .04, 12)[0], ".1f", "N")
for wd in (.80, .85, .90):
    f = lambda q, sd=.04: m.Phi((q - .10 - .66) / sd)
    r.line(f"  door {wd:.2f}: passes {f(wd):.5f}; one cm wider +{f(wd + .01) - f(wd):.5f}; sd 0.06: {f(wd, .06):.4f}")

r.line("== h-decon, h-decay, h-select")
film = D["film_um"]
for nm, s, rs, rp in zip(D["finishes"], D["s_um"], D["r_surface"], D["r_pore"]):
    r.line(f"  {nm:15s} s {s:6.1f} r {rs:.2f} rp {rp:.2f}")
pt = .9 * m.pen_fraction(1.0, film) + .1 * m.pen_fraction(300.0, film)
pw = m.pen_fraction(.9 * 1.0 + .1 * 300.0, film)
r.line(f"  tile: mean of the shares {pt:.4f}, share of the mean depth {pw:.4f}")
for rp in (.08, .20):
    r.line(f"  tile phi 0.10, r_p {rp}: DF after 8 {1 / m.decon_residual(.10, .75, rp, 8):.1f}; after 3 {1 / m.decon_residual(pt, .75, rp, 3):.2f}")
ph = m.pen_fraction(.5, film)
r.line("  steel left after n = 1, 2, 3: " + " ".join(f"{m.decon_residual(ph, .9, .2, n):.4f}" for n in (1, 2, 3)))
hl = lambda n: data.half_life(n, "h")
r.line(f"  F-18: 6 h -> {2 ** (6 / hl('F-18')):.2f}; one wipe after the knee {1 / .8:.2f}; rounds replaced {math.log(2 ** (6 / hl('F-18'))) / math.log(1.25):.1f}")
r.line(f"  F-18 left after 12 h 1/{2 ** (12 / hl('F-18')):.0f}, 24 h 1/{2 ** (24 / hl('F-18')):.0f}; allowed after 12 h {1e-4 * 2 ** (12 / hl('F-18')):.4f}")
R0 = c.hv(29, "impurity.Ga66_per_Ga68")
g8, g6 = hl("Ga-68"), hl("Ga-66")
for t in (1e-2, 1e-3, 1e-4):
    x = m.mixture_wait_h(t, (g8, g6), (1.0, R0))
    c.publish(**{f"mix_{int(round(-math.log10(t)))}": x})
    r.line(f"  Ga-68 with {100 * R0:.2f} % Ga-66, total to {t:g}: Ga-68 alone {g8 * math.log2(1 / t):.1f} h, longest half-life alone {g6 * math.log2(1 / t):.0f} h, sum {x:.2f} h")
r12 = lambda T: R0 * 2 ** (9 / g8 - 9 / T)
r.line(f"  ratio at hour 12: {r12(g6):.3f}; Ga-66 half-life 2 % longer: {r12(1.02 * g6) / r12(g6) - 1:+.4f}")
r.kv("  Zr-88 half-life", data.half_life("Zr-88", "d"), ".1f", "d")
SL = c.R("selection")
tile = SL["scores"][4][:]
s0 = sum(a * b for a, b in zip(tile, SL["weights"]))
r.line(f"  tile score {s0:.2f}; with decon score 4: {s0 + .25 * (4 - tile[0]):.2f}; DF3 with mean of shares {1 / m.decon_residual(pt, .75, .08, 3):.1f}")

r.line("== i-envelope")
ti, te, td = E["t_in_C"], E["t_out_C"], E["t_dew_C"]
es = lambda t: 610.94 * math.exp(17.625 * t / (t + 243.04))
r.kv("  relative humidity with dew point 14 at 22 C", es(td) / es(ti), ".3f")
Rw = 1 / m.u_value(E["layers_mm"], E["lambda_W_mK"], E["r_si"], E["r_se"])[0]
for nm, R1 in (("wall", Rw), ("bridge U 1.2", 1 / 1.2), ("bridge U 2.5", 1 / 2.5)):
    out_ = []
    for ri in (.13, .25, .30):
        Rn = R1 - .13 + ri
        out_.append(f"Ri {ri:.2f}: R {Rn:.3f} Tsi {ti - ri / Rn * (ti - te):.2f}")
        c.publish(**{f"env_{nm.replace(' ', '_').replace('.', '')}_{int(100 * ri)}": ti - ri / Rn * (ti - te)})
    r.line(f"  {nm}: " + "; ".join(out_))
lo, hi = .13, 1.0
for _ in range(60):
    q = (lo + hi) / 2
    lo, hi = (q, hi) if ti - q / (1 / 1.2 - .13 + q) * (ti - te) > td else (lo, q)
r.kv("  Ri at which the bridge just gets wet", lo, ".4f")
lay = E["layers_mm"][:]
lay[2] = 160.0
U2, R2 = m.u_value(lay, E["lambda_W_mK"], E["r_si"], E["r_se"])
r.line(f"  insulation 160 mm: U {U2:.4f} ({100 * (1 - U2 * Rw):.0f} % less), surface +{m.t_surface(U2, .13, ti, te) - m.t_surface(1 / Rw, .13, ti, te):.2f} K")
Ue = .995 / Rw + .005 * 1.2
r.line(f"  leakage: 0.335 Wh/(m3 K) x 1200 = {.335 * 1200:.0f} W/K; walls {4000 * Ue:.0f} W/K; ratio {.335 * 1200 / 4000 / Ue:.3f}; 1 per hour {.335 * 12000 / 4000 / Ue:.2f}")
r.kv("  mean U with a bridge of 2.5", (.995 / Rw + .005 * 2.5) * Rw - 1, ".4f")

r.line("== i-life")
DU = c.R("durability")
sc, sk = math.sqrt(math.log(1 + DU["cover_cov"] ** 2)), math.log(DU["k_gsd"])
r.line(f"  share of the variance from K {sk ** 2 / (sk ** 2 + sc ** 2):.3f}")
mk, sdk = 2.8, 1.0
s2 = math.sqrt(math.log(1 + (sdk / mk) ** 2))
medk = mk / math.exp(s2 ** 2 / 2)
mu2, sg2 = 2 * math.log(40 / medk), 2 * math.sqrt(s2 ** 2 + sc ** 2)
q50 = m.Phi((math.log(50) - mu2) / sg2)
r.line(f"  with K of the source: median K {medk:.3f}, sigma {s2:.3f}; median {math.exp(mu2):.0f} a; by 50 a {q50:.4f}; first of 1000 {math.exp(mu2 + sg2 * m.ND.inv_cdf(1 - .5 ** .001)):.1f} a")

r.line("== c-process, c-sample")


def plan(det, esc, skip=None):
    s, cost = 1.0, 0.0
    for i, p in enumerate(det):
        if i == skip:
            continue
        cost += s * p * H["cost_growth"] ** i
        s *= 1 - p
    return cost + s * esc, s


det, esc = H["detect"], H["escape_cost"]
full, sv = plan(det, esc)
r.kv("  escape cost at which escapes are half of the total", (full - sv * esc) / sv, ".0f")
for lab, d, e in (("base", det, esc), ("p = 0.5 everywhere", [.5] * 5, esc), ("p reversed", det[::-1], esc), ("escape 100", det, 100.0)):
    r.line(f"  {lab:20s} full {plan(d, e)[0]:6.1f}; without stage 1..5: " + " ".join(f"{plan(d, e, k)[0]:.1f}" for k in range(5)))
n_, var = m.chapman(12, 9, 5)
r.line(f"  Chapman {n_:.2f}, variance {var:.2f}, sd {math.sqrt(var):.2f}")
r.save(c.out("l_more"))
