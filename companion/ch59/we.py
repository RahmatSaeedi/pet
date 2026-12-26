r"""Worked examples 59-1 ... 59-6.  Each section writes the hand route out, prints it beside the model function and saves
expected/weN.txt; expected/v_we.json holds the values the text and the tests read.  All inputs are invented unless named."""
import math

import common as c
import model as m

YR = c.YR_S
W = {}

# ---- the second store of the lesson on air: an invented gas, half-life 10 h, one air change in 5 h, run of 8 h
r = c.Report()
l0, v0, T0 = math.log(2) / 10.0, 0.2, 8.0
W["0"] = dict(k=l0 + v0, x=(l0 + v0) * T0, ratio=m.doubling((l0 + v0) * T0), share=v0 / (l0 + v0))
for k, x in W["0"].items():
    r.kv(k, x, ".4g")
r.save(c.out("we0"))

# ---- WE 59-1: Ar-41 in the room and a delay duct (6 changes per hour, 60 m3)
r = c.Report()
lam = c.lam_half("Ar-41")
P, V, ach, Vd = c.ho(32, "ar41.production_rate.vault_air"), c.V_AIR, 6.0, 60.0
lv = ach / 3600.0
A = P * lam / (lam + lv)
q = V * ach
td = Vd / q * 3600.0
W["1"] = dict(P=P, k=lam + lv, A=A, conc=A / V, share=lv / (lam + lv), q=q, td=td, plug=math.exp(-lam * td), mixed=1 / (1 + lam * td),
              N13=math.exp(-c.lam_half("N-13") * td), out=A / V * q / 3600.0, model=m.air_steady_activity(P, lam, lv))
for k, x in W["1"].items():
    r.kv(k, x, ".5g")
r.save(c.out("we1"))

# ---- WE 59-2: N-16 leaving the field and reaching the first shielded part (water 1 m from one target, 3 L, 30 L/min, 25 s)
r = c.Report()
d = c.NUC["o16_np"]
sig = c.values("water")["sigma"]
n16 = c.values("water")["n16"]
S1 = c.values("water")["S1"]                             # all neutrons of one target, upper simulation
lamN = c.lam_half("N-16")
phi = S1 / (4 * math.pi * 100.0 ** 2)
rv = n16 * sig * 1e-24 * phi
Q = 30e3 / 60.0
tau = 3000.0 / Q
Af = rv * (1 - math.exp(-lamN * tau)) * Q
hold = 25.0
W["2"] = dict(phi=phi, n16=n16, sig=sig, rv=rv, tau=tau, grown=1 - math.exp(-lamN * tau), Af=Af, surv=math.exp(-lamN * hold), after=Af * math.exp(-lamN * hold),
              model=m.plug_flow_activity_flow(rv, lamN, tau, Q), half=hold / (math.log(2) / lamN))
for k, x in W["2"].items():
    r.kv(k, x, ".5g")
r.save(c.out("we2"))

# ---- WE 59-3: a plug of 60 GBq in 1.5 cm3 in a 1 mm tube, observer at 1 m, bare and under 20 cm of concrete
r = c.Report()
gF = c.ho(32, "gammaK.F-18")
A3 = 60e3
ell = 1.5 / (math.pi / 4 * 0.1 ** 2) / 100.0
aL = A3 / ell
K = gF * aL * 2 * math.atan(ell / 2.0) / 1.0
Kp = gF * A3
pr, mu = c.concrete_gp()
T = {x: m.line_dose_shielded(gF, aL, ell, 1.0, mu, x, c.bfun, slant=True) / m.line_dose_rate(gF, aL, ell, 1.0) for x in (10.0, 20.0)}
W["3"] = dict(ell=ell, aL=aL, atan=math.atan(ell / 2.0), K=K, Kp=Kp, ratio=Kp / K, X20=mu * 20, narrow=math.exp(-mu * 20), B20=float(c.bfun(mu * 20)),
              hand=K * math.exp(-mu * 20) * float(c.bfun(mu * 20)), T10=T[10.0], T20=T[20.0], K20=K * T[20.0], secs=ell / 1.0, dose=K / 3600.0 * ell)
for k, x in W["3"].items():
    r.kv(k, x, ".5g")
r.save(c.out("we3"))

# ---- WE 59-4: a concrete with 20 ppm Co and 0.5 ppm Eu after 30 years at the same flux and hours
r = c.Report()
phi = c.ho(32, "vault.thermal_flux.room_balance")
duty = c.ACT["hours_per_year"] * 3600.0 / YR
sCo = c.NUC["neutron_xs"]["nuclides"]["Co-59"]["sigma_g"]["value"]
lCo, lEu = c.lam_half("Co-60"), m.decay_const(c.EU["half_life_a"] * YR)
nCo = m.atoms_per_g(20e-6, c.AW["Co"])
nEu = m.atoms_per_g(0.5e-6, c.EU["atomic_weight"], c.EU["abundance_Eu151"])
RCo, REu = nCo * sCo * 1e-24 * phi * duty, nEu * c.EU["sigma_b"] * 1e-24 * phi * duty
fCo, fEu = -math.expm1(-lCo * 30 * YR), -math.expm1(-lEu * 30 * YR)
aCo, aEu = RCo * fCo, REu * fEu
L, ref = c.ACT["lambda_act_cm"], c.DEC["reference_Bq_g"]
W["4"] = dict(nCo=nCo, nEu=nEu, RCo=RCo, REu=REu, fCo=fCo, fEu=fEu, aCo=aCo, aEu=aEu, xCo=m.removal_depth_cm(aCo, ref, L), xEu=m.removal_depth_cm(aEu, ref, L), tot=aCo + aEu, xsum=m.removal_depth_cm(aCo + aEu, ref, L),
              equal=math.log(aCo / aEu) / (lCo - lEu) / YR, Co10=aCo * math.exp(-lCo * 10 * YR), Eu10=aEu * math.exp(-lEu * 10 * YR))
for k, x in W["4"].items():
    r.kv(k, x, ".5g")
r.save(c.out("we4"))

# ---- WE 59-5: heat of the published table: 80 kW to water at 200 L/min, 20 kW to the room air
r = c.Report()
cp, rho = c.SVC["c_p_J_kgK"], c.SVC["rho_kg_m3"]
dT = 80e3 / (200.0 / 60e3 * rho * cp)
q = 20e3 / (1.2 * 1005.0 * 10.0) * 3600.0
W["5"] = dict(dT=dT, back=m.water_flow_L_min(80.0, dT, cp, rho), air=q, ach=q / c.V_AIR, vent=c.EXH["ach_base_per_h"] * c.V_AIR, ratio=q / (c.EXH["ach_base_per_h"] * c.V_AIR),
              carried=c.EXH["ach_base_per_h"] * c.V_AIR / 3600.0 * 1.2 * 1005.0 * 10.0 / 1e3)
for k, x in W["5"].items():
    r.kv(k, x, ".5g")
r.save(c.out("we5"))

# ---- WE 59-6: vault or self-shielded, both for zone b (0.1 mSv/a), 500 h/a, the same point
r = c.Report()
h = 500.0
leak, rp = c.SELF34["leak_uSv_per_h_at_1m"], c.SELF34["r_to_point_m"]
an = leak / rp ** 2 * h * 1e-3
tv = c.wall_cm(goal=c.GOAL_B, hours=h)
lamc = c.SRC34["lambda_cm"]
t = tv / 100.0
roof, slab = c.STR["roof_cm"] / 100.0, c.STR["floor_slab_cm"] / 100.0
A_, B_, H_ = m.outer_dims(c.INTERIOR, t, roof, slab)
vol = m.concrete_volume(c.INTERIOR, t, roof, slab)
ex = lamc * math.log(an / c.GOAL_B)
W["6"] = dict(annual=an, extra=ex, vault=tv, plan=A_ * B_, vol=vol, mass=vol * c.CONC_RHO, extra2=lamc * math.log(2 * an / c.GOAL_B),
              selfmass=c.SELF["mass_t"], surf=lamc * math.log(leak * (2.0 / 3.0) ** 2 * h * 1e-3 / c.GOAL_B))
for k, x in W["6"].items():
    r.kv(k, x, ".5g")
r.save(c.out("we6"))
c.save_values("we", W)
