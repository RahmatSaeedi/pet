r"""Lesson e-rcm: the RCM decision logic applied to the pump FMEA and the P-F interval (A-1304).  The
hidden-function rate and test downtime are READ BY NAME from psa.components.sensor_per_h and
psa.testing.test_downtime_h (Chapter 38), and the failure-finding interval itself is READ from Chapter 38's
published key standby.test_interval_opt_h; nothing of that model is rebuilt here.  The last block compares
Chapter 67's exact review interval (assure.best_interval_exact) with the closed form on its own inputs.
Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, ROOT

MAIN = __name__ == "__main__"
c.WRITE = MAIN
F, R = c.FM, c.RC
modes, S, hidden = F["modes"], F["S"], F["hidden"]
pf = R["pf_d"]
smin = c.FS["action_priority_severity_min"]
lead = 7.0                                   # days needed to act once a symptom is seen
YR = c.SC["year_d"]
rate_a = c.COMP["pump_ftr_per_h"] * 8760.0   # pump failures per pump-year (Chapter 38 rate)
cf = c.POL["cost_ratio"]                     # a failure costs cf planned replacements
ic = R["inspect_cost"]                       # one inspection, in planned-replacement units
r = Report()
r.line("RCM decision logic on the eight pump modes (A-1303, A-1304)")
# [start: logic]
def task(hid, sev, pf_days):
    """which of the four RCM branches a failure mode falls in."""
    if hid:
        return "failure-finding"
    if pf_days > 0:
        return "on-condition"
    return "redesign-or-restore" if sev >= smin else "run-to-failure"


def round_worth(tau):
    """ONE round sees EVERY on-condition mode, so the relative inspection
    cost (A-1304) is weighed against the SUM of the modes' shares, never
    against one mode.  Returns the covered share, the failures avoided per
    year, and the two relative costs."""
    covered = sum(F["share"][i] * m.pf_detect(max(pf[i] - lead, 0.0), tau)
                  for i in range(len(modes)) if pf[i] > 0)
    avoided = rate_a * covered
    return covered, avoided, avoided * (cf - 1.0), ic * YR / tau
# [end: logic]
rows = []
tasks = []
for i, nm in enumerate(modes):
    t = task(hidden[i], S[i], pf[i])
    assert t == m.rcm_task(hidden[i], 1 if S[i] >= smin else 0, pf[i], True)
    tasks.append(t)
    rows.append([nm, S[i], hidden[i], pf[i], t])
r.table(["mode", "S", "hidden", "P-F d", "task"], rows, ["", ".0f", ".0f", ".0f", ""])
for kind in ("on-condition", "failure-finding", "redesign-or-restore", "run-to-failure"):
    r.kv("modes -> " + kind, sum(1 for t in tasks if t == kind))
r.line()
r.line("Detection before failure, inspection every tau days, action lead time %.0f d" % lead)
taus = [7.0, 14.0, 30.0, 60.0, 90.0]
hdr = ["mode", "P-F d"] + ["tau=%.0f" % t for t in taus]
rows = []
for i, nm in enumerate(modes):
    if pf[i] > 0:
        rows.append([nm, pf[i]] + [m.pf_detect(max(pf[i] - lead, 0.0), t) for t in taus])
r.table(hdr, rows, ["", ".0f"] + [".3f"] * len(taus))
r.line()
r.line("Interval that makes an inspection certain: tau <= P-F - lead")
for i, nm in enumerate(modes):
    if pf[i] > 0:
        r.kv(nm, max(pf[i] - lead, 0.0), ".0f", "d")
r.line()
r.line("Is a round of inspections worth its relative cost?  (A-1300, A-1304)")
r.line("Relative units only: one planned replacement = 1.  Money is Chapter 69's.")
r.kv("pump failures per pump-year (Ch 38 rate x 8760)", rate_a, ".4f", "per a")
r.kv("one avoided failure is worth (cf - 1)", cf - 1.0, ".0f", "replacements")
rows = []
for tau in (7.0, 14.0, 23.0, 30.0, 38.0, 53.0, 60.0, 90.0, 180.0):
    cov, av, ben, cost = round_worth(tau)
    rows.append([tau, cov, av, ben, cost, ben / cost, ben - cost])
r.table(["tau d", "covered share", "avoided /a", "benefit", "cost", "benefit/cost", "net"],
        rows, [".0f", ".4f", ".4f", ".4f", ".4f", ".2f", ".4f"])
best = max((round_worth(k * 0.1)[2] - round_worth(k * 0.1)[3], k * 0.1) for k in range(10, 4001))
r.kv("interval with the largest NET benefit", best[1], ".1f", "d")
r.kv("net benefit there", best[0], ".4f", "replacements per a")
r.line()
lam, tt = c.COMP["sensor_per_h"], c.TEST["test_downtime_h"]
key = json.load(open(os.path.join(ROOT, "companion", "ch38", "expected", "handover.json"), encoding="utf-8"))["standby.test_interval_opt_h"]
T_star = key["value"]
# the interval is READ, not rebuilt; this assert only forbids a silent drift of the inputs behind the key
assert abs(math.sqrt(2 * tt / lam) - T_star) < 1e-6, "Chapter 38's key no longer matches its own inputs"
r.line("Failure-finding of the hidden flow sensor: Chapter 38's interval, read by name")
r.kv("hidden rate psa.components.sensor_per_h (Ch 38)", lam, ".1e", "per h")
r.kv("test downtime psa.testing.test_downtime_h (Ch 38)", tt, ".1f", "h")
r.kv("Chapter 38 key standby.test_interval_opt_h", T_star, ".2f", "h")
r.kv("the same interval in days", T_star / 24, ".1f", "d")
r.kv("mean unavailability at that interval", m.ff_unavail(lam, T_star, tt), ".3e")
r.kv("same at a monthly test (720 h)", m.ff_unavail(lam, 720.0, tt), ".3e")
r.kv("same at an annual test (8760 h)", m.ff_unavail(lam, 8760.0, tt), ".3e")
r.line()
r.line("Chapter 67's review interval: the same trade-off solved exactly (its A-1323)")
A67 = data.reg("govern67.assurance")
lam67, c67, L67 = A67["lam_per_year"], A67["review_cost"], A67["loss_scale"]
T67 = json.load(open(os.path.join(ROOT, "companion", "ch67", "expected", "handover.json"), encoding="utf-8"))["assure.best_interval_exact"]["value"]
T_closed = math.sqrt(2 * c67 / (L67 * lam67))
r.kv("Chapter 67 key assure.best_interval_exact", T67, ".5f", "a")
r.kv("closed form sqrt(2 c / (L lambda)) on its inputs", T_closed, ".5f", "a")
r.kv("closed form low, base the exact value", (T67 - T_closed) / T67, ".3f")
r.kv("same gap, base the closed form", (T67 - T_closed) / T_closed, ".3f")
if MAIN:
    r.save(c.out("l_rcm"))
c.publish(rcm_ch38_key=T_star, rcm_u_star=m.ff_unavail(lam, T_star, tt),
          rcm_u_720=m.ff_unavail(lam, 720.0, tt), rcm_u_8760=m.ff_unavail(lam, 8760.0, tt),
          rcm_n_oncond=sum(1 for t in tasks if t == "on-condition"),
          rcm_ch67_exact=T67, rcm_ch67_closed=T_closed,
          rcm_rate_a=rate_a, rcm_tau_net=best[1], rcm_net=best[0],
          rcm_net_7=round_worth(7.0)[2] - round_worth(7.0)[3],
          rcm_cov_38=round_worth(38.0)[0], rcm_ben_38=round_worth(38.0)[2], rcm_cost_38=round_worth(38.0)[3])
