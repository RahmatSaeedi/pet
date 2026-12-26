"""WE 39-5 (A): the RC1 vented release, nuclide by nuclide, to the pathway
doses at 300 m and 1000 m, class D."""
import chain as ch
import common as c
from common import Report

net = ch.network()
Q = ch.released_activity("RC1", "vented")
r = Report()
r.kv("total released activity", Q.sum(), ".4e", "Bq")
for g in c.GROUPS:
    idx = [i for i, n in enumerate(net.names) if c.group_of(n) == g]
    r.kv(f"  {g}", Q[idx].sum(), ".3e", "Bq")
rows = []
for x in (300.0, 1000.0):
    d = ch.dose_per_nuclide(Q, "D", x, "vented")
    gd, dep = ch.ground_dose(Q, "D", x, "vented")
    dth, intake = ch.milk_thyroid(dep[net.index("I-131")])
    rows.append([x, d["chi_q"], d["cg_fin"].sum(), d["cg_inf"].sum(), d["thy"].sum(), gd.sum(), dth])
r.line()
r.table(["x m", "chi/Q", "cloud plume", "cloud semi", "thyroid inh", "ground", "milk"],
        rows, ["g", ".3e", ".2e", ".2e", ".2e", ".2e", ".2e"])
r.line("all doses in Gy; thyroid in Gy to the thyroid; chi/Q in s/m3")
r.line()
d3 = ch.dose_per_nuclide(Q, "D", 300.0, "vented")
r.line("300 m: nuclides with the largest shares (RC1 vented)")
tth, tcg = d3["thy"].sum(), d3["cg_fin"].sum()
rows = []
for nm in ("I-131", "I-133", "I-135", "Kr-88", "Xe-135", "Kr-87"):
    i = net.index(nm)
    rows.append([nm, Q[i], d3["T"][i], d3["thy"][i], d3["thy"][i] / tth, d3["cg_fin"][i] / tcg])
r.table(["nuclide", "Q Bq", "int. C Bq s/m3", "thyroid Gy", "thy share", "cloud share"],
        rows, ["s", ".3e", ".3e", ".3e", ".3f", ".3f"])
c.save(r, "we5_chain")
