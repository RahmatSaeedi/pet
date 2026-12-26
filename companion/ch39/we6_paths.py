"""WE 39-6 (E): which release path matters for which pathway.  Ratios
isolated/vented of each pathway dose at 300 m, class D, RC1 and RC2."""
import numpy as np

import chain as ch
import common as c
from common import Report

r = Report()
rows = []
for cat in ("RC1", "RC2"):
    out = {}
    for path in ("vented", "isolated"):
        Q = ch.released_activity(cat, path)
        d = ch.dose_per_nuclide(Q, "D", 300.0, path)
        out[path] = (d["cg_fin"].sum(), d["thy"].sum(), d["chi_q"])
    rows.append([cat, out["isolated"][2] / out["vented"][2],
                 out["isolated"][0] / out["vented"][0],
                 out["isolated"][1] / out["vented"][1]])
r.table(["category", "chi/Q ratio", "cloud ratio", "thyroid ratio"], rows,
        ["s", ".4g", ".4g", ".4g"])
r.line("ratio = isolated ground-level path / vented stack path, 300 m, D")
r.line()
r.line("Factors behind the ratios (RC1; RC2 is identical for these)")
net = ch.network()
grp = np.array([c.group_of(n) for n in net.names])
nob = grp == "noble"
iod = np.array([n.startswith("I-") for n in net.names])
qv = ch.released_activity("RC1", "vented")
qi = ch.released_activity("RC1", "isolated")
dv = ch.dose_per_nuclide(qv, "D", 300.0, "vented")
di = ch.dose_per_nuclide(qi, "D", 300.0, "isolated")
r.kv("noble gases, released activity ratio", qi[nob].sum() / qv[nob].sum(), ".4f")
r.kv("iodine isotopes, released activity ratio", qi[iod].sum() / qv[iod].sum(), ".3f")
r.kv("halogen group, released activity ratio", qi[grp == "halogen"].sum()
     / qv[grp == "halogen"].sum(), ".3f")
r.kv("I-131 alone, released activity ratio", qi[net.index("I-131")]
     / qv[net.index("I-131")], ".3f")
chir = di["chi_q"] / dv["chi_q"]
kw = di["cg_inf"].sum() / dv["cg_inf"].sum() / chir
lay = (di["cg_fin"].sum() / di["cg_inf"].sum()) / (dv["cg_fin"].sum() / dv["cg_inf"].sum())
r.kv("kerma-weighted release ratio (cloud)", kw, ".4f")
r.kv("plume-factor ratio isolated/vented", lay, ".4f")
r.kv("their product = cloud ratio / chi/Q ratio", kw * lay, ".4f")
r.kv("check: cloud ratio / chi/Q ratio", di["cg_fin"].sum() / dv["cg_fin"].sum() / chir, ".4f")
tot = dv["cg_fin"].sum()
for nm in ("Kr-88", "Kr-87", "Xe-135", "Xe-133"):
    j = net.index(nm)
    r.line("%-7s share of vented cloud kerma %.3f, activity ratio iso/vented %.3f"
           % (nm, dv["cg_fin"][j] / tot, qi[j] / qv[j]))
for x in (300.0, 1000.0, 2000.0):
    a, b = ch.chi_q_at("D", x, "isolated")[0], ch.chi_q_at("D", x, "vented")[0]
    r.line("%5.0f m: chi/Q leak %.3e, stack %.3e, ratio %.2f" % (x, a, b, a / b))
c.save(r, "we6_paths")
