"""WE 35-2 (A): annual dose of a PET technologist, and four measures.
Output: expected/we2_workflow.txt"""
import common as c
from common import Report, m, data
import workflow as wf


# [start: solve]
def scenarios():
    w = data.reg("ch35.workflow")
    t_sh = w["syringe_shield_transmission"]
    spec = [("base", {}),
            ("syringe shield", {"shield_T": t_sh}),
            ("+ distance to patient doubled", {"shield_T": t_sh, "dist_scale": 2.0}),
            ("+ unit-dose (no assay)", {"shield_T": t_sh, "dist_scale": 2.0,
                                        "drop": ("assay",)})]
    return [(n, sum(x[3] for x in wf.per_task(**kw))) for n, kw in spec]
# [end: solve]


def main():
    cons = data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    lim = data.reg("icrp103.limits_planned")["occupational_effective_mSv_per_a_avg5"]
    r = Report()
    rows = []
    for n, pp in scenarios():
        rows.append([n, pp, wf.annual_msv(pp), wf.annual_msv(pp) / cons,
                     wf.annual_msv(pp) / lim])
    r.table(["scenario", "uGy/pt", "mSv/a", "/constr", "/limit"], rows,
            ["", ".2f", ".2f", ".2f", ".3f"])
    r.kv("constraint (mSv/a)", cons, ".1f")
    r.kv("reduction needed from base", rows[0][2] / cons, ".2f")
    base = rows[0][1]
    r.line()
    r.line("change from base (percent of base) per measure")
    for i in (1, 2, 3):
        r.kv(rows[i][0], rows[i][1] / base - 1, ".4f")
    r.line()
    r.line("the measures in the other order (uGy per patient)")
    t_sh = data.reg("ch35.workflow")["syringe_shield_transmission"]
    first = sum(x[3] for x in wf.per_task(dist_scale=2.0))
    r.kv("distance first", first, ".3f")
    r.kv("  year (mSv)", wf.annual_msv(first), ".2f")
    r.kv("saved by the shield, by the distance", f"{rows[0][1] - rows[1][1]:.3f}  {rows[1][1] - rows[2][1]:.3f}", "")
    r.kv("shield second, share of what is left", (first - rows[2][1]) / first, ".3f")
    r.line()
    s = wf.measured_over_model()
    r.line(f"with {s:.2f} times the model at the patient (152 patients measured)")
    for i, kw in ((2, {}), (3, {"drop": ("assay",)})):
        rr = wf.per_task(shield_T=t_sh, dist_scale=2.0, **kw)
        syr = sum(x[3] for x in rr if x[0] in ("assay", "inject"))
        v = syr + s * (sum(x[3] for x in rr) - syr)
        r.kv(f"{rows[i][0]}: year (mSv), over constraint", f"{wf.annual_msv(v):.2f}  {wf.annual_msv(v) / cons:.2f}", "")
    sh = data.reg("ch35.constraint_budget")["shares"]
    two = cons * (sh["hot_lab"] + sh["pet_uptake_scanner"])
    r.kv("share of the hot lab and the scanner section (mSv/a)", two, ".2f")
    r.kv("rows 3 and 4 over that share", f"{rows[2][2] / two:.2f}  {rows[3][2] / two:.2f}", "")
    r.line()
    r.line("sensitivity: patients per technologist per day")
    for n in (5, 7, 9):
        r.kv(f"{n} patients/day, base annual (mSv)", base * n * data.reg("campus.work_days") / 1000 * c.effective_per_kerma(), ".2f")
    r.save("companion/ch35/expected/we2_workflow.txt")


if __name__ == "__main__":
    main()
