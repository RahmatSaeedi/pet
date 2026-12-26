"""Lesson sec-ch35-f-workflow: where a technologist's dose comes from.
Output: expected/l_f_workflow.txt; plot data diagrams/data/ch35-tasks.csv"""
import common as c
from common import Report, m, data
from homayoun.report import write_csv
import near_body as nb
import workflow as wf


def main():
    w = data.reg("ch35.workflow")
    rows = wf.per_task()
    tot = sum(x[3] for x in rows)
    r = Report()
    r.kv("Gamma (uGy m2/(MBq h))", c.gamma_f18(), ".4f")
    r.kv("injected activity (MBq)", 250.0, ".0f")
    r.line()
    # [start: solve]
    tab = []
    for (tid, a, rate, d), t in zip(rows, w["tasks"]):
        tab.append([tid, t["seconds"], t["distance_m"], a, rate, d, d / tot])
    # [end: solve]
    r.table(["task", "s", "m", "MBq", "uGy/h", "uGy", "share"], tab,
            ["", ".0f", ".2f", ".0f", ".1f", ".2f", ".3f"])
    r.kv("per patient total (uGy)", tot, ".2f")
    r.kv("patients per year per technologist",
         w["patients_per_technologist_per_day"] * w["work_days"], ".0f")
    r.kv("annual air kerma (mGy)", wf.annual_mgy(tot), ".2f")
    r.kv("effective dose per kerma, from the front", c.effective_per_kerma(), ".3f")
    r.kv("annual effective dose, from the front (mSv)", wf.annual_msv(tot), ".2f")
    r.kv("the same, turning body (mSv)", wf.annual_mgy(tot) * c.effective_per_kerma("ROT"), ".2f")
    syr = sum(x[5] for x, t in zip(tab, w["tasks"]) if t["source"] == "syringe")
    r.kv("syringe tasks (uGy), share", f"{syr:.3f}  {syr / tot:.3f}", "")
    r.kv("patient tasks (uGy), share", f"{tot - syr:.3f}  {1 - syr / tot:.3f}", "")
    r.kv("body factor at 0.5 m and 1 m", f"{nb.factor(0.5):.4f}  {nb.factor(1.0):.4f}", "")
    r.kv("annual Hp(10) on the chest (mSv)", wf.annual_mgy(tot) * c.hp10_per_kerma(), ".2f")
    r.kv("Hp(10) per kerma at 511 keV", c.hp10_per_kerma(), ".4f")
    r.kv("Hp(10) over effective dose, front", c.hp10_per_kerma() / c.effective_per_kerma(), ".3f")
    r.line()
    top = sorted(tab, key=lambda x: -x[5])
    r.line("ranking by dose: " + ", ".join(t[0] for t in top))
    write_csv("diagrams/data/ch35-tasks.csv", ["task_index", "uGy", "share"],
              [[i + 1, t[5], t[6]] for i, t in enumerate(tab)])
    r.save("companion/ch35/expected/l_f_workflow.txt")


if __name__ == "__main__":
    main()
