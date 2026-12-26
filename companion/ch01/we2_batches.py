"""WE 1-2 (A): daily FDG schedule -> number of batches and activity per batch.

The on-site PET centre injects the day's FDG patients every
fdg.injection_interval_min from pet.first_injection. One batch must be released
in time for the first injection; with two batches the second covers the
second half of the day. Activity per batch is needed at EOS (eq-ch01-batch-sum)
and at EOB (eq-ch01-chain-back for the stages before EOS).
"""
from __future__ import annotations

import math

import inputs
from inputs import data, model, T_HALF_F18 as TH
from homayoun.decay import chain_factor
from homayoun.report import Report, write_csv


def patients_per_day() -> tuple[int, float]:
    """FDG patients per day in a full day of the campus centre, and the
    interval between injections: capacity x FDG share of the need; with two
    scanners side by side an injection every slot / scanners minutes."""
    P = data.reg("campus.catchment_population")
    fdg = sum(v for _, v in model.epi_scans(P, inputs.fdg_indications()))
    allx = sum(v for _, v in model.epi_scans(P, inputs.indications()))
    cap = model.capacity_per_day(data.reg("pet.scanners"), data.reg("pet.day_hours"),
                                 data.reg("pet.availability"), data.reg("pet.slot_min"))
    return round(cap * fdg / allx), data.reg("pet.slot_min") / data.reg("pet.scanners")


# [start: solve]
def solve():
    n, dt = patients_per_day()
    t0 = inputs.hhmm(data.reg("pet.first_injection"))
    times = model.schedule(t0, n, dt)
    a_inj = data.reg("fdg.admin_activity_MBq") / 1000.0          # GBq
    eta_post = data.reg("fdg.qc_eff") * data.reg("fdg.syringe_eff")
    lead = data.reg("fdg.qc_min") + data.reg("fdg.onsite_transfer_min")
    pre = inputs.stages_eob_to_release()[:2]       # transfer + synthesis
    f_pre = chain_factor(pre, TH)                  # EOB -> EOS
    t_pre = sum(s.duration for s in pre)

    def plan(groups):
        out = []
        for g in groups:
            t_eos = times[g[0]] - lead             # released just in time
            a_eos = model.batch_need([times[j] for j in g], a_inj, t_eos, TH,
                                     eta_post)
            out.append((g, t_eos - t_pre, t_eos, a_eos, a_eos / f_pre))
        return out

    one = plan([list(range(n))])
    half = math.ceil(n / 2)
    two = plan([list(range(half)), list(range(half, n))])
    return n, times, a_inj, eta_post, one, two
# [end: solve]


def third_scanner_day():
    """The same day with three scanners: patients, interval, and the EOB
    activity of one, two and three batches of (nearly) equal size."""
    s3 = data.reg("pet.scanners_expansion")
    P = data.reg("campus.catchment_population")
    share = (sum(v for _, v in model.epi_scans(P, inputs.fdg_indications()))
             / sum(v for _, v in model.epi_scans(P, inputs.indications())))
    cap = model.capacity_per_day(s3, data.reg("pet.day_hours"),
                                 data.reg("pet.availability"), data.reg("pet.slot_min"))
    n, dt = round(cap * share), data.reg("pet.slot_min") / s3
    times = model.schedule(inputs.hhmm(data.reg("pet.first_injection")), n, dt)
    lead = data.reg("fdg.qc_min") + data.reg("fdg.onsite_transfer_min")
    pre = inputs.stages_eob_to_release()[:2]
    f_pre, t_pre = chain_factor(pre, TH), sum(s.duration for s in pre)
    a_inj = data.reg("fdg.admin_activity_MBq") / 1000.0
    eta_post = data.reg("fdg.qc_eff") * data.reg("fdg.syringe_eff")
    q = math.exp(math.log(2) / TH * dt)
    plans = {}
    for k in (1, 2, 3):
        size, start, out = math.ceil(n / k), 0, []
        while start < n:
            g = times[start:start + size]
            a = model.batch_need(g, a_inj, g[0] - lead, TH, eta_post) / f_pre
            out.append((start + 1, start + len(g), g[0] - lead - t_pre,
                        (q ** len(g) - 1) / (q - 1), a))
            start += size
        plans[k] = out
    return cap * share, n, dt, q, times, plans


def main():
    n, times, a_inj, eta_post, one, two = solve()
    r = Report()
    r.line(f"FDG patients per day: {n}; injections every "
           f"{times[1] - times[0]:.0f} min, {inputs.clock(times[0])} to "
           f"{inputs.clock(times[-1])}")
    r.kv("administered activity", a_inj * 1000, ".0f", "MBq")
    r.kv("post-EOS efficiency (QC x syringe)", eta_post, ".3f")
    r.line()
    for name, plan in (("one batch", one), ("two batches", two)):
        r.line(name)
        tab = []
        for g, t_eob, t_eos, a_eos, a_eob in plan:
            tab.append([f"patients {g[0] + 1}-{g[-1] + 1}", inputs.clock(t_eob),
                        inputs.clock(t_eos), a_eos, a_eob])
        r.table(["batch", "EOB", "EOS", "A_EOS GBq", "A_EOB GBq"], tab,
                ["s", "s", "s", ".1f", ".1f"])
        r.kv("  total activity at EOB", sum(p[4] for p in plan), ".1f", "GBq")
        r.line()
    lam = math.log(2) / TH
    ratio = math.exp(lam * (times[-1] - times[0]))
    r.kv("last / first patient (one batch)", ratio, ".2f")
    r.kv("sum of injected activity", n * a_inj, ".2f", "GBq")
    tot1 = sum(p[4] for p in one)
    tot2 = sum(p[4] for p in two)
    r.kv("EOB total, one / two batches", tot1 / tot2, ".2f")
    cap = data.reg("cyclotron.f18_max_eob_GBq")
    r.kv(f"largest single EOB (run cap {cap:.0f} GBq)",
         max(p[4] for p in one + two), ".1f", "GBq")
    r.line()
    x, n3, dt3, q3, t3, plans = third_scanner_day()
    r.line(f"The day with three scanners: {x:.1f}, so {n3} FDG patients, every "
           f"{dt3:g} min,")
    r.line(f"{inputs.clock(t3[0])} to {inputs.clock(t3[-1])}; q = {q3:.4f}")
    tab = [[f"{k}", f"{a}-{b}", inputs.clock(e), s, g]
           for k, p in plans.items() for a, b, e, s, g in p]
    r.table(["batches", "patients", "EOB", "sum of q^j", "A_EOB GBq"], tab,
            ["s", "s", "s", ".2f", ".2f"])
    tot = {k: sum(v[-1] for v in p) for k, p in plans.items()}
    r.kv("totals for 1 / 2 / 3 batches", " / ".join(f"{v:.1f}" for v in tot.values()), "s", "GBq")
    r.kv("two batches, per patient", tot[2] / n3, ".2f", "GBq")
    r.kv("two batches, over the two-scanner day", tot[2] / tot2, ".2f")
    r.save("companion/ch01/expected/we2_batches.txt")

    # plot data: each patient's share of the EOS activity (GBq)
    rows = []
    for j, t in enumerate(times):
        c1 = a_inj / eta_post * math.exp(lam * (t - one[0][2]))
        g2 = two[0] if j in two[0][0] else two[1]
        c2 = a_inj / eta_post * math.exp(lam * (t - g2[2]))
        rows.append([j + 1, c1, c2])
    write_csv("diagrams/data/ch01-batch-day.csv", ["patient", "one", "two"], rows)


if __name__ == "__main__":
    main()
