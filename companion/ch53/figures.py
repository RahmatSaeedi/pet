"""Plot data of Chapter 53 (diagrams/data/ch53-*.csv): numbers only."""
import math

import numpy as np

import agree as g
import common as c
import model as m
from homayoun.report import write_csv

S = c.SP
sig = m.srss([S["ref_accuracy_2s"], S["calibration_2s"], S["drift_2s_at_ref_interval"], S["temperature_2s"],
              S["process_2s"], S["rack_2s"], S["as_left_2s"]]) / 2
D = sum(c.RESP.values())
rest = (2 * sig) ** 2 - S["drift_2s_at_ref_interval"] ** 2

# loop with one sample of delay: small, limiting and too large gain
a, b, d = (m.loop_run(x, 1, 21) for x in (0.4, 0.9, 1.1))
write_csv("diagrams/data/ch53-loop.csv", ["k", "a", "b", "c"], [[k, a[k], b[k], d[k]] for k in range(21)])

# saw-tooth: chance (per thousand) that the channel is failed, three intervals
T, lam = c.T_PROOF, c.LAM_DU
rows = []
for n in range(3):
    rows += [[(n * T) / 1000, 0.0], [((n + 1) * T) / 1000, 1000 * lam * T]]
rows.append([3 * T / 1000, 0.0])
write_csv("diagrams/data/ch53-saw.csv", ["kh", "q"], rows)

# q, its square, and the square of the mean, over one interval, scaled
write_csv("diagrams/data/ch53-qmean.csv", ["x", "q", "q2"], [[x, x, x * x] for x in np.linspace(0, 1, 41)])

# trip level against the interval between calibrations, two drift models
rows = []
for tk in np.linspace(0.2, 45.0, 113):
    ds = S["drift_2s_at_ref_interval"] * math.sqrt(tk * 1000 / S["drift_ref_interval_h"])
    dl = S["drift_2s_at_ref_interval"] * tk * 1000 / S["drift_ref_interval_h"]
    top = S["al_au"] - S["bias_known"] - S["ramp_au_per_s"] * D
    rows.append([tk, top - math.sqrt(rest + ds * ds), top - math.sqrt(rest + dl * dl)])
write_csv("diagrams/data/ch53-drift.csv", ["kh", "root", "lin"], rows)

# two-sided window: late and unwanted against the command level
U = S["al_au"] - S["ramp_au_per_s"] * D
Ls = S["normal_max_au"] + 5.80759610254219 * S["noise_sigma_au"]
rows = []
for tl in np.linspace(96.8, 99.6, 57):
    x = tl + S["bias_known"]
    late, prone = m.q_normal((U - x) / sig), 1 - m.q_normal((Ls - x) / sig)
    rows.append([tl, late, prone, late + prone])
write_csv("diagrams/data/ch53-twoside.csv", ["level", "late", "prone", "sum"], rows)

# chance of no failure in n demands, true failure probability 1e-3
write_csv("diagrams/data/ch53-free.csv", ["n", "p"], [[n, (1 - 1e-3) ** n] for n in range(0, 5001, 100)])

# decay of the lot between two time stamps
hl = c.data.half_life("F-18") / 60.0
write_csv("diagrams/data/ch53-decay.csv", ["t", "A"], [[t, 100 * 0.5 ** (t / hl)] for t in range(0, 241, 5)])

# chance that a sample without a defect passes
write_csv("diagrams/data/ch53-oc.csv", ["p", "n59", "n20"],
          [[100 * p, (1 - p) ** 59, (1 - p) ** 20] for p in np.linspace(0, 0.2, 41)])
print("figures: 8 csv written; subsets by l_agree")
