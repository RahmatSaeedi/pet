r"""Lesson j-survey: the final survey: how many samples, and what a counting measurement can see (Chapter 30
detection-limit method).  Teaching values A-1351."""
import math

import common as c
import model as m

SV = c.A("survey")
M30 = c.load(30, "model")
REFC = c.A("reference_concentration")["Co-60"]

if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson j-survey: samples and detection limit against the reference")
    r.kv("sample mass", SV["sample_masses_g"], ".0f", "g")
    r.kv("relative sd between samples", SV["relative_sd_between_samples"], ".2f")
    r.kv("z (one-sided)", SV["confidence_z"], ".3f")
    r.kv("reference, Co-60 (A-1345)", REFC, ".1f", "Bq/g")
    r.line()
    rows = []
    for n in (1, 4, 16, 64):
        rows.append([n, m.survey_mean_limit(SV["relative_sd_between_samples"], n, SV["confidence_z"])])
    r.table(["n samples", "upper limit / mean"], rows, [".0f", ".4f"])
    r.line()
    rows = []
    for f in (0.1, 0.25, 0.5, 0.75, 0.9):
        rows.append([f, m.samples_needed(SV["relative_sd_between_samples"], SV["confidence_z"], f)])
    r.table(["true mean / ref", "samples needed"], rows, [".2f", ".0f"])
    r.kv("threshold fraction used (A-1351)", SV["threshold_fraction"], ".2f")
    r.line()
    rows = []
    for b in SV["background_counts"]:
        s0, lc, ld = M30.currie(b, 1.0, 1.645, 1.645)
        a_d = ld / (SV["gamma_efficiency"] * SV["gamma_yield"] * SV["live_time_s"])
        conc = a_d / SV["sample_masses_g"]
        rows.append([b, lc, ld, a_d, conc, conc / REFC])
    r.table(["B counts", "L_C", "L_D", "A_D Bq", "Bq/g", "/ ref"], rows, [".0f", ".2f", ".2f", ".3f", ".4f", ".4f"])
    r.line()
    r.kv("L_D closed form 2.71 + 4.65 sqrt(B), B=250", 2.71 + 4.65 * math.sqrt(250.0), ".2f")
    r.kv("efficiency, yield, live time (A-1351)", f"{SV['gamma_efficiency']:g}, {SV['gamma_yield']:g}, {SV['live_time_s']:g} s")
    c.save(r, "l_survey")
