"""Lesson e-indep: control and protection sharing a sensor. A control loop holds
a variable; its sensor fails HIGH-reading-LOW (reads lower than the truth), the
controller then drives the variable UP (a demand) while the protection channel
that uses the same sensor does not see it. Fictional frequencies (tag c)."""
import common as c
import model as m
from homayoun.report import Report

# fictional inputs, printed so the reader sees them (A-1040 style, tag c)
lam_sensor_low = 2.0e-6        # per h, sensor drifts to read low (dangerous for both)
hours = c.HOURS_PER_YEAR
q_prot = m.channel_unavailability(c.LAM_DU, c.LAM_DD, c.T_PROOF, c.MTTR)
q_sep_sensor = 3.5e-3          # separate protection sensor hidden-failure prob (a part of q)
f_other = 0.30                 # per year, demands NOT caused by the control sensor
r = Report()
r.line("fictional inputs: lambda_low = 2e-6 /h read-low failure of one sensor")
r.kv("lambda_low per year", lam_sensor_low * hours, ".4f", "1/a")
r.kv("other demand frequency", f_other, ".2f", "1/a")
r.kv("protection channel unavailability q", q_prot, ".4e")
r.line()
# shared: a read-low sensor failure (a) raises a demand through control and
# (b) disables the protection (same sensor) with certainty
f_shared_bad = lam_sensor_low * hours
unm_shared = f_shared_bad * 1.0 + f_other * q_prot
# separate: the demand still arises; protection works unless its OWN sensor failed
unm_sep = f_shared_bad * q_prot + f_other * q_prot
r.kv("shared sensor: unmitigated demands", unm_shared, ".4e", "1/a")
r.kv("separate sensors: unmitigated demands", unm_sep, ".4e", "1/a")
r.kv("ratio shared / separate", unm_shared / unm_sep, ".2f")
r.kv("share of shared case due to the common sensor", f_shared_bad / unm_shared, ".4f")
r.line()
r.line("a protective vote of three sensors that also feed control: 2oo3 against")
r.line("the control selecting the median of the same three")
q = q_prot
sep2oo3 = m.missed_trip(q, 3, 2)
r.kv("independent 2oo3 missed trip", sep2oo3, ".4e")
# if a single sensor failure (read low) both creates a demand and removes one
# of the three votes: conditional on a demand caused by a failure of sensor 1,
# only 2 channels remain and BOTH must signal: 2oo2 of the survivors
cond = m.missed_trip(q, 2, 2)
r.kv("after a sensor-caused demand: missed trip", cond, ".4e")
r.kv("ratio (loss of one vote)", cond / sep2oo3, ".1f")
r.save(c.out("l_shared"))
c.publish(shared_unm=unm_shared, sep_unm=unm_sep, shared_ratio=unm_shared / unm_sep, cond_ratio=cond / sep2oo3)
