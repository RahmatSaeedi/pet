r"""Lesson f-shield: how the number of uptake rooms and the rule for choosing a room change the load of
the busiest room, which is the load a wall is built for (Chapter 34 supplies the wall)."""
import common as c
import model as m

N_DAYS = int(c.DES["n_days"])
SEED = int(c.DES["seed"])
P0 = c.base_params()
r = c.Report()
yrs = c.C34["days_per_year"]
d1 = c.ho(34, "uptake_room.dose_per_visit_at_1m")
rows = []
# [start: policy]
for R in (5, 6, 7, 8, 9):
    out = []
    for pol in ("first", "rotate"):
        res = m.run_days(P0, R, N_DAYS, SEED, pol)
        out.append(float(res["room_use_per_day"].max()))
    avg = float(m.run_days(P0, R, N_DAYS, SEED)["scanned"].mean()) / R
    rows.append((R, avg, out[0], out[1], out[0] * yrs * d1 / 1000.0, out[1] * yrs * d1 / 1000.0))
# [end: policy]
r.line(f"busiest room, patients per day; {N_DAYS} days, seed {SEED}")
r.table(["rooms", "average", "first-free", "rotate", "mSv/a first", "mSv/a rot"],
        [list(x) for x in rows], ["d", ".3f", ".3f", ".3f", ".2f", ".2f"])
r.line()
r.kv("Chapter 34 dose per visit at 1 m", d1, ".3f", "uSv")
r.kv("Chapter 34 annual at 1 m, average", c.ho(34, "uptake_room.D1_annual_at_1m"), ".3f", "mSv/a")
c.save(r, "l_policy")
