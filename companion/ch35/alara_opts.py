"""Shared by l_f_discrete.py and we1_alara.py: the four wall options of
WE 35-1 as annual protection cost, collective dose and individual dose."""
import common as c
from common import m, data


# [start: solve]
def options():
    av = data.reg("ch35.alara_value")
    so = data.reg("ch35.shield_options")
    crf = m.crf(av["discount_rate"], av["life_years"])
    rows = []
    for name, o in so["options"].items():
        ind = so["unshielded_mSv_per_person_a"] * o["transmission"]     # mSv
        rows.append({"name": name, "B": o["transmission"],
                     "capital": o["capital"], "annual": o["capital"] * crf,
                     "indiv_mSv": ind, "S_pmSv": ind * so["persons"]})
    return rows, av["alpha_per_person_Sv"], crf
# [end: solve]
