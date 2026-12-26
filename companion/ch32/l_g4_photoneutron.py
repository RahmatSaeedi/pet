"""Lesson g4: the photoneutron route as a source: separation energies from
AME2020 mass excesses, and which photon emitters have lines above them.
No cross sections are used: this is a THRESHOLD and photon-supply argument."""
import common as c
import model as m
from homayoun import data

r = c.Report()
me = data.nuclear()["mass_excess"]
# [start: sn]


def sn(daughter, parent):
    """Neutron separation energy (MeV) of `parent` leaving `daughter`:
    S_n = ME(daughter) + ME(n) - ME(parent), mass excesses in keV."""
    return (me[daughter]["value"] + me["n"]["value"]
            - me[parent]["value"]) / 1e3
# [end: sn]


thr = {"H-2 (D)": sn("H-1", "H-2"), "Be-9": sn("Be-8", "Be-9"),
       "C-13": sn("C-12", "C-13")}
for k, v in thr.items():
    r.kv("threshold S_n " + k, v, ".4f", "MeV")
r.line()
rows = []
for n in ("Ba-137m", "Nb-95", "Zr-95", "Co-60", "I-132", "La-140", "Na-24",
          "Ar-41", "Al-28", "Mn-56", "N-16"):
    ln = c.lines(n)
    e_tot = sum(E * y for E, y in ln)
    row = [n]
    for k in ("H-2 (D)", "Be-9", "C-13"):
        t = thr[k] * 1e3
        e_ab = sum(E * y for E, y in ln if E > t)
        row.append(e_ab / e_tot)
    rows.append(row)
r.table(["emitter", "D", "Be-9", "C-13"], rows, ["", ".4f", ".4f", ".4f"])
r.line("energy fraction of the photon emission in lines above the threshold")
r.line()
sp = "companion/ch32/expected/l_g2_carriers.txt"
frac = {a[0]: a[1:] for a in rows}
r.kv("1 d: share of photon power from La-140", c.printed_col(sp, "La-140", 1), ".3f")
r.kv("1 d: share from I-132", c.printed_col(sp, "I-132", 1), ".3f")
r.kv("La-140 + I-132 energy above Be-9 threshold (of total power)",
     c.printed_col(sp, "La-140", 1) * frac["La-140"][1]
     + c.printed_col(sp, "I-132", 1) * frac["I-132"][1],
     ".4f")
r.kv("  power carried by these two (of total)",
     c.printed_col(sp, "La-140", 1) + c.printed_col(sp, "I-132", 1), ".3f")
import re
txt = c.read_ch(sp)
r.line()
r.line("whole covered inventory at 1 d (lesson g2, every nuclide with line data):")
cov = float(re.search(r"line-data coverage of the power ([0-9.]+)", txt).group(1))
for k in ("Be-9", "D"):
    a, b = re.search(rf"above {k} threshold: of covered ([0-9.]+), of net power ([0-9.]+)", txt).groups()
    r.kv(f"  above {k} threshold, of covered power", float(a), ".4f")
    r.kv(f"  above {k} threshold, of net power", float(b), ".4f")
r.kv("  coverage by nuclides with line data", cov, ".4f")
r.kv("  power with no line data", 1 - cov, ".4f")
r.save(c.out("l_g4_photoneutron"))
