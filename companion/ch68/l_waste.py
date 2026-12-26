r"""Lesson e-waste: sorting by the sum of fractions, packing into volumes (teaching references, not limits)."""
import common as c
import inventory as inv
import model as m
import plan

if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson e-waste: classes by the sum of fractions, mass and container volume")
    r.kv("class boundaries on S (A-1345)", "1 / 100 / 10000")
    r.line()
    for t in (0.0, 30.0, 100.0):
        sts = plan.streams(t)
        r.line(f"deferral {t:g} a")
        rows = [[s["name"], s["mass_kg"] / 1000.0, s["S"], s["S_gamma"], s["class"], s["class_g"], s["volume_m3"]]
                for s in sts]
        r.table(["stream", "mass t", "S", "S gamma", "disp", "hand", "vol m3"], rows,
                ["s", ".2f", ".2e", ".2e", "s", "s", ".2f"])
        mass_by = {k: 0.0 for k in "ABCD"}
        vol_by = {k: 0.0 for k in "ABCD"}
        for s in sts:
            mass_by[s["class"]] += s["mass_kg"] / 1000.0
            vol_by[s["class"]] += s["volume_m3"]
        r.kv("mass by disposal class A B C D (t)", " ".join(f"{mass_by[k]:.1f}" for k in "ABCD"))
        r.kv("volume by class A B C D (m3)", " ".join(f"{vol_by[k]:.1f}" for k in "ABCD"))
        r.kv("total mass / volume", f"{sum(mass_by.values()):.1f} t / {sum(vol_by.values()):.1f} m3")
        r.line()
    # packing sensitivity: concrete rubble and steel
    rows = []
    for fill in (0.4, 0.6, 0.8):
        v = m.waste_volume_m3(plan.concrete_stream(0.0)["mass_kg"], c.RHO_CONC, fill)
        rows.append([fill, v])
    r.table(["rubble fill", "volume m3"], rows, [".2f", ".1f"])
    r.line()
    comp = inv.COMP
    r.kv("metal and moderator mass", sum(v["mass_kg"] for v in comp.values()) / 1000.0, ".2f", "t")
    c.save(r, "l_waste")
