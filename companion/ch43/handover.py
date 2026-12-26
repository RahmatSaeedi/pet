"""Chapter 43 hand-over (D-929/D-936): {value, unit, note, tag, source, retrieved}.
Every key is tag m (computed by this book); each note names the tag of every
input, generated from the same variables that compute the value (D-929b). The
teaching assumptions themselves are register entries A-840 ... A-857.
Writes expected/handover.json and handover.txt."""
import json
import os
import numpy as np
import common as c
from common import Report, ROOT, RETRIEVED, m
from l_e2_adjacency import LAY_A, LAY_B

JSON = os.path.join(ROOT, "companion", "ch43", "expected", "handover.json")
SRC = "Chapter 43 model (companion/ch43) reading register group ch43"


def num(x):
    """Four significant figures, no exponent; thousands apart."""
    return f"{x:,.0f}".replace(",", r"\,") if abs(x) >= 1000 else f"{x:.4g}"


U = "واحد هزینه در روز"
FA = {
    "adjacency.J.construction_order": ("هزینه سفر، ترتیب ساختن", U),
    "adjacency.J.hand_zoning": ("هزینه سفر، چیدمان طراح", U),
    "adjacency.J.global_optimum": ("کمترین هزینه سفر", U),
    "adjacency.J.zoned_optimum": ("کمترین هزینه سفر با منطقه‌بندی", U),
    "adjacency.zoning_price_fraction": ("افزایش هزینه سفر با منطقه‌بندی، نسبت به کمترین", "بی‌یکا"),
    "adjacency.J.median_of_all": ("میانه هزینه سفر همه چیدمان‌ها", U),
    "flow.product.weight_per_module": ("وزن سفر دوز در هر گام", "واحد هزینه"),
    "crossing.Nx.greedy.construction_order": ("امتیاز تقاطع، ترتیب ساختن", "بی‌یکا"),
    "crossing.Nx.greedy.hand_zoning": ("امتیاز تقاطع، چیدمان طراح", "بی‌یکا"),
    "crossing.Nx.greedy.global_optimum": ("امتیاز تقاطع، کم‌هزینه‌ترین", "بی‌یکا"),
    "crossing.Nx.greedy.zoned_optimum": ("امتیاز تقاطع، کم‌هزینه‌ترین با منطقه‌بندی", "بی‌یکا"),
    "pressure.loop.required_drop_at_step": ("اختلاف فشار در مستقیم با پله $12.5$ پاسکال", "پاسکال"),
    "pressure.open_door_orifice_flow_at_step": ("جریان محاسبه‌شده از در باز، اگر همان پله می‌ماند", "متر مکعب در ثانیه"),
    "boundary.radius.bare_uptake_room.controlled": ("مرز شش میلی‌سیورت در سال، اتاق جذب بدون دیوار", "متر از چشمه"),
    "boundary.radius.bare_uptake_room.supervised": ("مرز یک میلی‌سیورت در سال، اتاق جذب بدون دیوار", "متر از چشمه"),
    "boundary.wall_thickness.supervised_at_wall_face.uptake_room": ("ضخامت بتن برای یک میلی‌سیورت در سال در $1.5$ متری", "سانتی‌متر"),
    "gate.overlaps_per_peak_hour.shared": ("دیدار در دروازه مشترک، ساعت اوج", "در ساعت"),
    "delivery.max_transit": ("برد دوز با سقف دو برابر", "دقیقه"),
    "space.gross_total": ("مساحت ناخالص پردیس", "متر مربع"),
    "space.site_area": ("زمین پردیس", "هکتار"),
    "expansion.expected_pv.retrofit": ("ارزش حال راه دیر، امید ریاضی", "میلیون واحد پول"),
    "expansion.expected_pv.provision": ("ارزش حال راه آماده، امید ریاضی", "میلیون واحد پول"),
    "expansion.expected_pv.modular": ("ارزش حال راه ماژولار، امید ریاضی", "میلیون واحد پول"),
    "expansion.breakeven_probability.provision_needed_in_year_8": ("احتمال سربه‌سر آماده‌سازی، نیاز در سال هشتم", "بی‌یکا"),
    "security.excess_pairs.graded_levels": ("جفت‌های اضافه نقش و واحد در نظام سطحی", "جفت"),
}


def build():
    out = {}

    def put(key, value, unit, note, source=SRC):
        assert note and source
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m",
                    "source": source, "retrieved": RETRIEVED}

    perms, tot = m.all_costs()
    pa, pb = m.perm_from_grid(LAY_A), m.perm_from_grid(LAY_B)
    ja, jb = m.travel_cost(pa), m.travel_cost(pb)
    jc = float(tot.min())
    from l_e3_search import zoned_mask
    jd = float(np.min(np.where(zoned_mask(perms), tot, np.inf)))
    w = m.weights()
    basis = ("nine units on a 3x3 grid of abstract slots, two gates, six flows "
             f"(trips A-841 tag c; weights A-842 tag c with product weight {w['product']:.3f} from the F-18 half-life tag a)")
    put("adjacency.J.construction_order", ja, "cost units/d", "layout RCP/FTW/LMA; " + basis)
    put("adjacency.J.hand_zoning", jb, "cost units/d", "layout ATF/RPC/WML; " + basis)
    put("adjacency.J.global_optimum", jc, "cost units/d", f"minimum over all {len(tot)} assignments; " + basis)
    put("adjacency.J.zoned_optimum", jd, "cost units/d",
        "minimum over assignments with T and A in the north row and W, L, M in the south row; " + basis)
    put("adjacency.zoning_price_fraction", jd / jc - 1.0, "", f"J_zoned / J_optimum - 1; {basis}")
    put("adjacency.J.median_of_all", float(np.median(tot)), "cost units/d", "median over all assignments; " + basis)
    put("flow.product.weight_per_module", w["product"], "cost units per trip-module",
        f"dose value {m.reg('flow_weights')['product_dose_value']:.0f} (A-842, tag c) x (1 - exp(-lambda t)); "
        f"lambda from the F-18 half-life {c.data.half_life('F-18', 'min'):.2f} min (tag a); t = pitch / cart speed (A-840, A-842, tag c)")
    for name, lay in (("construction_order", LAY_A), ("hand_zoning", LAY_B)):
        p = m.perm_from_grid(lay)
        nx, _ = m.crossing_counts(m.route_all(p))
        put(f"crossing.Nx.greedy.{name}", nx, "severity-weighted shared edges",
            "greedy routing in the order people, patients, material, product, waste, maintenance; K matrix A-843 tag c; " + basis)
    for name, lay in (("global_optimum", ["MAT", "RPF", "WLC"]), ("zoned_optimum", ["CAT", "RPF", "WML"])):
        p = m.perm_from_grid([list(x) for x in lay])
        nx, _ = m.crossing_counts(m.route_all(p))
        put(f"crossing.Nx.greedy.{name}", nx, "severity-weighted shared edges",
            "greedy routing as above; K matrix A-843 tag c; " + basis)
    s = m.reg("pressure_cascade")
    put("pressure.loop.required_drop_at_step", 4 * s["step_Pa"], "Pa",
        f"4 x step {s['step_Pa']} Pa (A-847, tag c): the drop the loop LOBBY-GOWN-PREP-DISP-RADC-LOBBY forces on the door DISP-RADC; door limit {s['max_drop_Pa']} Pa (A-847, tag c)")
    v, q = m.door_flow(s["step_Pa"])
    put("pressure.open_door_orifice_flow_at_step", q, "m3/s",
        f"Cd {s['discharge_coefficient']} x area {s['door_area_m2']} m2 x sqrt(2 dp/rho) at dp = step {s['step_Pa']} Pa, rho {s['air_density_kg_per_m3']} kg/m3 (A-847, tag c); an UPPER bound on the transient, not an operating value; sizing is Chapter 51's")
    d = m.reg("rad_designation")
    d1 = m.published(34, "uptake_room.D1_annual_at_1m")
    for nm, lim in (("controlled", d["controlled_mSv_per_a"]), ("supervised", d["supervised_mSv_per_a"])):
        put(f"boundary.radius.bare_uptake_room.{nm}", m.boundary_radius(lim, 0.0), "m",
            f"sqrt(D1 / trigger): D1 {d1:.3f} mSv/a at 1 m (Chapter 34 key uptake_room.D1_annual_at_1m, tag m), trigger {lim} mSv/a (A-845, tag c, values of regulation 17 of the UK IRR 2017 used as teaching thresholds); occupancy 1; no wall")
    put("boundary.wall_thickness.supervised_at_wall_face.uptake_room", _t(d1, 1.5, d["supervised_mSv_per_a"]), "cm",
        f"concrete thickness for the dose at 1.5 m to equal {d['supervised_mSv_per_a']} mSv/a (A-845, A-846, tag c); D1 Chapter 34 (tag m); mu and buildup from ONE producer, Chapter 33: no-coherent concrete mu at 511 keV (tag m) and its concrete buildup table given at 0.5 MeV, point isotropic infinite medium (tag m), a conservative bound for a finite slab (D-943)")
    gs = m.gate_streams()
    t = m.reg("traffic")
    put("gate.overlaps_per_peak_hour.shared", m.overlaps_per_hour(gs["lam_clin"], t["clinical_gate_occupancy_s"], gs["lam_ind"], t["industrial_gate_occupancy_s"]), "1/h",
        f"clinical {gs['lam_clin']:.2f}/h and industrial {gs['lam_ind']:.2f}/h arrivals from the flow table A-841, delivery plan A-849 and A-848 (tag c); gate occupancy {t['clinical_gate_occupancy_s']:.0f} s and {t['industrial_gate_occupancy_s']:.0f} s (A-848, tag c)")
    put("delivery.max_transit", m.max_range_min(), "min",
        f"F-18 half-life {c.data.half_life('F-18', 'min'):.2f} min (tag a) x log2(decay factor {m.reg('delivery')['max_decay_factor']}) (A-849, tag c)")
    rows_, ratio = m.space()
    put("space.gross_total", sum(x[3] for x in rows_), "m2", "sum of net / eta over nine units (A-850, tag c, order of magnitude)")
    put("space.site_area", sum(x[5] for x in rows_) * ratio / 1e4, "ha", f"sum of footprints x site ratio {ratio} (A-850, tag c)")
    probs = {"low": 0.25, "base": 0.5, "high": 0.25}
    for opt in ("retrofit", "provision", "modular"):
        put(f"expansion.expected_pv.{opt}", sum(p * m.option_npv(opt, s_)[0] for s_, p in probs.items()) / 1e6, "million currency",
            "scenario weights 0.25/0.5/0.25 (tag c), growth rates A-851, costs A-852 (tag c), population and growth A-004 (tag c); a fictional currency")
    put("expansion.breakeven_probability.provision_needed_in_year_8", m.breakeven_probability(8.0)[2], "",
        "premium / discounted saving of provision against retrofit when the scanner is needed in year 8; A-852 (tag c)")
    z = m.reg("security_levels")
    put("security.excess_pairs.graded_levels", _excess(), "role-unit pairs",
        "pairs opened by cumulative levels beyond the per-unit list; abstract roles and levels A-854 (tag c); no place or barrier is modelled")
    return out


def _t(d1, r, lim):
    from l_c4_campus import thickness_for
    return thickness_for(d1, r, lim)


def _excess():
    s = m.reg("security_levels")
    za = m.reg("zone_attributes")["access_level"]
    codes = m.reg("units")["codes"]
    ex = 0
    for tasks in s["role_tasks"].values():
        need = max(za[u] for u in tasks)
        ex += len([u for u in codes if za[u] <= need]) - len(tasks)
    return ex


def main():
    out = build()
    os.makedirs(os.path.dirname(JSON), exist_ok=True)
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    r = Report()
    r.line("all keys tag m; inputs' own tags are named in each note (JSON)")
    r.table(["key", "value", "unit"], [[k[:46], v["value"], v["unit"][:14]] for k, v in out.items()],
            ["", ".5g", ""])
    r.save(c.OUT + "handover.txt")
    nl = chr(10)
    zw = chr(0x200b)
    rows = ["| چه چیزی | مقدار | یکا | نام کلید |", "|:-------|---:|:----|:--------|"]
    assert set(FA) == set(out), set(FA) ^ set(out)
    for k, v in out.items():
        kk = k.replace(".", "." + zw).replace("_", "_" + zw)
        fa, unit = FA[k]
        rows.append(f"| {fa} | ${num(v['value'])}$ | {unit} | [{kk}]{{.ltr}} |")
    cap = ("مقدارهایی که فصل‌های بعد از این فصل می‌خوانند. همه محاسبه‌شده‌اند (م) و بر فرض‌های آموزشی تکیه دارند "
           "{#tbl-ch43-handover}")
    txt = ("<!-- GENERATED by companion/ch43/handover.py; do not edit. -->" + nl + nl + nl.join(rows)
           + nl + nl + ": " + cap + nl)
    with open(os.path.join(ROOT, "chapters", "43", "_43-gen-handover.qmd"), "w",
              encoding="utf-8", newline=nl) as fh:
        fh.write(txt)


if __name__ == "__main__":
    main()
