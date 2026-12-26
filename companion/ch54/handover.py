r"""Chapter 54 hand-over: results of the fire models, read by name by later chapters.  Six fields per key.  Every key
is this book's own arithmetic, tag m; the notes name the inputs and are generated from the variables that compute the
values.  Nothing here is a requirement, a rating, a spacing or a density of any standard."""
from __future__ import annotations

import json
import os

import common as c
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch54", "expected", "handover.json")
RETRIEVED = "2026-12-24"
SRC = "Chapter 54 programs on the register group fire (tags b and c) and Chapter 51 and 47 values read by name"


def build() -> dict:
    V = json.load(open(os.path.join(ROOT, "companion", "ch54", "expected",
                                    "values.json"), encoding="utf-8"))
    W = json.load(open(os.path.join(ROOT, "companion", "ch54", "expected",
                                    "we_values.json"), encoding="utf-8"))
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": "m", "source": SRC, "retrieved": RETRIEVED}

    a = c.ALPHA
    put("room.fire_load_density_MJ_m2", V["load.rph.density"], "MJ/m2",
        f"{V['load.rph.MJ']:.0f} MJ of wood, paper, polyethylene and ethanol (masses and heats tag c) over {c.A_RPH:.0f} m2")
    put("room.vent_limited_q_kW", V["vent.q_kw"], "kW",
        f"k = {V['vent.k']:.4f} from Cd, gas and air temperature (c) and g (a); open door {V['vent.W']:.1f} m wide; "
        f"{c.OPEN['E_air_MJ_per_kg']} MJ per kg air; fully involved room, not the first minutes")
    put("fire.t_to_1MW_fast_s", V["grow.t1MW.fast"], "s", f"time to 1 MW from Q = alpha t^2 with alpha {a} kW/s2 (tag b, rounded)")
    put("detect.smoke_time_s", V["time.smoke.fast"], "s",
        f"alpha {a} (b), detector at r = {c.DET['r_m']} m, H = {c.H_RPH} m, {c.DET['smoke_Q_kW']:.0f} kW threshold (c), jet speed (b)")
    put("detect.heat_time_s", c.T_ACT, "s",
        f"RTI {c.DET['RTI']} and {c.ACT_DT:.0f} K rise (c); alpha {a} (b); fire {c.Q_ACT:.1f} kW then; jet formula without a smoke layer: late side")
    put("detect.heat_fire_kW", c.Q_ACT, "kW", "fire power when the first heat element of the sample room opens")
    put("smoke.layer_2m_time_s", V["layer.zone.fast"], "s",
        f"smoke layer of the fast fire at 2.0 m in the closed room {c.A_RPH:.0f} m2 by {c.H_RPH} m; two-layer model, share {c.SHARE} of the heat in the gas (c)")
    put("confinement.q_flip_kW", V["press.flip"], "kW",
        f"fire power whose expansion flow equals the exhaust flow {c.FAN:.4f} m3/s of Chapter 51 when the share {c.SHARE} of the heat stays "
        f"in the gas (c); ideal limit with share 1: {V['press.flip_ideal']:.1f} kW")
    put("confinement.t_flip_s", V["press.t_flip"], "s", f"time for the fast fire (alpha {a}) to reach that power")
    put("strategy.isolate_release_m3", V["strat.D.unf"], "m3",
        f"VOLUME of hot gas, not soot and not activity; gaps of the closed room in {c.STRAT['horizon_s']:.0f} s, fire of {c.PUZ['Q_max_kW']:.0f} kW, "
        f"constant share {c.SHARE} of the heat in the gas (c); soot share {V['soot.D.cor'] + V['soot.D.out']:.3f} of what was made")
    put("strategy.bypass_release_m3", V["strat.C.unf"], "m3",
        f"VOLUME of hot gas, not soot and not activity; past the filter, extract {c.STRAT['smoke_extract_m3_s']} m3/s in {c.STRAT['horizon_s']:.0f} s, "
        f"same fire and share (c); soot share {V['soot.C.cor'] + V['soot.C.out']:.3f} of what was made")
    put("strategy.filter_extract_aset_s", V["strat.B.t2"], "s",
        f"smoke layer at 2.0 m with {c.STRAT['smoke_extract_m3_s']} m3/s drawn through the filter, same fire (c)")
    put("egress.rset_s", V["egr.rset"], "s", "smoke detection + 30 s + 60 s + walk + door (c)")
    put("water.demand_L_min", V["water.demand_Lmin"], "L/min",
        f"{V['water.heads']:.0f} heads at {c.SPR['density_L_min_m2']:.0f} L/min/m2 on {c.DET['spacing_m']:.0f} m squares plus "
        f"{c.SPR['hose_L_min']:.0f} L/min hose (c); NOT a standard's demand")
    put("water.retention_design_own_demand_m3", V["fw.mine_design"], "m3",
        f"Chapter 47's sum with THIS chapter's demand ({V['water.demand_Lmin']:.0f} L/min) held for {V['fw.dur']:.0f} min; Chapter 47's own key "
        f"firewater.retention_design_m3 uses {V['fw.base_fire'] / V['fw.dur'] * 1000:.0f} L/min and is a different quantity; margin included")
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write(chr(10))
    print(len(d), "keys")
