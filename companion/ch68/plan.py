r"""Chapter 68 waste streams, classes, volumes and the relative cost of a strategy.  Teaching arithmetic on the
register values A-1344 ... A-1347 (tag c); the cost is in RELATIVE units and is NOT an estimate (Chapter 69
owns estimating).  Raw strings only."""
import math

import common as c
import inventory as inv
import model as m

REF = c.A("reference_concentration")
DEC = REF["class_decades"]
PACK = c.A("packing")
COST = c.A("cost")
CON = c.A("concrete")
GAMMA = ("Co-60", "Mn-54", "Eu-152")
RHO = {"304L": c.RHO_STEEL, "Al6061": c.RHO_AL, "graphite": c.RHO_GRAPHITE, "Be": c.RHO_BE}
FILL = {"304L": PACK["steel_in_container"], "Al6061": PACK["aluminium_in_container"],
        "graphite": PACK["graphite_in_container"], "Be": PACK["beryllium_in_container"]}
CLASS_ORDER = "ABCD"


def refs():
    return {k: v for k, v in REF.items() if k != "class_decades"}


def stream_component(name, t_a):
    comp = inv.COMP[name]
    conc = inv.component(name, t_a)
    mat = comp["material"]
    s = m.sum_of_fractions(conc, refs())
    sg = m.sum_of_fractions({k: v for k, v in conc.items() if k in GAMMA}, refs())
    return {"name": name, "material": mat, "mass_kg": comp["mass_kg"], "conc": conc, "S": s, "S_gamma": sg,
            "class": m.waste_class(s, DEC), "class_g": m.waste_class(sg, DEC),
            "volume_m3": m.waste_volume_m3(comp["mass_kg"], RHO[mat], FILL[mat])}


def concrete_stream(t_a, gap_cm=None, kappa=None, relax_cm=None, trace="co_ordinary", eu_trace="eu_ordinary"):
    """Pool-wall concrete removed down to the depth at which the sum of fractions falls to 1; the stream's
    sum of fractions is the layer mean.  relax_cm: attenuation length of the activation in concrete."""
    gap = CON["base_gap_cm"] if gap_cm is None else gap_cm
    kp = CON["kappa_th_over_fast"] if kappa is None else kappa
    L = relax_cm if relax_cm is not None else CONC_RELAX["base"]
    face = inv.concrete_face(gap, kp, t_a, trace, eu_trace)
    conc = {k: face[k] for k in ("Co-60", "Eu-152")}
    s0 = m.sum_of_fractions(conc, refs())
    x = m.depth_to_reference(s0, 1.0, L)                       # S falls as e^{-x/L}: S(x)=1 at x = L ln S0
    area = CON["area_m2"] * CON["active_fraction"]
    mass = area * 1e4 * x * c.RHO_CONC / 1000.0               # cm2 x cm x g/cm3 -> g -> kg
    s_mean = s0 if x == 0 else L * (s0 - 1.0) / x
    sg = s_mean
    return {"name": "concrete", "material": "concrete", "mass_kg": mass, "conc": conc, "S0": s0, "depth_cm": x,
            "S": s_mean, "S_gamma": sg, "class": m.waste_class(s_mean, DEC), "class_g": m.waste_class(sg, DEC),
            "volume_m3": m.waste_volume_m3(mass, c.RHO_CONC, PACK["concrete_rubble"]) if mass > 0 else 0.0,
            "face": face}


CONC_RELAX = {"base": float(CON["relax_cm"]), "ch24_lo": c.CONC_DECADE_CM[0] / math.log(10.0), "ch24_hi": c.CONC_DECADE_CM[1] / math.log(10.0),
              "ch59": float(c.data.reg("cyc59.activation_profile")["lambda_act_cm"])}


def streams(t_a, **kw):
    out = [stream_component(n, t_a) for n in inv.COMP]
    out.append(concrete_stream(t_a, **kw))
    return out


def cost_immediate_parts(sts, hours=None, disp=None):
    """(labour, disposal) in relative units at the classes stored in the streams."""
    hours = COST["hours_per_t"] if hours is None else hours
    disp = COST["disposal_per_m3"] if disp is None else disp
    lab = sum(s["mass_kg"] / 1000.0 * hours[s["class_g"]] * COST["rate_per_h"] for s in sts)
    dsp = sum(s["volume_m3"] * disp[s["class"]] for s in sts)
    return lab, dsp


TOP = DEC[2]                                                # the smooth form stops growing at this sum of fractions
EXP_H = math.log(COST["hours_per_t"]["D"] / COST["hours_per_t"]["A"]) / math.log(TOP)
EXP_D = math.log(COST["disposal_per_m3"]["D"] / COST["disposal_per_m3"]["A"]) / math.log(TOP)


def smooth_parts(sts):
    """MAIN form of the cost since 2026-12-24, without classes: hours per tonne and disposal cost per cubic metre
    grow with a power of the sum of fractions, from the class A value at 1 to the class D value at 1e4."""
    clip = lambda x: min(max(x, 1.0), TOP)
    lab = sum(s["mass_kg"] / 1000.0 * COST["hours_per_t"]["A"] * COST["rate_per_h"] * clip(s["S_gamma"]) ** EXP_H for s in sts)
    dsp = sum(s["volume_m3"] * COST["disposal_per_m3"]["A"] * clip(s["S"]) ** EXP_D for s in sts)
    return lab, dsp


def smooth_work(sts):
    return sum(smooth_parts(sts)) * (1.0 + COST["fixed_fraction"])


def strategy_cost(t_a, **kw):
    sts = streams(t_a, **kw)
    lab, dsp = cost_immediate_parts(sts)
    base = (lab + dsp) * (1.0 + COST["fixed_fraction"])
    return {"labour": lab, "disposal": dsp, "fixed": COST["fixed_fraction"] * (lab + dsp), "work": base, "streams": sts}
