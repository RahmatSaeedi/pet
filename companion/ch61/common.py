r"""Chapter 61 shared inputs.

Where each input comes from:
  register group logi61 (A-1200 ... A-1212, tag c) and ds10 (A-1213, A-1214, tag c): teaching values
  register group hospitals (A-010, tag c, Chapter 1): the three destination hospitals
  register group rpharm58.records (A-1153, tag c, Chapter 58): the clock-error list, read by name
  nuclear data (tag a): half-lives of F-18, Ga-68, Cu-64, Zr-89, I-131, Lu-177
  Chapter 32 hand-over: gammaK.* (tag m there), read by name and never recomputed (one owner)
  Chapter 34 hand-over: atten.mu_Pb_511keV_total (tag m there), narrow beam, TOTAL (coherent included)
  Chapter 30 hand-over: assay.dc.u_c_rel, impurity.Lu-177m.ratio.* (tag m there), read by name
  Chapter 58 hand-over: chain.survival (tag m there), read by name for the design studio
  Chapter 43 register delivery (A-849), Chapter 5 reliability (A-083), Chapter 57 cell57.reference (A-1120)
  and Chapter 33's lead mu (the one Chapter 57 uses): read by name, see READ_FROM and REF57 below
No value of any regulation is stored or read.  Raw strings only."""
from __future__ import annotations

import json
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = os.path.dirname(HERE)
sys.path.insert(0, COMP)
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.chapters import load  # noqa: E402
from homayoun.report import Report, ROOT  # noqa: E402,F401
import model as m  # noqa: E402

NL = chr(10)
RET = "2026-12-04"


def out(name: str) -> str:
    return f"companion/ch61/expected/{name}.txt"


C43 = data.reg("ch43.delivery")                              # A-849, read by name
HOSP_FIRST = data.reg("hospitals.first_injection_after_arrival_min")   # A-010
HOSP_SLOT = data.reg("hospitals.injection_interval_min")               # A-010
REL_BETA = data.reg("reliability.common_cause_beta")                    # A-083
REL_AVAIL = data.reg("reliability.daily_availability")                  # A-083
# Values another chapter's register group already holds are READ here, never retyped.
READ_FROM = {
    "dispatch": {"unload_min_per_stop": ("A-849", C43["unload_min_per_stop"]),
                 "first_injection_after_arrival_min": ("A-010", HOSP_FIRST)},
    "fleet": {"vans_owned": ("A-849", C43["vans_available"]),
              "window_h": ("A-849", C43["morning_window_h"])},
    "backup": {"beta_common": ("A-083", REL_BETA),
               "p_backup_day": ("A-083", round(1.0 - REL_AVAIL["regional_supplier"], 12)),
               "slot_min": ("A-010", HOSP_SLOT)},
}


def A(name: str):
    d = dict(data.reg("logi61." + name))
    for k, (_, v) in READ_FROM.get(name, {}).items():
        d[k] = v
    return d


def hand(ch: int) -> dict:
    p = os.path.join(COMP, f"ch{ch:02d}", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        d = json.load(fh)
    if len(d) == 1 and isinstance(next(iter(d.values())), dict) and "value" not in next(iter(d.values())):
        d = next(iter(d.values()))
    return d


def hv(ch: int, key: str) -> float:
    v = hand(ch)[key]
    return float(v["value"] if isinstance(v, dict) else v)


def hnote(ch: int, key: str) -> str:
    return str(hand(ch)[key]["note"])


def half_life_s(name: str) -> float:
    return float(data.half_life(name, "s"))


def lam(name: str) -> float:
    """Decay constant in 1/min (tag a: half-life from the book's nuclear data)."""
    return m.lam_per_min(half_life_s(name))


NUCS = ["F-18", "Ga-68", "Cu-64", "Zr-89", "I-131", "Lu-177"]
NUC_FA = {"F-18": r"$^{18}\mathrm{F}$", "Ga-68": r"$^{68}\mathrm{Ga}$", "Cu-64": r"$^{64}\mathrm{Cu}$",
          "Zr-89": r"$^{89}\mathrm{Zr}$", "I-131": r"$^{131}\mathrm{I}$", "Lu-177": r"$^{177}\mathrm{Lu}$"}
LAM_F = lam("F-18")

PK = A("package")
QM = A("qmodel")
DC = A("dose_coeff")
CT = A("class_table")
DSP = A("dispatch")
RT = A("routes")
FL = A("fleet")
AIR = A("air")
DRV = A("driver")
SPL = A("spill")
BK = A("backup")
CUS = A("custody")
WE = A("we_inputs")
DSC = dict(data.reg("ds10.capacity"))
DSC["dose_MBq_at_injection"] = float(C43["dose_activity_MBq_at_injection"])   # A-849
CLK = data.reg("rpharm58.records")["clock_err_s"]
HOSP = {k: data.reg("hospitals." + k) for k in ("h_a", "h_b", "h_c")}

GAMMA = {n: hv(32, "gammaK." + n) for n in NUCS}     # uGy m2/(MBq h), Chapter 32, tag m there
MU_PB = hv(34, "atten.mu_Pb_511keV_total")             # 1/cm, Chapter 34, tag m there (narrow beam, total)
U_DC = hv(30, "assay.dc.u_c_rel")                      # relative standard uncertainty, Chapter 30
LU_RATIO = {d: hv(30, f"impurity.Lu-177m.ratio.t{d}d") for d in (0, 7, 14, 21)}


# Chapter 57's hot-cell wall basis, READ by name (never retyped): batch from Chapter 32's printed
# table, operator distance and target rate from Chapter 57's register group cell57 (A-1120).
REF57 = data.reg("cell57.reference")
BATCH57_MBQ = 1000.0 * float(
    [ln for ln in open(os.path.join(ROOT, "companion/ch32/expected/l_i_hotcell.txt"),
                       encoding="utf-8").read().splitlines()
     if ln.startswith("F-18 (daily batch, EOB)")][0].split()[-1])
D57_M, P57_UGY_H = float(REF57["d_op_m"]), float(REF57["P_target_uGy_h"])
# Chapter 57's mu of lead at 511 keV (Chapter 33 total_with_coh, the _total convention)
M33 = load(33, "model")
MU_PB_57 = float(M33.make_medium("lead").mu(0.511, "total_with_coh"))   # 1/cm
T_F_MIN = half_life_s("F-18") / 60.0                                     # half-life of F-18 in minutes (tag a)


_Base = Report


class Report(_Base):                                   # long lines are folded instead of refused
    def line(self, text=""):
        for part in (textwrap.wrap(str(text), 78, subsequent_indent="    ", break_on_hyphens=False)
                     if len(str(text)) > 78 else [text]):
            super().line(part)


def save_values(name: str, d) -> None:
    """Unrounded results of one program, for tables, figures and tests."""
    with open(os.path.join(HERE, "expected", name + ".json"), "w", encoding="utf-8", newline=NL) as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write(NL)


def values(name: str):
    with open(os.path.join(HERE, "expected", name + ".json"), encoding="utf-8") as fh:
        return json.load(fh)


def publish(**values) -> None:
    """Merge UNROUNDED comparison values into expected/valid.json (D-945)."""
    path = os.path.join(HERE, "expected", "valid.json")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cur = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            cur = json.load(fh)
    cur.update({k: float(v) for k, v in values.items()})
    with open(path, "w", encoding="utf-8", newline=NL) as fh:
        json.dump(cur, fh, indent=1, sort_keys=True)
        fh.write(NL)
