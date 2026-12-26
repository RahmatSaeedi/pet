"""Chapter 15 shared imports: this chapter's model (imported first, so that
the plain name `model` is Chapter 15's), the 2D core model (cores.py, which
loads Chapter 11's materials and solver), the register and helpers that
read other chapters' printed results BY NAME."""
from __future__ import annotations

import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)

from homayoun import data  # noqa: E402
from homayoun.report import Report, write_csv, ROOT  # noqa: E402,F401
import model  # noqa: E402  (companion/ch15/model.py)
import cores  # noqa: E402

R = data.reg
BETA = R("hrr.beta_eff")


def nuc():
    return data.nuclear()


def read_kv(rel_path: str, key: str) -> float:
    """First number after the dotted leader of the line that starts with
    `key` in another chapter's expected output (read by name)."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(key):
                rest = line[len(key):]
                m = re.search(r"\.{2,}\s*([-+0-9.eE]+)", rest)
                if m:
                    return float(m.group(1))
    raise KeyError(f"{key!r} not found in {rel_path}")


def read_row(rel_path: str, first: str) -> list[str]:
    """Cells of the first table row whose first cell equals `first`."""
    with open(os.path.join(ROOT, rel_path), encoding="utf-8") as fh:
        for line in fh:
            cells = line.split()
            if cells and cells[0] == first:
                return cells
    raise KeyError(f"row {first!r} not found in {rel_path}")


def ch14() -> dict:
    """Chapter 14 owns burnup and the fission-product poisons: its printed
    results are read BY NAME (magnitudes as positive fractions):
    equilibrium xenon (xe: one-group share of the neutrons; xe_core: its
    worth in the core, W = 1.5 times the share, Ch 14 lesson d-worth) and
    samarium at the ANL BOL core-average thermal flux, the saturation limit y/nu, phi_X, the full-power days of
    the benchmark 5 % step and the U-235 destroyed per MWd (EOL balance)."""
    cyc = "companion/ch14/expected/l_hrr_cycle.txt"
    xen = "companion/ch14/expected/l_xenon.txt"
    sam = "companion/ch14/expected/l_samarium.txt"
    ene = "companion/ch14/expected/l_energy.txt"
    sht = "companion/ch14/expected/l_shutdown.txt"
    cor = "companion/ch14/expected/l_coreworth.txt"
    return dict(
        # share of the produced neutrons (one group) and worth in the core
        xe=abs(read_kv(cyc, "equilibrium Xe, Sm worth (one group)")) * 1e-5,
        xe_core=float(read_row(cor, "BOL")[2]) * 1e-5,
        xe_w=read_kv(cor, "W used in the chapter"),
        xe_sat=abs(read_kv(xen, "saturation limit gamma/nu")) * 1e-5,
        phix=read_kv(xen, "phi_X = lambda_X/sigma_X"),
        sm=abs(read_kv(sam, "rho_Sm with Pm burnout")) * 1e-5,
        sm_simple=abs(read_kv(sam, "rho_Sm = -gamma/nu")) * 1e-5,
        xe_peak_extra=abs(read_kv(sht, "extra worth at the peak")) * 1e-5,
        xe_peak_h=read_kv(sht, "peak time (root, closed form)"),
        days=read_kv(cyc, "full-power days per cycle"),
        mwd=read_kv(cyc, "energy per cycle"),
        g_fis=read_kv(ene, "U-235 fissioned per MWd"),
        g_simple=read_kv(ene, "all fissions U-235, thermal alpha"),
        g_mwd=read_kv(ene, "EOL balance (share and alpha)"),
        alpha_th=read_kv(ene, "thermal group only"),
        alpha_eol=read_kv(ene, "ANL EOL neutron balance"),
        share_u5=read_kv(ene, "U-235 share of fissions (EOL)"),
        phi=R("hrr_anl.flux_leu_bol")[3],
    )


def pcm(x: float) -> float:
    return x * 1e5


def dollars(x: float) -> float:
    return x / BETA


class ch11_modules:
    """Context: while inside, the plain names `common` and `model` are
    Chapter 11's (some Ch 11 functions import `common` lazily)."""

    def __enter__(self):
        self.saved = {k: sys.modules.get(k) for k in ("common", "model")}
        sys.modules["common"] = cores.c11
        sys.modules["model"] = cores.m11
        return self

    def __exit__(self, *exc):
        for k, v in self.saved.items():
            if v is None:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v
        return False
