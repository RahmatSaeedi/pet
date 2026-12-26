"""Independent Monte Carlo chains of Chapter 16, run in several processes.

The functions live in their own module because a worker process must be able
to import them. The result depends on the seeds only, not on the number of
processes or on the order in which they finish (Pool.map keeps the order).
"""
from __future__ import annotations

import math
import os
import sys
from multiprocessing import Pool

import numpy as np

from common import eir, model

PROCESSES = 8
HERE = os.path.dirname(os.path.abspath(__file__))


def run_all(func, jobs):
    # a worker inherits sys.path; another chapter's folder may stand first in it
    # by now, and several chapters have a module called `common`
    before = list(sys.path)
    sys.path.insert(0, HERE)
    try:
        with Pool(PROCESSES) as pool:
            return pool.map(func, jobs, chunksize=1)
    finally:
        sys.path[:] = before


# ------------------------------------------------- generations of the core row
def row_chain(job):
    """One k run of the core row: generation values of k and of the thermal
    flux averaged over the half flux trap (track length)."""
    n, inactive, active, seed = job
    import we5_trap
    g = we5_trap.row_geom()
    res = model.run_k(g, n, inactive, active, seed)
    h = g.widths()[:4]
    trap = (res.flux[:, :4, 1] * h).sum(axis=1) / h.sum()
    return res.k_coll, trap


# ------------------------------------------------------ neutrons through water
def shield_geom(t, cells):
    w = eir("water")
    m = model.mgmat("water2g", [1 / (3 * w.D1), 1 / (3 * w.D2)],
                    [[1 / (3 * w.D1) - w.Sa1 - w.S12, w.S12], [0.0, 1 / (3 * w.D2) - w.Sa2]])
    g = model.slab_geom([(m, t, cells)], "vacuum", "vacuum")
    L1 = math.sqrt(w.D1 / (w.Sa1 + w.S12))
    xc = 0.5 * (g.edges[1:] + g.edges[:-1])
    imp = np.exp(xc / L1)
    return g, L1, imp / imp[0]


def beam_source(rng, n):
    return np.zeros(n), np.ones(n), np.zeros(n, int)


def shield_chain(job):
    """One chain of one method; returns the transmitted weight per batch and
    the number of particle steps."""
    t, cells, n, batches, seed, implicit, split = job
    g, _, imp = shield_geom(t, cells)
    res = model.run_fixed(g, n, batches, seed, beam_source, implicit=implicit,
                          importance=imp if split else None)
    return res.leak, res.events
