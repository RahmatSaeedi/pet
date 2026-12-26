"""WE 51-3: a three-stage chain with bypass and a common cause (A-1019, tag c)."""
import numpy as np

import common as c
from homayoun.report import Report

W = c.R("we51")
b, beta = W["chain_bypass"], W["chain_beta"]
r = Report()
# [start: solve]
def stage(DF, bypass=b):
    return bypass + (1.0 - bypass) / DF
P_pre, P_hepa = stage(W["chain_DF_prefilter"]), stage(W["chain_DF_hepa"])
P_ind = P_pre * P_hepa                         # independent product
P_two = (1.0 - beta) * P_hepa * P_hepa + beta * P_hepa   # pair, common cause
P_chain = P_pre * P_two                        # prefilter, then the pair
P_iod = stage(W["chain_DF_iodine"], bypass=0.0)
# [end: solve]
rng = np.random.default_rng(51003)
n = 4_000_000
common = rng.random(n) < beta
samples = np.where(common, P_hepa, P_hepa * P_hepa)
P_mc, se = samples.mean(), samples.std(ddof=1) / np.sqrt(n)
r.kv("prefilter stage P (DF 8, bypass 5e-4)", P_pre, ".5e")
r.kv("HEPA stage P (DF 800, bypass 5e-4)", P_hepa, ".5e")
r.kv("DF of one HEPA stage with bypass", 1.0 / P_hepa, ".2f")
r.kv("DF of two HEPA stages if independent", 1.0 / P_hepa ** 2, ".4e")
r.kv("pair with common cause, <P>", P_two, ".5e")
r.kv("pair with common cause, DF", 1.0 / P_two, ".2f")
r.kv("pair, ratio of DF to the independent DF", (1.0 / P_two) / (1.0 / P_hepa ** 2), ".5f")
r.kv("pair sampled, <P>", P_mc, ".5e")
r.kv("standard error of that sample mean", se, ".2e")
r.kv("sampled minus formula, in standard errors", (P_mc - P_two) / se, "+.3f")
r.kv("histories n", n, ".3e")
r.kv("prefilter + pair, total DF", 1.0 / P_chain, ".2f")
r.kv("prefilter + one HEPA stage, DF", 1.0 / (P_pre * P_hepa), ".2f")
r.kv("iodine bed (no bypass), penetration", P_iod, ".5e")
r.kv("nominal product of the ratings 8 x 800 x 800", 8 * 800.0 * 800.0, ".3e")
r.kv("fraction of the nominal DF the chain keeps", (1.0 / P_chain) / (8 * 800.0 * 800.0), ".5f")
r.save(c.out("we3"))
c.publish(we3_P_two=P_two, we3_P_mc=P_mc, we3_se=se, we3_n=n, we3_DF_chain=1.0 / P_chain)
