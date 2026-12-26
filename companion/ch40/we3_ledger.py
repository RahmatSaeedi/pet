"""WE 40-3: closing the book's own open items. Statistics of the ledger, the
hand check of the keyword reader and the claim-blocking split (A-794).
Output: expected/we3_ledger.txt"""
import collections
import common as c
from common import Report
import ledger as L

# Fifteen ids, a seeded draw of the first draft, fixed so that the sample does
# not move when chapters add ids. HAND = the class a human gives after reading
# the declaring text, read again on 2026-12-24; '?' = the text does not say.
SAMPLE = [30, 32, 59, 130, 131, 177, 179, 200, 216, 220, 256, 328, 329, 901, 903]
HAND = {30: "G", 32: "D", 59: "?", 130: "G", 131: "M", 177: "V", 179: "M", 200: "V",
        216: "M", 220: "M", 256: "M", 328: "M", 329: "R", 901: "C", 903: "?"}


def hand_check(tab):
    readable = [u for u in SAMPLE if HAND[u] != "?"]
    agree = [u for u in readable if tab[u][0] == HAND[u]]
    return readable, agree


def main():
    tab, ub = L.u_stats()
    cr = c.reg("closure_route")
    cnt = collections.Counter(v[0] for v in tab.values())
    readable, agree = hand_check(tab)
    r = Report()
    c.header(r, "closing the book's open items")
    r.line()
    # [start: solve]
    r.kv("U-ids declared", len(tab), "d")
    r.kv("classified as closed (C)", cnt["C"], "d")
    r.kv("classified as open, with a route (R V J G M D)",
         sum(cnt[k] for k in cr["classes"]), "d")
    r.kv("not classified (X)", cnt["X"], "d")
    block = sum(cnt[k] for k, b in zip(cr["classes"], cr["blocks_claim"]) if b)
    bound = sum(cnt[k] for k, b in zip(cr["classes"], cr["blocks_claim"])
                if not b)
    r.kv("routes that BLOCK a claim (R V J)", block, "d")
    r.kv("routes that allow a BOUNDED statement (G M D)", bound, "d")
    r.line()
    r.line("hand check of the keyword reader, fixed sample of "
           f"{len(SAMPLE)} ids")
    r.kv("snippet readable by a human", len(readable), "d")
    r.kv("reader agrees with the human", len(agree), "d")
    r.kv("agreement", len(agree) / len(readable), ".2f")
    r.line()
    r.line("id   reader  hand")
    for u in SAMPLE:
        r.line(f"{u:<5}{tab[u][0]:^6} {HAND[u]:^5}")
    # [end: solve]
    r.save("companion/ch40/expected/we3_ledger.txt")


if __name__ == "__main__":
    main()
