"""WE 36-5 (N): single failure on the four-rod core, every rod in turn,
exact three-rod worth against subtraction. Output: expected/we5_stuck.txt"""
import common as c
from common import Report
import l_f_single as ls


# [start: solve]
def sweep():
    all4, rows = ls.stuck_rod()
    out = []
    for k, own, three, sub in rows:
        out.append((k, -own, -three, -sub, three / all4, sub / three - 1.0))
    return -all4, out
# [end: solve]


def main():
    all4, out = sweep()
    r = Report()
    r.kv("all four rods (exact, ANL-tuned model)", all4, ".2f", "$")
    r.table(["rod fails", "own $", "three left $", "subtract $",
             "three/four", "subtract excess"],
            [list(o) for o in out], ["s", ".2f", ".2f", ".2f", ".3f", ".3f"])
    w = min(out, key=lambda o: o[2])
    r.line()
    r.kv("worst case: rod, remaining $", f"{w[0]}, {w[2]:.2f}")
    r.kv("spread of the 'three left' column", max(o[2] for o in out)
         - min(o[2] for o in out), ".2f", "$")
    r.save(c.out("we5_stuck"))


if __name__ == "__main__":
    main()
