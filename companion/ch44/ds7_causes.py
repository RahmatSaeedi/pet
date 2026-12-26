"""DS-VII: which trips make "imaging beside administration" and "processing in the middle row".
The trips named are taken out and the winner is found again for all 720 orders of the flows.
Not in run_all (about two minutes). Output: expected/ds7_causes.txt and .json"""
import json
import os

import ds7_lib as d

NAMES = dict(no_AT="without the trips administration to imaging", no_gate="without the trips of the public gate",
             no_PLW="without the trips of processing with store and waste")


def main():
    r, out = d.Report(), {}
    for q in (5, 10):
        out[str(q)] = d.causes(float(q))
        for k, v in out[str(q)].items():
            r.line(f"q = {q:2d}, {NAMES[k]}: " + ", ".join(f"{a} {100 * b:.0f} %" for a, b in v.items()))
    with open(os.path.join(d.HERE, "expected", "ds7_causes.json"), "w", encoding="utf-8", newline=d.NL) as fh:
        json.dump(out, fh, indent=1)
    d.save("ds7_causes", r)


if __name__ == "__main__":
    main()
