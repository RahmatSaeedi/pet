"""Write companion/ch40/snapshot.json: the LIVE reading of the book's own files
on the snapshot date. Run once (python companion/ch40/snapshot.py); every other
program then reads the frozen copy, so printed counts stay reproducible while
other chapters keep growing. Delete the file (or set CH40_LIVE=1) to re-read."""
import json
import os
import common as c


def main():
    out = {}
    for fn in (c.chapters, c.on_disk_chapters, c.register_entries,
               c.u_descriptions, c.register_rows):
        out[fn.__name__] = fn.enc(fn.live())
    out["_date"] = c.SNAPSHOT
    with open(c.SNAP_FILE, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=0, sort_keys=True)
    print("snapshot written:", c.SNAP_FILE, len(json.dumps(out)), "bytes")


if __name__ == "__main__":
    os.environ["CH40_LIVE"] = "1"
    main()
