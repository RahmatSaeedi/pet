"""SAR chapter-to-book-chapter map (lesson f-sar, f-evidence, WE 40-1).
Evidence availability of a SAR chapter = share of its feeder chapters whose
status in outline/chapters.yml is 'verified'. Chapters 36-39 and 40 itself are
written in parallel and are counted as the status file says on SNAPSHOT day;
a chapter with files on disk but status 'planned' is listed separately."""
import common as c


def sar_map():
    chs = c.chapters()
    disk = c.on_disk_chapters()
    out = []
    for s in c.reg("sar_outline")["chapters"]:
        f = s["feeders"]
        ver = [n for n in f if chs.get(n, {}).get("status") == "verified"]
        wip = [n for n in f if n not in ver and n in disk]
        out.append({"id": s["id"], "fa": s["fa"], "en": s["en"], "kind": s["kind"],
                    "avail": s["avail"], "feeders": f, "verified": ver, "in_progress": wip,
                    "share": len(ver) / len(f)})
    return out
