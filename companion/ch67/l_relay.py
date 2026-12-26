r"""Lesson f-relay: a form copied from hand to hand; reading back; copying in rounds."""
import common as c
import model as m

if __name__ == "__main__":
    r = c.Rep()
    R = c.RL
    mf, k = R["m_fields"], R["k_hand"]
    rows = []
    for n in (1, 2, 4, 5):
        rows.append([n] + [m.p_intact(x, mf, n, y) for x, y in ((R["loss_free"], 0), (R["loss_free"], R["c_readback"]), (R["loss_std"], 0), (R["loss_std"], R["c_readback"]))])
    r.line(f"{mf} fields; every field right after n copies")
    r.table(["n", "free text", "free, read back", "printed form", "form, read back"], rows, ["d"] + [".3f"] * 4)
    r.kv("mean wrong fields, free text, 4 copies", mf * (1 - (1 - R["loss_free"]) ** k), ".2f")
    N = c.NO["N_contacts"]
    # doubling: holders 1, 2, 4, 8, 16, 24; generation of each holder
    gen, rnd = [0], 0
    while len(gen) < N:
        gen += [g + 1 for g in gen][: N - len(gen)]
        rnd += 1
    r.line(f"{N} holders: one copies for all, {N - 1} rounds, one copy each; all copy, {rnd} rounds, up to {max(gen)} copies, "
           f"holders by number of copies {[gen.count(i) for i in range(max(gen) + 1)]}")
    p = m.p_intact(R["loss_free"], mf, 1)
    r.kv("mean share of right forms, one source", p, ".3f")
    r.kv("mean share of right forms, doubling", sum(p ** g for g in gen[1:]) / (N - 1), ".3f")
    r.save(c.out("l_relay"))
