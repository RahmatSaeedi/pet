"""Chapter 30 writer programs: hand-checked values (we_all, handover, purity)."""
import json
import math
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "ch30"))

from homayoun.chapters import load  # noqa: E402

m = load(30, "model")


def test_currie_blank_known_hand_values():
    s0, lc, ld = m.currie(400.0, 0.0)
    assert s0 == pytest.approx(20.0)
    assert lc == pytest.approx(32.9, abs=0.01)
    assert ld == pytest.approx(68.51, abs=0.01)


def test_currie_paired():
    s0, lc, ld = m.currie(400.0, 1.0)
    assert s0 == pytest.approx(math.sqrt(800.0))
    assert ld == pytest.approx(1.645 ** 2 + 2 * lc)


def test_ratio_share_roundtrip_and_trap():
    assert float(m.share_from_ratio(0.1)) == pytest.approx(0.0909091, rel=1e-6)
    assert float(m.ratio_from_share(float(m.share_from_ratio(0.37)))) == pytest.approx(0.37)
    assert float(m.share_from_ratio(1.0)) == pytest.approx(0.5)


def test_lu_backtrack_factor():
    lp, li = math.log(2) / 6.6443, math.log(2) / 160.4
    assert math.exp((lp - li) * 14.0) == pytest.approx(4.055, abs=2e-3)


def test_handover_keys_and_consistency():
    path = os.path.join(HERE, "..", "ch30", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)["ch30"]
    for key in ("assay.dc.U_rel", "assay.hpge.U_rel", "limit.Mo-99.A_D_Bq",
                "limit.Lu-177m.A_D_Bq", "impurity.Lu-177m.ratio.t14d"):
        assert key in d and d[key]["unit"] and d[key]["note"]
    # D-929 six-field schema, with the three text fields non-empty
    assert len(d) == 39
    for key, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, key
        assert v["tag"] in ("a", "b", "c", "m"), key
        for f in ("note", "source", "retrieved"):
            assert isinstance(v[f], str) and v[f].strip(), (key, f)
    # ONE convention for the retrieval date (D-929): every Chapter 30 key is
    # computed by handover.py from register and evaluated data, never retrieved
    # from an outside document, so `retrieved` is the computation date, one
    # identical string for all keys.
    assert len({v["retrieved"] for v in d.values()}) == 1
    assert d["assay.dc.U_rel"]["retrieved"] == "2026-12-03"
    # tags are authored per key: the three starting ratios are the book's own
    # teaching assumptions (c); no key is evaluated data (a) or a benchmark (b)
    # because every one is built from teaching inputs, and a value computed
    # from a (c) input is (m) at best (D-933)
    c_keys = {k for k, v in d.items() if v["tag"] == "c"}
    assert c_keys == {f"impurity.{i}.ratio.t0{u}" for i, u in
                      (("Mo-99", "h"), ("Ge-68", "h"), ("Lu-177m", "d"))}
    assert not [k for k, v in d.items() if v["tag"] in ("a", "b")]
    # a detection limit states its looseness (D-932(g)) and its basis (D-915)
    for imp in ("Mo-99", "Ge-68", "Lu-177m"):
        assert "LOOSENESS" in d[f"limit.{imp}.A_D_Bq"]["note"]
        assert "base:" in d[f"limit.{imp}.ratio_to_product"]["note"]
    dc = d["assay.dc.random_rel"]["value"] ** 2 + d["assay.dc.systematic_rel"]["value"] ** 2
    assert dc == pytest.approx(d["assay.dc.u_c_rel"]["value"] ** 2, rel=1e-9)
    assert d["assay.dc.U_rel"]["value"] == pytest.approx(2 * d["assay.dc.u_c_rel"]["value"])
