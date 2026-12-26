"""Integrity of data/nuclear-data.yml and data/homayoun-register.yml."""
import math

import pytest

from homayoun import data


def test_every_half_life_is_a_positive_number():
    for name, n in data.nuclear()["nuclides"].items():
        h = n["half_life"]
        assert isinstance(h["value"], (int, float)), name
        assert h["value"] > 0, name
        assert h["unit"] in data.TIME, name
        assert h.get("source"), name


def test_branchings_sum_to_about_100():
    for name, n in data.nuclear()["nuclides"].items():
        # beta-delayed particle emission (B-N, B-2N, ECP, ...) is a SUB-branch of
        # its parent mode in ENSDF (P_n is a share of the B- decays): not summed
        sub = ("B-N", "B-2N", "B-3N", "ECP", "B+P", "ECA", "B-A")
        total = sum(float(d["br"]) for d in n["decay"] if d["mode"] not in sub)
        # derived EC values and incomplete ENSDF sums leave ~1 % slack
        assert total == pytest.approx(100.0, abs=1.5), (name, total)


def test_q_value_18O_pn_by_hand():
    # Q = D(O-18) + D(H-1) - D(F-18) - D(n), AME2020, hand sum = -2438.275 keV
    q = (data.mass_excess("O-18") + data.mass_excess("H-1")
         - data.mass_excess("F-18") - data.mass_excess("n"))
    assert q == pytest.approx(-2.438275, abs=1e-6)


def test_half_life_conversion():
    assert data.half_life("F-18", "min") == pytest.approx(109.77)
    assert data.half_life("F-18", "s") == pytest.approx(109.77 * 60)
    assert data.half_life("Mo-99", "d") == pytest.approx(65.924 / 24)


def test_branch_lookup():
    assert data.branch("Cu-64", "B-") == pytest.approx(0.385)
    with pytest.raises(KeyError):
        data.branch("F-18", "B-")


def test_abundances_of_an_element_sum_to_100():
    ab = data.nuclear()["abundance"]
    for el in ("Ni", "Zn", "Mo", "Te", "Yb"):
        s = sum(v["value"] for k, v in ab.items() if k.split("-")[0] == el)
        assert s == pytest.approx(100.0, abs=0.05), el


def test_register_entries_are_tagged():
    def walk(node, path=""):
        for k, v in node.items():
            if k in ("meta", "title_fa"):
                continue
            p = f"{path}.{k}" if path else k
            if isinstance(v, dict) and "value" in v:
                yield p, v
            elif isinstance(v, dict):
                yield from walk(v, p)
    n = 0
    for path, e in walk(data.register()):
        n += 1
        assert e.get("tag") in ("b", "c"), path
        assert e.get("name_fa"), path
        if e["tag"] == "b":
            assert e.get("source"), path
        else:
            assert str(e.get("ledger", "")).startswith("A-"), path
    assert n > 10


def test_reg_lookup():
    assert data.reg("hrr.power") == 10
    with pytest.raises(KeyError):
        data.reg("hrr")


def test_overlay_merge_adds_and_refuses_redefinition():
    base = {"pet": {"title_fa": "x", "scanners": {"value": 2}}}
    data._merge(base, {"pet": {"slot": {"value": 45}}, "newgroup": {"a": {"value": 1}}}, "t")
    assert base["pet"]["slot"]["value"] == 45 and base["newgroup"]["a"]["value"] == 1
    with pytest.raises(KeyError):
        data._merge(base, {"pet": {"scanners": {"value": 3}}}, "t")
