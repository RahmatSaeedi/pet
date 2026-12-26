"""Regression tests for the Chapter 33 review round (names, albedo keys,
sampling gate, deterministic second compilation)."""
import json
import os

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
EXP = os.path.join(ROOT, "companion", "ch33", "expected")


def handover():
    with open(os.path.join(EXP, "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)


def test_attenuation_keys_carry_the_convention_in_the_name():
    h = handover()
    att = [k for k in h if k.startswith("attenuation.")]
    assert len(att) == 12
    assert all(k.endswith(".mu_per_cm_no_coherent") for k in att)
    assert "0.011 MeV step" in h["attenuation.lead.0p511MeV."
                                 "mu_per_cm_no_coherent"]["note"]


def test_albedo_keys_are_published_with_six_fields():
    h = handover()
    keys = [k for k in h if k.startswith("albedo.concrete.0p511MeV.")]
    assert len(keys) == 11
    tot = h["albedo.concrete.0p511MeV.total_response"]
    assert tot["value"] == pytest.approx(0.0752, abs=5e-5)
    for k in keys:
        for f in ("value", "unit", "note", "tag", "source", "retrieved"):
            assert h[k][f] not in (None, "")
        assert h[k]["tag"] == "m"


def _load(name):
    from homayoun.chapters import load
    return load(33, name)


def test_second_removal_compilation_agrees_on_hydrogen_and_water():
    N = _load("l_neutron")
    rows, (w_o, w_a), (p_o, p_a) = N.anl_comparison()
    by = {r[0]: r for r in rows}
    assert by["H"][3] == pytest.approx(-0.003, abs=0.001)
    assert w_a / w_o - 1 == pytest.approx(-0.030, abs=0.002)


def test_dry_limit_uses_the_same_normalisation_as_every_row():
    N = _load("l_neutron")
    sig0, t0, ratio, err = N.dry_and_error()
    assert sig0 == pytest.approx(0.080993, abs=2e-6)
    assert ratio == pytest.approx(17.3, abs=0.05)


def test_every_sampling_check_row_carries_n_and_se():
    with open(os.path.join(EXP, "checks.json"), encoding="utf-8") as fh:
        chk = json.load(fh)
    assert len(chk) == 14
    for x in chk:
        if x["sampling"]:
            assert x["n"] and x["se"] and x["se"] > 0
    kn = [x for x in chk if "Klein" in x["what"]][0]
    assert abs(kn["diff"]) / kn["se"] < 3.0


def test_gate_refuses_a_sampling_row_without_se():
    G = _load("gen_tables")
    bad = [{"what": "x", "indep": "same", "basis": "b", "sampling": True,
            "n": None, "se": None}]
    with pytest.raises(SystemExit):
        G.sampling_gate(bad)
    assert G.cell("max |a|") == "max &vert;a&vert;"
