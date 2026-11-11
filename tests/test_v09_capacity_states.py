"""v0.9 D3: a capacity gate closes only when the MAG-level class is empty AND the read-level marker is zero.

MAG-level empty with positive reads is 'unresolved' (capacity detected in reads, carrier genome unresolved):
the community factor is an interval [0, upper], with the upper bound from the cohort relation between
read-level genome equivalents and the MAG-derived share."""
import pytest

from eq_biodt.v03 import community as comm
from eq_biodt.v03.interventions import intervene
from eq_biodt.v03.composition import DATA
from eq_biodt.v03.process import Parameters, State
from eq_biodt.v03.questions import DEFAULT_FORCING

P = Parameters(k_h2_s=.001, k_co_s=.001)
CO_EMPTY = ["51PRr3", "55PRr1", "55PRr3", "55Sr1", "58PRr3", "F13Sr1", "F57PRr2", "S55PRr1"]


def test_state_rule_three_valued():
    assert comm.state_of(q=0.1, reads=0.0) == "open"
    assert comm.state_of(q=0.0, reads=0.0) == "closed"
    assert comm.state_of(q=0.0, reads=0.02) == "unresolved"
    assert comm.state_of(q=0.0, reads=None) == "unresolved"        # missing reads cannot license closure
    assert comm.state_of(q=0.0, reads=0.02, rule="mag_only") == "closed"


def test_state_counts():
    c = comm.state_counts()
    assert c["H2CarrierMAG"] == {"open": 550, "closed": 0, "unresolved": 0}
    assert c["COCarrierMAG"] == {"open": 542, "closed": 0, "unresolved": 8}
    assert sorted(comm.states_by_sample("COCarrierMAG", "unresolved")) == sorted(CO_EMPTY)


def test_cohort_relation_is_transparent():
    fit = comm.cohort_relation("COCarrierMAG")
    assert fit["method"].startswith("ratio")
    assert fit["n"] > 500 and 0 < fit["ratio_median"] < fit["ratio_q95"]
    assert 0.6 < fit["spearman"] < 0.9


def test_gamma_interval_for_unresolved_sample():
    for mode in ("gate", "proportional"):
        g = comm.gamma_interval("55PRr3", mode)
        assert g["state"]["co"] == "unresolved"
        lo, hi = g["co"]
        assert lo == 0.0 and hi > 0.0
        if mode == "gate":
            assert hi == 1.0
    g = comm.gamma_interval("55PRr3", "gate", rule="mag_only")
    assert g["co"] == [0.0, 0.0] and g["state"]["co"] == "closed"


def test_intervene_reports_interval_not_zero():
    r = intervene(State(1.8), DEFAULT_FORCING, P, {"community": {"sample": "55PRr3"}, "coupling": "gate"}, DATA)
    assert r["deduced"] == []
    cap = r["capacity"]["co"]
    assert cap["state"] == "unresolved"
    assert cap["uptake_mol_m2"]["baseline"][0] == 0.0
    assert cap["uptake_mol_m2"]["baseline"][1] > 0.0


def test_v08_rule_still_deduces_zero():
    r = intervene(State(1.8), DEFAULT_FORCING, P,
                  {"community": {"sample": "55PRr3"}, "coupling": "gate", "closure": "mag_only"}, DATA)
    assert [d["gas"] for d in r["deduced"]] == ["co"]
    assert r["gas_uptake"]["co_mol_m2"]["intervened"] == 0.0
