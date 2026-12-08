"""Sign calculus on the causal graph (eq_biodt.v03.signs)."""
import pytest

from eq_biodt.v03 import signs, theory


def test_every_edge_has_a_sign():
    g = signs.signed_graph()
    assert all(e in "+-?" for rec in g.values() for _, e in rec["parents"])
    assert {(e["source"], e["target"]) for e in theory.graph()["edges"]} <= set(signs.EDGE_SIGNS)


def test_sign_algebra():
    assert signs.times("+", "-") == "-" and signs.times("-", "-") == "+" and signs.times("0", "?") == "0"
    assert signs.plus("+", "-") == "?" and signs.plus("0", "-") == "-" and signs.plus("+", "+") == "+"


def test_unreached_outputs_do_not_change():
    s = signs.derive({"I": "+"}, signs.CONTEXTS)
    assert s["m_cell"] == "0" and s["W"] == "+" and s["theta"] == "+" and s["D_h2"] == "-" and s["A"] == "+"
    assert s["J_h2"] == "?"                                  # activation rises, diffusivity falls


def test_definitions_hold_in_every_regime():
    s = signs.derive({"W": "+"}, signs.CONTEXTS)             # a regime that sets the water state
    assert s["theta"] == "+"                                 # the definition arrow W -> theta is kept
    assert signs.derive({"W": "+", "I": "+"}, signs.CONTEXTS)["W"] == "+"   # the mechanism arrow I -> W is removed


def test_constituted_and_deduced_variables_cannot_be_set():
    for target in ("theta", "psi", "q_h2", "J_h2", "N_star"):
        with pytest.raises(ValueError):
            signs.derive({target: "+"})


def test_contexts_make_edges_inert():
    general, ctx = signs.derive({"C_h2": "+"}), signs.derive({"C_h2": "+"}, signs.CONTEXTS)
    assert general["J_h2"] == ctx["J_h2"] == "+" and general["P"] == "?" and ctx["P"] == "+" and ctx["N_star"] == "+"
    assert signs.derive({"c": "+"}, signs.CONTEXTS)["A"] == "-"            # salt lowers the potential and activation


def test_temperature_actions():
    s = signs.derive({"T": "+"}, signs.CONTEXTS)
    assert s["m_cell"] == "+" and s["J_h2"] == "?" and s["N_star"] == "?"
